#!/usr/bin/env python3
"""Build the two synthetic offline BUSCO/compleasm lineages used by the tests.

    python3 assets/test_data/make_test_lineage.py

Run it from anywhere; paths are resolved from this file. It needs Python 3 (standard library)
and HMMER 3.4 (`hmmbuild`, `hmmsearch`). If `hmmbuild` on PATH is HMMER 3.4 it is used;
otherwise HMMER runs in the BUSCO 6.1.0 container the pipeline uses (IMAGE below, via docker).
Re-running gives byte-identical files.

The lineages are SYNTHETIC TEST FIXTURES. They contain no BUSCO or OrthoDB data and must not be
used to assess genomes. Every file is made here from two sources only:
  * Araport11 proteins from assets/test_data/proteins.faa.gz (TAIR10/Araport11 via Ensembl
    Plants, see assets/test_data/README.md) for the "present" BUSCOs;
  * pseudo-random protein sequences (fixed seeds) for the "absent" BUSCOs.
Each BUSCO's HMM is built by `hmmbuild` from an ungapped alignment of its seed sequence plus 9
copies with 15 % random substitutions (fixed seed per BUSCO). Its score cutoff is half the
score of the HMM against its own seed sequence.

Writes:
  assets/test_data/busco_lineages/              lineage synthchr4_odb12 (-profile test)
      10 BUSCOs: PRESENT (8 Araport11 proteins of the chr4 test region) + ABSENT (2 random)
      -> BUSCO protein C 80 % on proteins.faa.gz, compleasm S 80 % on genome.fa.gz
  tests/fixtures/metrics/busco_lineages/         lineage synthmini_odb12 (metrics tests)
      the first 3 PRESENT BUSCOs (identical HMMs and cutoffs)
  tests/fixtures/metrics/metrics_good.faa        those 3 proteins
  tests/fixtures/metrics/metrics_good.fa         ctg1 (30 kb): CCCTAAA x 60, the 3 proteins
                                                 reverse-translated as single-exon genes in
                                                 random DNA, TTTAGGG x 60; ctg2 (5 kb): random
      -> BUSCO protein/genome C 100 %, compleasm S 100 %, tidk telomere_ends 1

Each busco_lineages/ directory is in the `--busco_lineages_path` layout both tools read:
  lineages/<name>/dataset.cfg, hmms/<id>.hmm, scores_cutoff, refseq_db.faa.gz,
                  ancestral_variants                                             (BUSCO --offline)
  <name> -> lineages/<name>, <name>.done, eukaryota_odb12.done, placement_files.done,
  placement_files/, file_versions.tsv                                            (compleasm -L)
BUSCO 6.1.0 (proteins, and genome with miniprot) and compleasm 0.2.9 need all of these except
ancestral_variants (kept so BUSCO does not warn about an old dataset) and the placement_files
markers (without them compleasm creates both in its -L directory, which the pipeline's per-task
shim keeps out of the library). Ablation evidence: assets/test_data/README.md. There is no
lengths_cutoff: both tools then call a match Complete when it covers >= 80 % of the HMM.
"""
import argparse
import gzip
import hashlib
import os
import random
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
METRICS = os.path.join(ROOT, "tests", "fixtures", "metrics")
PROTEINS = os.path.join(HERE, "proteins.faa.gz")
# protein FASTAs the lineages are run on in the tests: no unexpected hit may reach a cutoff
OTHER_TEST_PROTEINS = [os.path.join(ROOT, "tests", "fixtures", "pipeline", "author.expected.clean.faa")]

IMAGE = "community.wave.seqera.io/library/busco:6.1.0--c502c35c2ab05540"
HMMER_VERSION = "HMMER 3.4 (Aug 2023)"

AA = "ACDEFGHIKLMNPQRSTVWY"
N_COPIES = 9          # mutated copies per seed sequence in the alignment
SUBST_RATE = 0.15     # per-position substitution probability of a copy
ABSENT_LEN = 250      # length of a random "absent" protein
DATE = "2000-01-01"   # placeholder dataset date (dataset.cfg, file_versions.tsv)

# BUSCO ids must be `<int>at<int>` (BUSCO 6.1.0 sorts on int(id.split("at")[0])); taxid 0 does
# not exist, so no id can clash with an OrthoDB group.
# PRESENT: id -> Araport11 transcript in proteins.faa.gz. These are the first 8, in file order,
# of the 150-300 aa proteins whose HMM (built as below) hits no other protein of proteins.faa.gz
# at hmmsearch E <= 1e-3. All 16 first such proteins were checked: BUSCO 6.1.0 protein mode on
# proteins.faa.gz and compleasm 0.2.9 on genome.fa.gz call each one Complete single-copy.
PRESENT = {
    "101at0": "AT4G00026.1",
    "102at0": "AT4G00030.1",
    "103at0": "AT4G00070.1",
    "104at0": "AT4G00080.1",
    "105at0": "AT4G00100.1",
    "106at0": "AT4G00140.1",
    "107at0": "AT4G00163.1",
    "108at0": "AT4G00170.1",
}
ABSENT = ["109at0", "110at0"]
MINI = list(PRESENT)[:3]

# one fixed codon per amino acid (no stop codon), for metrics_good.fa
BACK = {
    "A": "GCT", "R": "CGT", "N": "AAC", "D": "GAC", "C": "TGC", "Q": "CAG", "E": "GAA", "G": "GGT",
    "H": "CAC", "I": "ATT", "L": "CTG", "K": "AAA", "M": "ATG", "F": "TTC", "P": "CCA", "S": "TCT",
    "T": "ACC", "W": "TGG", "Y": "TAC", "V": "GTT",
}


def read_fasta(path):
    opener = gzip.open if path.endswith(".gz") else open
    recs, name, buf = [], None, []
    with opener(path, "rt") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    recs.append((name, "".join(buf)))
                name, buf = line[1:].split()[0], []
            elif line:
                buf.append(line)
    if name is not None:
        recs.append((name, "".join(buf)))
    return recs


def fasta_text(recs, width=60):
    out = []
    for name, seq in recs:
        out.append(">%s\n" % name)
        out.extend(seq[i:i + width] + "\n" for i in range(0, len(seq), width))
    return "".join(out)


def write(path, text):
    with open(path, "w") as fh:
        fh.write(text)


def number(busco_id):
    return int(busco_id.split("at")[0])


def seed_sequences():
    """busco id -> seed protein sequence (Araport11 protein, or random for ABSENT)."""
    prot = dict(read_fasta(PROTEINS))
    seeds = {}
    for b, tx in PRESENT.items():
        s = prot[tx]
        if set(s) - set(AA):
            sys.exit("%s (%s) has a non-standard residue" % (tx, b))
        seeds[b] = s
    for b in ABSENT:
        rng = random.Random(number(b))
        seeds[b] = "M" + "".join(rng.choice(AA) for _ in range(ABSENT_LEN - 1))
    return seeds


def alignment(busco_id, seed):
    rng = random.Random(1000 + number(busco_id))
    recs = [("%s_0" % busco_id, seed)]
    for k in range(1, N_COPIES + 1):
        recs.append(("%s_%d" % (busco_id, k),
                     "".join(rng.choice(AA) if rng.random() < SUBST_RATE else c for c in seed)))
    return fasta_text(recs)


class Hmmer:
    """Runs a shell snippet with HMMER 3.4 in `workdir`, locally or in the BUSCO container."""

    def __init__(self, workdir):
        self.workdir = workdir
        local = shutil.which("hmmbuild") and shutil.which("hmmsearch")
        if local and HMMER_VERSION in subprocess.run(["hmmbuild", "-h"], capture_output=True, text=True).stdout:
            self.prefix = ["bash", "-c"]
            self.where = "local " + shutil.which("hmmbuild")
        else:
            self.prefix = ["docker", "run", "--rm", "--network", "none", "-u", "%d:%d" % (os.getuid(), os.getgid()),
                           "-v", "%s:/w" % workdir, "-w", "/w", IMAGE, "bash", "-c"]
            self.where = "docker " + IMAGE

    def run(self, script):
        r = subprocess.run(self.prefix + ["set -euo pipefail\n" + script], cwd=self.workdir,
                           capture_output=True, text=True)
        if r.returncode != 0:
            sys.exit("HMMER failed (%s, exit %d):\n%s%s" % (self.where, r.returncode, r.stdout, r.stderr))
        return r.stdout


def tblout_scores(path):
    """hmmsearch --tblout -> {(query, target): full-sequence score}."""
    scores = {}
    with open(path) as fh:
        for line in fh:
            if not line.startswith("#"):
                f = line.split()
                scores[(f[2], f[0])] = float(f[5])
    return scores


def build_hmms(seeds, workdir):
    """Return ({id: hmm text}, {id: score cutoff}, HMMER location)."""
    hm = Hmmer(workdir)
    ids = sorted(seeds, key=number)
    for b in ids:
        write(os.path.join(workdir, b + ".afa"), alignment(b, seeds[b]))
    write(os.path.join(workdir, "seeds.faa"), fasta_text([(b, seeds[b]) for b in ids]))
    targets = {"proteins": PROTEINS}
    for i, p in enumerate(OTHER_TEST_PROTEINS):
        targets["other%d" % i] = p
    for t, p in targets.items():   # hmmsearch does not read gzip
        write(os.path.join(workdir, t + ".faa"), fasta_text(read_fasta(p)))
    version = hm.run("hmmbuild -h > version.txt; sed -n 2p version.txt").strip("# \n")
    if HMMER_VERSION not in version:
        sys.exit("need %s, found %s" % (HMMER_VERSION, version))
    script = "".join("hmmbuild --amino --cpu 1 --seed 42 -n %d %s.hmm %s.afa > /dev/null\n"
                     % (number(b), b, b) for b in ids)
    script += "cat %s > all.hmm\n" % " ".join(b + ".hmm" for b in ids)
    script += "hmmsearch --cpu 1 -T 0 --tblout seeds.tbl all.hmm seeds.faa > /dev/null\n"
    for t in targets:
        script += "hmmsearch --cpu 1 -T 0 --tblout %s.tbl all.hmm %s.faa > /dev/null\n" % (t, t)
    hm.run(script)

    hmms = {}
    for b in ids:
        with open(os.path.join(workdir, b + ".hmm")) as fh:
            # DATE is the build time; drop it (optional in the HMMER3 format) so output is stable
            hmms[b] = "".join(l for l in fh if not l.startswith(("DATE ", "COM ")))
    selfs = tblout_scores(os.path.join(workdir, "seeds.tbl"))
    cutoffs = {}
    for b in ids:
        cutoffs[b] = round(selfs[(str(number(b)), b)] / 2, 2)
    # check: a PRESENT seed's HMM reaches its cutoff on its own protein only; ABSENT on nothing
    for t in targets:
        hits = tblout_scores(os.path.join(workdir, t + ".tbl"))
        for (q, target), score in hits.items():
            b = "%sat0" % q
            if score >= cutoffs[b] and not (t == "proteins" and PRESENT.get(b) == target):
                sys.exit("%s reaches the cutoff of %s (%.1f >= %.2f) in %s" % (target, b, score, cutoffs[b], t))
    return hmms, cutoffs, hm.where + " (" + version + ")"


def gzip_bytes(raw):
    import io
    buf = io.BytesIO()
    with gzip.GzipFile(fileobj=buf, mode="wb", mtime=0, filename="") as gz:
        gz.write(raw)
    return buf.getvalue()


def make_lineage(out_root, name, ids, seeds, hmms, cutoffs):
    """Write lineage `name` holding `ids` into `out_root` in both tools' layouts."""
    if os.path.lexists(out_root):
        shutil.rmtree(out_root)
    lin = os.path.join(out_root, "lineages", name)
    os.makedirs(os.path.join(lin, "hmms"))
    for b in ids:
        write(os.path.join(lin, "hmms", b + ".hmm"), hmms[b])
    write(os.path.join(lin, "dataset.cfg"),
          "name=%s\ndomain=eukaryota\ncreation_date=%s\nnumber_of_BUSCOs=%d\nnumber_of_species=1\n"
          % (name, DATE, len(ids)))
    write(os.path.join(lin, "scores_cutoff"), "".join("%s\t%.2f\n" % (b, cutoffs[b]) for b in ids))
    # ancestral_variants is read only by BUSCO's tblastn steps (not run in proteins mode or with
    # miniprot); it is present so BUSCO does not warn that the dataset is an old version.
    write(os.path.join(lin, "ancestral_variants"), fasta_text([("%s_0" % b, seeds[b]) for b in ids]))
    raw = fasta_text([("%s_0" % b, seeds[b]) for b in ids]).encode()
    with open(os.path.join(lin, "refseq_db.faa.gz"), "wb") as fh:
        fh.write(gzip_bytes(raw))
    # compleasm layout: <L>/<lineage>/ + <lineage>.done, file_versions.tsv naming the lineage, and
    # the markers that stop it from fetching the default eukaryota lineage and placement files.
    os.symlink(os.path.join("lineages", name), os.path.join(out_root, name))
    for marker in (name + ".done", "eukaryota_odb12.done", "placement_files.done"):
        write(os.path.join(out_root, marker), "")
    os.makedirs(os.path.join(out_root, "placement_files"))
    write(os.path.join(out_root, "placement_files", ".gitkeep"), "")
    write(os.path.join(out_root, "file_versions.tsv"),
          "%s\t%s\t%s\tEukaryota\tlineages\n" % (name, DATE, hashlib.md5(raw).hexdigest()))


def make_sample(out_dir, seeds):
    """metrics_good.faa / metrics_good.fa carrying the MINI proteins."""
    rng = random.Random(8)
    rand = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    prots = [(PRESENT[b], seeds[b]) for b in MINI]
    write(os.path.join(out_dir, "metrics_good.faa"), fasta_text(prots))
    parts = ["CCCTAAA" * 60, rand(3000)]
    for _tx, p in prots:
        parts.append("".join(BACK[a] for a in p) + "TAA")
        parts.append(rand(4000))
    body = "".join(parts)
    ctg1 = body + rand(30000 - len(body) - 7 * 60) + "TTTAGGG" * 60
    write(os.path.join(out_dir, "metrics_good.fa"), fasta_text([("ctg1", ctg1), ("ctg2", rand(5000))]))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--outdir", help="write everything under this directory instead of the repository "
                                     "(for checking reproducibility)")
    a = ap.parse_args(argv)
    test_root = os.path.join(a.outdir, "assets_busco_lineages") if a.outdir else os.path.join(HERE, "busco_lineages")
    metrics_dir = os.path.join(a.outdir, "metrics") if a.outdir else METRICS
    os.makedirs(metrics_dir, exist_ok=True)
    seeds = seed_sequences()
    with tempfile.TemporaryDirectory() as tmp:
        hmms, cutoffs, where = build_hmms(seeds, tmp)
    make_lineage(test_root, "synthchr4_odb12", list(PRESENT) + ABSENT, seeds, hmms, cutoffs)
    make_lineage(os.path.join(metrics_dir, "busco_lineages"), "synthmini_odb12", MINI, seeds, hmms, cutoffs)
    make_sample(metrics_dir, seeds)
    print("HMMER: %s" % where)
    for b in list(PRESENT) + ABSENT:
        print("%s\t%s\tcutoff %.2f" % (b, PRESENT.get(b, "random"), cutoffs[b]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
