#!/usr/bin/env python3
"""Generate the offline BUSCO/compleasm lineage and the gene-bearing sample used by metrics tests.

    python3 tests/fixtures/metrics/make_metrics_fixtures.py --lineage-src <dir>/liliopsida_odb12

`--lineage-src` is an extracted BUSCO `liliopsida_odb12` dataset (2026-05-22 release, the
`liliopsida_odb12.2026-05-22.tar.gz` file from busco-data.ezlab.org/v5/data/lineages/). Output is
deterministic (fixed seed, gzip mtime 0), so re-running with the same source changes no file.

Writes, next to this script:
  busco_lineages/   one directory that both tools read (the `--busco_lineages_path` layout):
      lineages/testmini_odb12/   BUSCO layout (`busco --download_path busco_lineages --offline`)
      testmini_odb12 -> lineages/testmini_odb12, testmini_odb12.done, eukaryota_odb12.done,
      placement_files.done, placement_files/, file_versions.tsv
                                 compleasm layout (`compleasm run -L busco_lineages`)
    `testmini_odb12` is a 3-BUSCO subset of liliopsida_odb12 (BUSCO ids in MINI_BUSCOS): the
    hmms, prfl, scores_cutoff, links, ancestral(_variants), refseq_db and info rows of those 3
    ids only, with dataset.cfg renamed and number_of_BUSCOs=3. It is a test fixture, not a
    lineage to assess real genomes with.
  metrics_good.faa  the 3 ancestral protein sequences of MINI_BUSCOS (BUSCO protein -> C=100%)
  metrics_good.fa   two sequences:
      ctg1 (30 kb): CCCTAAA x 60 at the start, TTTAGGG x 60 at the end, and the 3 proteins
                    reverse-translated as single-exon genes (+ stop codon) in random DNA
      ctg2 (5 kb):  random DNA, no telomeric repeat (shorter than one tidk window)
    -> compleasm / BUSCO genome C=100%, tidk telomere_ends = 1
"""
import argparse
import gzip
import hashlib
import os
import random
import shutil

HERE = os.path.dirname(os.path.abspath(__file__))
MINI = "testmini_odb12"
MINI_BUSCOS = ["141540at4447", "197999at4447", "177593at4447"]
# one fixed codon per amino acid (no stop codon)
BACK = {
    "A": "GCT", "R": "CGT", "N": "AAC", "D": "GAC", "C": "TGC", "Q": "CAG", "E": "GAA", "G": "GGT",
    "H": "CAC", "I": "ATT", "L": "CTG", "K": "AAA", "M": "ATG", "F": "TTC", "P": "CCA", "S": "TCT",
    "T": "ACC", "W": "TGG", "Y": "TAC", "V": "GTT", "X": "GCT",
}


def read_fasta(path, opener=open):
    recs, name, buf = [], None, []
    with opener(path, "rt") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    recs.append((name, "".join(buf)))
                name, buf = line[1:], []
            elif line:
                buf.append(line)
    if name is not None:
        recs.append((name, "".join(buf)))
    return recs


def busco_of(header):
    """`141540at4447`, `141540at4447_906689_0:001ae1 ...` -> `141540at4447`."""
    return header.split()[0].split("_")[0]


def write_fasta(path, recs, width=60):
    with open(path, "w") as fh:
        for name, seq in recs:
            fh.write(">%s\n" % name)
            for i in range(0, len(seq), width):
                fh.write(seq[i:i + width] + "\n")


def filter_lines(src, dst, keep):
    with open(src) as fin, open(dst, "w") as fout:
        for line in fin:
            if keep(line):
                fout.write(line)


def make_lineage(src, out_root, name=MINI, buscos=MINI_BUSCOS):
    """Write the subset `name` of lineage `src` holding `buscos` into `out_root` (both layouts).

    Also used by assets/test_data/make_test_lineage.py for the `-profile test` lineage.
    """
    wanted = set(buscos)
    if os.path.exists(out_root):
        shutil.rmtree(out_root)
    lin = os.path.join(out_root, "lineages", name)
    for sub in ("hmms", "prfl", "info"):
        os.makedirs(os.path.join(lin, sub))
    for b in buscos:
        shutil.copyfile(os.path.join(src, "hmms", b + ".hmm"), os.path.join(lin, "hmms", b + ".hmm"))
        shutil.copyfile(os.path.join(src, "prfl", b + ".prfl"), os.path.join(lin, "prfl", b + ".prfl"))
    with open(os.path.join(src, "dataset.cfg")) as fh:
        cfg = fh.read().splitlines()
    cfg = ["name=%s" % name if l.startswith("name=") else
           "number_of_BUSCOs=%d" % len(buscos) if l.startswith("number_of_BUSCOs=") else l
           for l in cfg]
    with open(os.path.join(lin, "dataset.cfg"), "w") as fh:
        fh.write("\n".join(cfg) + "\n")
    first_col = lambda line: line.split("\t")[0] in wanted
    filter_lines(os.path.join(src, "scores_cutoff"), os.path.join(lin, "scores_cutoff"), first_col)
    filter_lines(os.path.join(src, "links_to_ODB12.txt"), os.path.join(lin, "links_to_ODB12.txt"), first_col)
    filter_lines(os.path.join(src, "info", "ogs.id.info"), os.path.join(lin, "info", "ogs.id.info"),
                 lambda line: line.rstrip("\n").split("\t")[-1] in wanted)
    shutil.copyfile(os.path.join(src, "info", "species.info"), os.path.join(lin, "info", "species.info"))
    for fname in ("ancestral", "ancestral_variants"):
        recs = [r for r in read_fasta(os.path.join(src, fname)) if busco_of(r[0]) in wanted]
        write_fasta(os.path.join(lin, fname), recs)
    refseq = [r for r in read_fasta(os.path.join(src, "refseq_db.faa.gz"), gzip.open) if busco_of(r[0]) in wanted]
    raw = "".join(">%s\n%s\n" % r for r in refseq).encode()
    with open(os.path.join(lin, "refseq_db.faa.gz"), "wb") as fh:
        with gzip.GzipFile(fileobj=fh, mode="wb", mtime=0, filename="") as gz:
            gz.write(raw)
    # compleasm layout: <L>/<lineage>/ + <lineage>.done, cached file_versions.tsv, and the
    # markers that stop it from fetching the default eukaryota lineage and placement files.
    os.symlink(os.path.join("lineages", name), os.path.join(out_root, name))
    for marker in (name + ".done", "eukaryota_odb12.done", "placement_files.done"):
        open(os.path.join(out_root, marker), "w").close()
    os.makedirs(os.path.join(out_root, "placement_files"))
    open(os.path.join(out_root, "placement_files", ".gitkeep"), "w").close()
    with open(os.path.join(out_root, "file_versions.tsv"), "w") as fh:
        fh.write("%s\t2026-05-22\t%s\tEukaryota\tlineages\n" % (name, hashlib.md5(raw).hexdigest()))
    return {busco_of(n): s for n, s in read_fasta(os.path.join(lin, "ancestral"))}


def make_sample(proteins):
    rng = random.Random(8)
    rand = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    prots = [(b, proteins[b]) for b in MINI_BUSCOS]
    write_fasta(os.path.join(HERE, "metrics_good.faa"), [("mg_%s" % b, p) for b, p in prots])
    parts = ["CCCTAAA" * 60, rand(3000)]
    for _b, p in prots:
        parts.append("".join(BACK[a] for a in p) + "TAA")
        parts.append(rand(4000))
    body = "".join(parts)
    ctg1 = body + rand(30000 - len(body) - 7 * 60) + "TTTAGGG" * 60
    write_fasta(os.path.join(HERE, "metrics_good.fa"), [("ctg1", ctg1), ("ctg2", rand(5000))])


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--lineage-src", required=True, help="extracted liliopsida_odb12 dataset directory")
    args = ap.parse_args()
    proteins = make_lineage(args.lineage_src, os.path.join(HERE, "busco_lineages"))
    missing = [b for b in MINI_BUSCOS if b not in proteins]
    if missing:
        raise SystemExit("ancestral sequence missing for %s" % ", ".join(missing))
    make_sample(proteins)


if __name__ == "__main__":
    main()
