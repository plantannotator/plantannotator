#!/usr/bin/env python3
"""Generate the small, real gene-model fixtures used by the pipeline-level tests.

Run from anywhere: `python3 tests/fixtures/pipeline/make_fixtures.py`. Output is
deterministic (fixed seeds, gzip mtime 0), so re-running must not change any file.

Every sample gets its own genome (different seed) so that only the intended pair
(dupA/dupB) shares md5s. Each genome has two sequences and three genes:
  g1  chr1 +  two exons; isoform t1 = both exons, isoform t2 = exon 2 only (shorter)
  g2  chr1 -  one exon
  g3  chr2 +  one exon
All CDS start with ATG, have no internal stop and end with a stop codon.

Samples (files written next to this script):
  good       full gene/mRNA/exon/CDS model
  gz         as good, different genome, FASTA and GFF gzip-compressed
  gz_multi.gff3.gz  the gz GFF written as a multi-member gzip, one member per gene (as bgzip /
             BGZF writes it); AGAT 1.6.1 reads only the first member of such a file
  bad_seqid  GFF names a seqid (chrX) that is absent from the FASTA
  dupA/dupB  byte-identical FASTA and GFF, different file names
  cds_only   GFF has CDS lines only (no gene/mRNA parents; segments of one CDS share an ID);
             cds_only.expected.clean.faa holds the proteins a correct repair must yield
  author     full model plus an author protein FASTA (ids `<tx>.p1`, trailing `*`);
             author.expected.clean.faa is what CLEAN_PROTEINS must produce from it
  agat_crash full model but every CDS phase is `x`: passes the raw check, makes AGAT 1.6.1
             agat_convert_sp_gxf2gxf.pl die (exit 25) -> tests per-sample crash isolation
  author_unmapped.protein.faa  author proteins whose ids match nothing in author.gff3
             (post-check map rate 0 -> FAIL); used with author.fa/author.gff3
  trunc_fasta / trunc_gff / trunc_protein  full models whose FASTA, GFF or author protein is a
             gzip cut in half (a truncated download): each must FAIL alone, not abort the run
"""
import gzip
import io
import os
import random

HERE = os.path.dirname(os.path.abspath(__file__))
BASES = "ACGT"
STOPS = {"TAA", "TAG", "TGA"}
SENSE = [a + b + c for a in BASES for b in BASES for c in BASES if a + b + c not in STOPS]
CODON = {}
for i, aa in enumerate("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"):
    CODON["TCAG"[i // 16] + "TCAG"[(i // 4) % 4] + "TCAG"[i % 4]] = aa
COMP = str.maketrans("ACGT", "TGCA")

# (gene, seqid, strand, exons for t1, exons for t2 or None); 1-based inclusive coords
LAYOUT = [
    ("g1", "chr1", "+", [(301, 450), (601, 900)], [(601, 900)]),
    ("g2", "chr1", "-", [(1501, 2100)], None),
    ("g3", "chr2", "+", [(201, 650)], None),
]
SEQLEN = {"chr1": 3000, "chr2": 2000}


def revcomp(s):
    return s.translate(COMP)[::-1]


def translate(cds):
    return "".join(CODON[cds[i:i + 3]] for i in range(0, len(cds), 3))


def build(seed):
    rng = random.Random(seed)
    seqs = {k: [rng.choice(BASES) for _ in range(n)] for k, n in SEQLEN.items()}
    for gene, seqid, strand, ex1, ex2 in LAYOUT:
        n = sum(e - s + 1 for s, e in ex1)
        codons = ["ATG"] + [rng.choice(SENSE) for _ in range(n // 3 - 2)] + [rng.choice(sorted(STOPS))]
        if ex2:  # isoform t2 starts at the first base of its first exon: make that codon ATG
            offset = 0
            for s, e in ex1:
                if (s, e) == ex2[0]:
                    break
                offset += e - s + 1
            assert offset % 3 == 0
            codons[offset // 3] = "ATG"
        cds = "".join(codons)
        if strand == "-":
            cds = revcomp(cds)
        pos = 0
        for s, e in ex1:
            seqs[seqid][s - 1:e] = list(cds[pos:pos + e - s + 1])
            pos += e - s + 1
    return {k: "".join(v) for k, v in seqs.items()}


def tx_cds(genome, seqid, strand, exons):
    s = "".join(genome[seqid][a - 1:b] for a, b in exons)
    return revcomp(s) if strand == "-" else s


def fasta_text(records, width=60):
    out = []
    for name, seq in records:
        out.append(">%s\n" % name)
        out.extend(seq[i:i + width] + "\n" for i in range(0, len(seq), width))
    return "".join(out)


def gff_text(prefix="", rename=None, cds_only=False, cds_phase="0"):
    rename = rename or {}
    lines = ["##gff-version 3\n"]
    for gene, seqid, strand, ex1, ex2 in LAYOUT:
        sid = rename.get(seqid, seqid)
        g = prefix + gene
        isoforms = [("t1", ex1)] + ([("t2", ex2)] if ex2 else [])
        if cds_only:
            for a, b in ex1:
                lines.append("%s\tfix\tCDS\t%d\t%d\t.\t%s\t0\tID=cds_%s\n" % (sid, a, b, strand, g))
            continue
        lo = min(a for _, ex in isoforms for a, _ in ex)
        hi = max(b for _, ex in isoforms for _, b in ex)
        lines.append("%s\tfix\tgene\t%d\t%d\t.\t%s\t.\tID=%s\n" % (sid, lo, hi, strand, g))
        for t, ex in isoforms:
            tid = "%s.%s" % (g, t)
            lines.append("%s\tfix\tmRNA\t%d\t%d\t.\t%s\t.\tID=%s;Parent=%s\n"
                         % (sid, ex[0][0], ex[-1][1], strand, tid, g))
            for k, (a, b) in enumerate(ex, 1):
                lines.append("%s\tfix\texon\t%d\t%d\t.\t%s\t.\tID=%s.exon%d;Parent=%s\n"
                             % (sid, a, b, strand, tid, k, tid))
            for k, (a, b) in enumerate(ex, 1):
                lines.append("%s\tfix\tCDS\t%d\t%d\t.\t%s\t%s\tID=%s.cds%d;Parent=%s\n"
                             % (sid, a, b, strand, cds_phase, tid, k, tid))
    return "".join(lines)


def gzip_member(data):
    buf = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=buf, mtime=0) as fh:
        fh.write(data)
    return buf.getvalue()


def write(name, text, gz=False):
    """gz=True: one gzip member; gz=<list of str>: one gzip member per chunk (multi-member)."""
    path = os.path.join(HERE, name)
    data = text.encode()
    if isinstance(gz, list):
        assert "".join(gz) == text
        data = b"".join(gzip_member(chunk.encode()) for chunk in gz)
    elif gz:
        data = gzip_member(data)
    with open(path, "wb") as fh:
        fh.write(data)


def write_truncated_gz(name, text):
    """A single-member gzip cut in half: reading it raises EOFError / gzip exits 1."""
    data = gzip_member(text.encode())
    with open(os.path.join(HERE, name), "wb") as fh:
        fh.write(data[: len(data) // 2])


def genome_fasta(genome):
    return fasta_text(sorted(genome.items()))


def main():
    seeds = {"good": 1, "bad_seqid": 2, "dup": 3, "cds_only": 4, "author": 5, "gz": 6, "agat_crash": 7,
             "trunc_fasta": 8, "trunc_gff": 9, "trunc_protein": 10}
    genomes = {k: build(v) for k, v in seeds.items()}

    write("good.fa", genome_fasta(genomes["good"]))
    write("good.gff3", gff_text("good_"))
    write("gz.fa.gz", genome_fasta(genomes["gz"]), gz=True)
    write("gz.gff3.gz", gff_text("gz_"), gz=True)
    gz_gff = gff_text("gz_")
    starts = [i for i, line in enumerate(gz_gff.splitlines(True)) if "\tgene\t" in line]
    lines = gz_gff.splitlines(True)
    bounds = [0] + starts[1:] + [len(lines)]
    write("gz_multi.gff3.gz", gz_gff, gz=["".join(lines[a:b]) for a, b in zip(bounds, bounds[1:])])
    write("bad_seqid.fa", genome_fasta(genomes["bad_seqid"]))
    write("bad_seqid.gff3", gff_text("bad_", rename={"chr2": "chrX"}))
    for d in ("dupA", "dupB"):
        write(d + ".fa", genome_fasta(genomes["dup"]))
        write(d + ".gff3", gff_text("dup_"))
    write("agat_crash.fa", genome_fasta(genomes["agat_crash"]))
    write("agat_crash.gff3", gff_text("crash_", cds_phase="x"))
    write("cds_only.fa", genome_fasta(genomes["cds_only"]))
    write("cds_only.gff3", gff_text("co_", cds_only=True))
    g = genomes["cds_only"]
    write("cds_only.expected.clean.faa", fasta_text(
        [("co_%s" % gene, translate(tx_cds(g, seqid, strand, ex1)).rstrip("*"))
         for gene, seqid, strand, ex1, _ in LAYOUT]))

    g = genomes["author"]
    write("author.fa", genome_fasta(g))
    write("author.gff3", gff_text("au_"))
    author = []
    for gene, seqid, strand, ex1, _ in LAYOUT:  # t1 is the longest isoform of every gene
        author.append(("au_%s.t1.p1" % gene, translate(tx_cds(g, seqid, strand, ex1))))
    for _, p in author:
        assert p.startswith("M") and p.endswith("*") and "*" not in p[:-1]
    write("author.protein.faa", fasta_text([(n + " author description", p) for n, p in author], width=70))
    write("author.expected.clean.faa", fasta_text([(n, p.rstrip("*")) for n, p in author]))
    write("author_unmapped.protein.faa", fasta_text([("unrelated_%d" % i, p) for i, (_, p) in enumerate(author, 1)]))

    write_truncated_gz("trunc_fasta.fa.gz", genome_fasta(genomes["trunc_fasta"]))
    write("trunc_fasta.gff3", gff_text("tf_"))
    write("trunc_gff.fa", genome_fasta(genomes["trunc_gff"]))
    write_truncated_gz("trunc_gff.gff3.gz", gff_text("tg_"))
    g = genomes["trunc_protein"]
    write("trunc_protein.fa", genome_fasta(g))
    write("trunc_protein.gff3", gff_text("tp_"))
    write_truncated_gz("trunc_protein.faa.gz", fasta_text(
        [("tp_%s.t1" % gene, translate(tx_cds(g, seqid, strand, ex1))) for gene, seqid, strand, ex1, _ in LAYOUT]))

    sheets = {
        "samplesheet_mixed.csv": ["good", "bad_seqid", "dupA", "dupB"],
        "samplesheet_dup.csv": ["dupA", "dupB"],
        "samplesheet_cds_only.csv": ["cds_only"],
        "samplesheet_crash.csv": ["good", "agat_crash"],
    }
    for name, ids in sheets.items():
        write(name, "id,fasta,gff,protein\n" + "".join(
            "%s,@FIX@/%s.fa,@FIX@/%s.gff3,\n" % (i, i, i) for i in ids))
    write("samplesheet_author.csv", "id,fasta,gff,protein\n"
          "author,@FIX@/author.fa,@FIX@/author.gff3,@FIX@/author.protein.faa\n")
    write("samplesheet_gz.csv", "id,fasta,gff,protein\n"
          "good,@FIX@/good.fa,@FIX@/good.gff3,\n"
          "gz,@FIX@/gz.fa.gz,@FIX@/gz.gff3.gz,\n")
    # ncrna_crash: a valid sample (author's genome and GFF) whose CMSCAN_MERGE a test config breaks
    write("samplesheet_ncrna_crash.csv", "id,fasta,gff,protein\n"
          "good,@FIX@/good.fa,@FIX@/good.gff3,\n"
          "ncrna_crash,@FIX@/author.fa,@FIX@/author.gff3,\n")
    write("samplesheet_unreadable.csv", "id,fasta,gff,protein\n"
          "good,@FIX@/good.fa,@FIX@/good.gff3,\n"
          "trunc_fasta,@FIX@/trunc_fasta.fa.gz,@FIX@/trunc_fasta.gff3,\n"
          "trunc_gff,@FIX@/trunc_gff.fa,@FIX@/trunc_gff.gff3.gz,\n"
          "trunc_protein,@FIX@/trunc_protein.fa,@FIX@/trunc_protein.gff3,@FIX@/trunc_protein.faa.gz\n")


if __name__ == "__main__":
    main()
