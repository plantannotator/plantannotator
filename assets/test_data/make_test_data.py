#!/usr/bin/env python3
"""Build the `-profile test` dataset from Ensembl Plants release 63 (TAIR10 / Araport11) files.

    python3 assets/test_data/make_test_data.py \\
        --dna  Arabidopsis_thaliana.TAIR10.dna.chromosome.4.fa.gz \\
        --gff  Arabidopsis_thaliana.TAIR10.63.chromosome.4.gff3.gz \\
        --pep  Arabidopsis_thaliana.TAIR10.pep.all.fa.gz \\
        --outdir assets/test_data

Download URLs and md5s are in README.md next to this script. Standard library only; the output
is deterministic (gzip mtime 0, no file name in the gzip header).

Writes:
  genome.fa.gz       chromosome 4, bases 1..1,500,000, header `>4`
  annotation.gff3.gz every top-level feature (gene / ncRNA_gene, any biotype) lying fully inside
                     1..1,500,000 with all of its descendants, in source order. The chromosome
                     line is dropped and ##sequence-region rewritten to 1..1,500,000. Ensembl's
                     type prefixes `gene:` and `transcript:` are removed from ID / Parent values,
                     which restores the native Araport11 IDs (AT4G00005, AT4G00005.1) used by the
                     peptide FASTA. CDS IDs keep their `CDS:` prefix, since a bare CDS ID would
                     duplicate its mRNA ID.
  proteins.faa.gz    the "author protein": one peptide per protein-coding gene of the subset, the
                     longest one (ties: Ensembl_canonical transcript, then smallest ID), with the
                     Ensembl header kept verbatim.
"""
import argparse
import gzip
import os
import re
import sys

END = 1_500_000
SEQID = "4"


def gz_text(path):
    return gzip.open(path, "rt", encoding="utf-8", newline="")


def gz_write(path, text):
    with open(path, "wb") as fh:
        with gzip.GzipFile(fileobj=fh, mode="wb", mtime=0, filename="") as gz:
            gz.write(text.encode("utf-8"))


def read_fasta(path):
    recs, name, buf = [], None, []
    with gz_text(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if name is not None:
                    recs.append((name, "".join(buf)))
                name, buf = line[1:], []
            elif name is not None:
                buf.append(line.strip())
    if name is not None:
        recs.append((name, "".join(buf)))
    return recs


def wrap(seq, width=60):
    return "".join(seq[i:i + width] + "\n" for i in range(0, len(seq), width))


def attrs_of(col9):
    return dict(kv.split("=", 1) for kv in col9.split(";") if "=" in kv)


def strip_prefix(value):
    return ",".join(re.sub(r"^(gene|transcript):", "", v) for v in value.split(","))


def rewrite_ids(col9):
    out = []
    for kv in col9.split(";"):
        if kv.startswith("ID=") or kv.startswith("Parent="):
            key, val = kv.split("=", 1)
            kv = "%s=%s" % (key, strip_prefix(val))
        out.append(kv)
    return ";".join(out)


def subset_gff(path):
    headers, features = [], []
    with gz_text(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if not line or line == "###":
                continue
            if line.startswith("#"):
                if line.startswith("##sequence-region"):
                    line = "##sequence-region   %s 1 %d" % (SEQID, END)
                headers.append(line)
                continue
            cols = line.split("\t")
            if cols[0] != SEQID or cols[2] == "chromosome":
                continue
            features.append(cols)
    # Keep top-level features fully inside the range and all their descendants.
    keep_ids = set()
    kept = []
    for cols in features:
        a = attrs_of(cols[8])
        parents = [p for p in a.get("Parent", "").split(",") if p]
        if not parents:
            if int(cols[3]) >= 1 and int(cols[4]) <= END:
                kept.append(cols)
                if "ID" in a:
                    keep_ids.add(a["ID"])
        elif any(p in keep_ids for p in parents):
            if not all(p in keep_ids for p in parents):
                sys.exit("feature with parents inside and outside the subset: %s" % "\t".join(cols))
            kept.append(cols)
            if "ID" in a:
                keep_ids.add(a["ID"])
    for cols in kept:
        if int(cols[4]) > END:
            sys.exit("descendant extends past %d: %s" % (END, "\t".join(cols)))
    lines = headers + ["\t".join(cols[:8] + [rewrite_ids(cols[8])]) for cols in kept]
    return "\n".join(lines) + "\n", kept


def coding_genes(kept):
    """{gene_id: [(transcript_id, canonical)]} for genes with >=1 transcript that has a CDS."""
    tx_parent, canonical, has_cds = {}, {}, set()
    for cols in kept:
        a = attrs_of(rewrite_ids(cols[8]))
        if cols[2] == "CDS":
            has_cds.update(a["Parent"].split(","))
        elif "Parent" in a and "ID" in a:
            tx_parent[a["ID"]] = a["Parent"]
            canonical[a["ID"]] = "Ensembl_canonical" in a.get("tag", "").split(",")
    genes = {}
    for t in sorted(has_cds):
        genes.setdefault(tx_parent[t], []).append((t, canonical[t]))
    return genes


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--dna", required=True)
    ap.add_argument("--gff", required=True)
    ap.add_argument("--pep", required=True)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args(argv)
    os.makedirs(a.outdir, exist_ok=True)

    chrom = [r for r in read_fasta(a.dna) if r[0].split()[0] == SEQID]
    if len(chrom) != 1 or len(chrom[0][1]) < END:
        sys.exit("expected one sequence named %s of >= %d bp in %s" % (SEQID, END, a.dna))
    gz_write(os.path.join(a.outdir, "genome.fa.gz"), ">%s\n%s" % (SEQID, wrap(chrom[0][1][:END])))

    gff_text, kept = subset_gff(a.gff)
    gz_write(os.path.join(a.outdir, "annotation.gff3.gz"), gff_text)

    genes = coding_genes(kept)
    pep = {r[0].split()[0]: r for r in read_fasta(a.pep)}
    out = []
    for g in sorted(genes):
        cands = [(t, can) for t, can in genes[g] if t in pep]
        if not cands:
            sys.exit("no peptide for coding gene %s" % g)
        t = min(cands, key=lambda c: (-len(pep[c[0]][1]), not c[1], c[0]))[0]
        out.append(">%s\n%s" % (pep[t][0], wrap(pep[t][1])))
    gz_write(os.path.join(a.outdir, "proteins.faa.gz"), "".join(out))
    print("genome: 1 sequence, %d bp; gff: %d features; coding genes / proteins: %d"
          % (END, len(kept), len(out)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
