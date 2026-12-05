#!/usr/bin/env python3
"""Convert Infernal cmscan --fmt 2 --tblout to GFF3.

fmt 2 columns (0-based): 1 CM name, 2 CM accession, 3 target sequence name,
5 clan, 9 seq from, 10 seq to, 11 strand, 16 score, 17 E-value, 18 inc,
19 olp, 28+ description. Kept: inc == "!" and olp != "=" (hit overlapping a
higher-scoring hit of any family; no --oclan). Feature IDs are assigned after sorting.
"""
import argparse
import sys


def guess_type(rfam_id, desc):
    d = (rfam_id + ' ' + desc).lower()
    if 'mir' in rfam_id.lower() or 'microrna' in d or 'mirna' in d:
        return 'miRNA'
    if 'snor' in d or 'snorna' in d:
        return 'snoRNA'
    if 'snrna' in d or 'spliceosomal' in d or rfam_id in ('U1', 'U2', 'U4', 'U5', 'U6', 'U11', 'U12', 'U4atac', 'U6atac'):
        return 'snRNA'
    if 'rrna' in d or 'ribosomal' in d or 'lsu_' in d or 'ssu_' in d or rfam_id.startswith('5S') or '5_8s' in d:
        return 'rRNA'
    if 'trna' in d:
        return 'tRNA'
    return 'ncRNA'


def enc(v):
    out = []
    for ch in v:
        if ch in ";=,&%" or ord(ch) < 0x20 or ord(ch) == 0x7f:
            out.append("%%%02X" % ord(ch))
        else:
            out.append(ch)
    return "".join(out)


def parse(path):
    hits = []
    with open(path) as fh:
        for line in fh:
            if line.startswith('#') or not line.strip():
                continue
            p = line.split()
            if len(p) < 20 or p[18] != '!' or p[19] == '=':
                continue
            f, t = int(p[9]), int(p[10])
            desc = ' '.join(p[28:])
            hits.append(dict(name=p[1], acc=p[2], seqid=p[3], clan=p[5], start=min(f, t),
                             end=max(f, t), strand=p[11], score=p[16], evalue=p[17],
                             desc=desc, type=guess_type(p[1], desc)))
    hits.sort(key=lambda h: (h['seqid'], h['start'], h['end'], h['strand'], h['name']))
    return hits


def fmt(i, h):
    attrs = (f"ID=ncRNA_{i:06d};Name={enc(h['name'])};rfam_acc={enc(h['acc'])};"
             f"clan={enc(h['clan'])};evalue={enc(h['evalue'])};description={enc(h['desc'])}")
    return '\t'.join([h['seqid'], 'Infernal', h['type'], str(h['start']), str(h['end']),
                      h['score'], h['strand'], '.', attrs]) + '\n'


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tbl", required=True)
    ap.add_argument("--out-all", required=True)
    ap.add_argument("--out-mirna", required=True)
    a = ap.parse_args()
    hits = parse(a.tbl)
    with open(a.out_all, "w") as fa, open(a.out_mirna, "w") as fm:
        fa.write("##gff-version 3\n")
        fm.write("##gff-version 3\n")
        for i, h in enumerate(hits, 1):
            row = fmt(i, h)
            fa.write(row)
            if h['type'] == 'miRNA':
                fm.write(row)


if __name__ == "__main__":
    sys.exit(main())
