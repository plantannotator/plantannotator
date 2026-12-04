#!/usr/bin/env python3
"""Greedy genome binning for parallel cmscan.

Sequences (never split) are sorted by length, longest first, and each is put
into the bin with the smallest (load, bin_index). Records are copied verbatim
(header text and line endings) and written in original file order per bin.
Writes binNNN.fa, genome_size.txt (total bp) and zmb.txt (total Mb, 4 decimals).
"""
import argparse
import heapq
import sys
from pathlib import Path


def read_records(path):
    """Return list of [verbatim_text, length]; raw text keeps header and newlines."""
    recs = []
    with open(path, newline="") as fh:
        for line in fh:
            if line.startswith(">"):
                recs.append([line if line.endswith(("\n", "\r")) else line + "\n", 0])
            elif recs:
                s = line.rstrip("\r\n")
                if not s.strip():
                    continue
                recs[-1][1] += len(s.strip())
                recs[-1][0] += line if line.endswith(("\n", "\r")) else line + "\n"
    return recs


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--bins", required=True, type=int)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    if a.bins < 1:
        sys.exit("--bins must be >= 1")
    recs = read_records(a.fasta)
    if not recs:
        print("ERROR: no sequences in input FASTA", file=sys.stderr)
        return 2
    nbins = min(a.bins, len(recs))
    heap = [(0, i) for i in range(nbins)]
    heapq.heapify(heap)
    members = [[] for _ in range(nbins)]
    for idx in sorted(range(len(recs)), key=lambda i: (-recs[i][1], i)):
        load, b = heapq.heappop(heap)
        members[b].append(idx)
        heapq.heappush(heap, (load + recs[idx][1], b))
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    for b, idxs in enumerate(members):
        with open(out / f"bin{b:03d}.fa", "w", newline="") as fh:
            fh.writelines(recs[i][0] for i in sorted(idxs))
    total = sum(r[1] for r in recs)
    (out / "genome_size.txt").write_text(f"{total}\n")
    (out / "zmb.txt").write_text(f"{total / 1e6:.4f}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
