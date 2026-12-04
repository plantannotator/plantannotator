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


def scan_records(path):
    """Binary scan: return list of [start, end, seq_len, ends_with_newline]."""
    recs = []
    pos = 0
    with open(path, "rb") as fh:
        for line in fh:
            n = len(line)
            if line.startswith(b">"):
                recs.append([pos, pos + n, 0, line.endswith((b"\n", b"\r"))])
            elif recs:
                recs[-1][1] = pos + n
                recs[-1][2] += len(line.strip())
                recs[-1][3] = line.endswith((b"\n", b"\r"))
            pos += n
    return recs


def copy_range(src, dst, start, end, chunk=1 << 20):
    src.seek(start)
    left = end - start
    while left > 0:
        buf = src.read(min(chunk, left))
        if not buf:
            break
        dst.write(buf)
        left -= len(buf)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--bins", required=True, type=int)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    if a.bins < 1:
        sys.exit("--bins must be >= 1")
    recs = scan_records(a.fasta)
    if not recs:
        print("ERROR: no sequences in input FASTA", file=sys.stderr)
        return 2
    nbins = min(a.bins, len(recs))
    heap = [(0, i) for i in range(nbins)]
    heapq.heapify(heap)
    members = [[] for _ in range(nbins)]
    for idx in sorted(range(len(recs)), key=lambda i: (-recs[i][2], i)):
        load, b = heapq.heappop(heap)
        members[b].append(idx)
        heapq.heappush(heap, (load + recs[idx][2], b))
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    for b, idxs in enumerate(members):
        with open(out / f"bin{b:03d}.fa", "wb") as dst, open(a.fasta, "rb") as src:
            for i in sorted(idxs):
                copy_range(src, dst, recs[i][0], recs[i][1])
                if not recs[i][3]:
                    dst.write(b"\n")
    total = sum(r[2] for r in recs)
    (out / "genome_size.txt").write_text(f"{total}\n")
    (out / "zmb.txt").write_text(f"{total / 1e6:.4f}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
