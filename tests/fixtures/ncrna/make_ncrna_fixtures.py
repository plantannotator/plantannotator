#!/usr/bin/env python3
"""Build tests/fixtures/ncrna/multi.fa and rrna.fa.

    python3 tests/fixtures/ncrna/make_ncrna_fixtures.py --seed-sto RF00002.sto \
        [--seq-name D10840.1/200-355]

Run from anywhere; paths are resolved from this file. Python 3, standard library only.
Output is deterministic (fixed seed): re-running gives byte-identical files.

multi.fa : assets/test_data/genome.fa.gz (one 1,500,000 bp sequence) cut into 5 sequences
           seg1..seg5 of 300,000 bp (the last one takes any remainder). seg2..seg5 get a
           description in the header (`>seg2 test description`). 60 bp lines.
rrna.fa  : rrna_pos  5,000 bp random sequence (GC 0.5, seed 20261204) with a plant 5.8S rRNA
                     (the Rfam RF00002 SEED sequence --seq-name, ungapped, U->T) embedded in the middle.
           telo_start 3,000 bp: 2,000 bp of CCCTAAA repeats (no G) followed by random sequence.
--seed-sto is the Stockholm alignment of Rfam RF00002 (5_8S_rRNA), downloaded from
https://rfam.org/family/RF00002/alignment/stockholm .
"""
import argparse
import gzip
import os
import random

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
GENOME = os.path.join(ROOT, "assets", "test_data", "genome.fa.gz")
NSEG, SEGLEN = 5, 300000


def wrap(seq, w=60):
    return "".join(seq[i:i + w] + "\n" for i in range(0, len(seq), w))


def read_genome(path):
    with gzip.open(path, "rt") as fh:
        lines = fh.read().split("\n")
    assert lines[0].startswith(">")
    return "".join(lines[1:]).upper()


def seed_seq(sto, name):
    with open(sto) as fh:
        for line in fh:
            if line.startswith(name + " ") or line.startswith(name + "\t"):
                s = line.split()[1].upper().replace("U", "T")
                return "".join(c for c in s if c in "ACGT")
    raise SystemExit("sequence %s not found in %s" % (name, sto))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--seed-sto", required=True)
    ap.add_argument("--seq-name", default="D10840.1/200-355")
    ap.add_argument("--outdir", default=HERE)
    a = ap.parse_args()

    g = read_genome(GENOME)
    with open(os.path.join(a.outdir, "multi.fa"), "w") as fh:
        for i in range(NSEG):
            seg = g[i * SEGLEN:(i + 1) * SEGLEN] if i < NSEG - 1 else g[i * SEGLEN:]
            fh.write(">seg%d%s\n" % (i + 1, "" if i == 0 else " test description") + wrap(seg))

    rng = random.Random(20261204)
    rnd = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    rrna = seed_seq(a.seed_sto, a.seq_name)
    flank = (5000 - len(rrna)) // 2
    pos = rnd(flank) + rrna + rnd(5000 - flank - len(rrna))
    telo = ("CCCTAAA" * 286)[:2000] + rnd(1000)
    assert len(pos) == 5000 and len(telo) == 3000
    with open(os.path.join(a.outdir, "rrna.fa"), "w") as fh:
        fh.write(">rrna_pos\n" + wrap(pos) + ">telo_start\n" + wrap(telo))


if __name__ == "__main__":
    main()
