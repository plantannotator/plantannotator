#!/usr/bin/env python3
"""Clean a protein FASTA: drop trailing '*', turn internal '*' into 'X'.

Headers are reduced to their first token; sequences are wrapped at 60 columns.
Report JSON: {"n_seqs","n_trailing_stop","n_internal_stop","n_empty"}
(n_internal_stop counts sequences, not characters). Standard library only.
"""
import argparse
import gzip
import json
import sys


def open_text(path):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt", encoding="utf-8-sig", errors="replace", newline="")
    return open(path, "r", encoding="utf-8-sig", errors="replace", newline="")


def records(path):
    cur, buf = None, []
    with open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if cur is not None:
                    yield cur, "".join(buf)
                parts = line[1:].split()
                cur, buf = (parts[0] if parts else ""), []
            elif cur is not None:
                buf.append(line.strip())
    if cur is not None:
        yield cur, "".join(buf)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--in", dest="inp", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--report", required=True)
    a = ap.parse_args(argv)
    n = trail = internal = empty = 0
    with open(a.out, "w") as out:
        for name, seq in records(a.inp):
            n += 1
            stripped = seq.rstrip("*")
            if stripped != seq:
                trail += 1
            if "*" in stripped:
                internal += 1
            seq = stripped.replace("*", "X")
            if not seq:
                empty += 1
            out.write(">%s\n" % name)
            for i in range(0, len(seq), 60):
                out.write(seq[i:i + 60] + "\n")
    with open(a.report, "w") as fh:
        json.dump({"n_seqs": n, "n_trailing_stop": trail,
                   "n_internal_stop": internal, "n_empty": empty}, fh, indent=2)
        fh.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
