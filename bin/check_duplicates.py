#!/usr/bin/env python3
"""Cross-sample md5 duplicate check for plantannotator inputs.

Input table (TSV, optional header `id<TAB>kind<TAB>md5`): one row per
sample/kind, kind in {fasta, gff, protein}. md5 is computed on decompressed
content upstream. Only samples with different ids are compared, and only
within the same kind. An empty md5 or `-` means "no file" and is ignored.

Output JSON (sorted keys): {"<id>": {"status": "PASS|WARN|FAIL",
"duplicates_with": ["<otherid>:<kind>", ...]}}, one entry per id seen.

Exit 0 after writing the report; non-zero means a malformed table, which is a
pipeline error rather than a sample status. Standard library only.
"""
import argparse
import json
import sys
from collections import defaultdict

KINDS = ("fasta", "gff", "protein")
HEADER = ["id", "kind", "md5"]


def read_table(path):
    """Return ({kind: {md5: set(ids)}}, set of all ids)."""
    groups = {k: defaultdict(set) for k in KINDS}
    ids = set()
    with open(path, "r", encoding="utf-8-sig", newline="") as fh:
        for n, raw in enumerate(fh, 1):
            line = raw.rstrip("\r\n")
            if not line.strip():
                continue
            fields = line.split("\t")
            if n == 1 and fields == HEADER:
                continue
            if len(fields) != 3:
                sys.exit(f"ERROR: {path}:{n}: expected 3 tab-separated fields, got {len(fields)}")
            sid, kind, md5 = (f.strip() for f in fields)
            if not sid:
                sys.exit(f"ERROR: {path}:{n}: empty id")
            if kind not in KINDS:
                sys.exit(f"ERROR: {path}:{n}: unknown kind {kind!r} (expected one of {', '.join(KINDS)})")
            ids.add(sid)
            if md5 in ("", "-"):
                continue
            groups[kind][md5].add(sid)
    return groups, ids


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--table", required=True, help="TSV with columns id, kind, md5")
    ap.add_argument("--allow-duplicate", action="store_true",
                    help="report duplicates as WARN instead of FAIL")
    ap.add_argument("--out", required=True, help="output JSON path")
    args = ap.parse_args()

    groups, ids = read_table(args.table)
    partners = {i: set() for i in ids}
    for kind, by_md5 in groups.items():
        for members in by_md5.values():
            for a in members:
                partners[a].update(f"{b}:{kind}" for b in members if b != a)

    dup_status = "WARN" if args.allow_duplicate else "FAIL"
    report = {i: {"status": dup_status if partners[i] else "PASS",
                  "duplicates_with": sorted(partners[i])} for i in ids}
    with open(args.out, "w") as fh:
        json.dump(report, fh, indent=2, sort_keys=True)
        fh.write("\n")


if __name__ == "__main__":
    main()
