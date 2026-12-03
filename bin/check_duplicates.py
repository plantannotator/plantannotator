#!/usr/bin/env python3
"""Cross-sample md5 duplicate check for plantannotator inputs.

Input table (TSV, optional header `id<TAB>kind<TAB>md5`): one row per
sample/kind, kind in {fasta, gff, protein}. md5 is computed on decompressed
content upstream. Only samples with different ids are compared, and only
within the same kind. An empty md5 or `-` means "no file" and is ignored.

Two samples with the same FASTA *and* the same GFF are the same input twice:
both are FAIL (WARN with --allow-duplicate). Any other shared file (for example
one assembly with two annotation versions: same FASTA, different GFF) is only
a WARN, so such samples can be compared in one run.
`UNREADABLE` means the file could not be decompressed / read to the end: that
sample is FAIL (also with --allow-duplicate) and the marker is never compared.

Output JSON (sorted keys): {"<id>": {"status": "PASS|WARN|FAIL",
"duplicates_with": ["<otherid>:<kind>", ...]}}, where status is the worst
over all partners, one entry per id seen, plus
"unreadable": [<kind>, ...] for a sample with an UNREADABLE file (status FAIL); if
that sample also shares files with another one, "duplicate_status" keeps the
duplicate's own severity (WARN or FAIL).

Exit 0 after writing the report; non-zero means a malformed table, which is a
pipeline error rather than a sample status. Standard library only.
"""
import argparse
import json
import sys
from collections import defaultdict

KINDS = ("fasta", "gff", "protein")
UNREADABLE = "UNREADABLE"
HEADER = ["id", "kind", "md5"]


def read_table(path):
    """Return ({kind: {md5: set(ids)}}, set of all ids, {id: [unreadable kinds]})."""
    groups = {k: defaultdict(set) for k in KINDS}
    ids = set()
    unreadable = defaultdict(list)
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
            if md5 == UNREADABLE:
                unreadable[sid].append(kind)
                continue
            groups[kind][md5].add(sid)
    return groups, ids, unreadable


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--table", required=True, help="TSV with columns id, kind, md5")
    ap.add_argument("--allow-duplicate", action="store_true",
                    help="report samples with the same FASTA and GFF as WARN instead of FAIL")
    ap.add_argument("--out", required=True, help="output JSON path")
    args = ap.parse_args()

    groups, ids, unreadable = read_table(args.table)
    shared = defaultdict(set)   # (a, b) -> kinds whose md5 a and b share
    for kind, by_md5 in groups.items():
        for members in by_md5.values():
            for a in members:
                for b in members:
                    if a != b:
                        shared[(a, b)].add(kind)

    dup_status = "WARN" if args.allow_duplicate else "FAIL"
    report = {i: {"status": "PASS", "duplicates_with": []} for i in ids}
    for (a, b), kinds in shared.items():
        report[a]["duplicates_with"].extend(f"{b}:{k}" for k in kinds)
        # same FASTA and same GFF = the same input twice; anything else is only a WARN
        status = dup_status if {"fasta", "gff"} <= kinds else "WARN"
        if status == "FAIL" or report[a]["status"] == "PASS":
            report[a]["status"] = status
    for r in report.values():
        r["duplicates_with"].sort()
    for i, kinds in unreadable.items():
        if report[i]["duplicates_with"]:
            # keep the duplicate's own severity: the FAIL below comes from the unreadable file
            report[i]["duplicate_status"] = report[i]["status"]
        report[i]["status"] = "FAIL"
        report[i]["unreadable"] = sorted(set(kinds), key=KINDS.index)
    with open(args.out, "w") as fh:
        json.dump(report, fh, indent=2, sort_keys=True)
        fh.write("\n")


if __name__ == "__main__":
    main()
