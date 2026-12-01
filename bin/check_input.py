#!/usr/bin/env python3
"""Structural checks on plantannotator inputs.

Subcommands:
  raw   check a raw genome FASTA + GFF3 pair (first QC gate)

The script always exits 0 after writing its JSON report; a non-zero exit means
the script itself failed (e.g. unreadable or corrupt input), which is a
pipeline error rather than a sample FAIL. Standard library only; sequences are
streamed so only {seqid: length} is kept in memory.
"""
import argparse
import gzip
import json
import sys
from collections import Counter

SEVERITY = {"PASS": 0, "WARN": 1, "FAIL": 2}
MAX_EXAMPLES = 5


def open_text(path):
    """Open plain or gzip-compressed text, detecting gzip by magic bytes."""
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt", encoding="utf-8-sig", errors="replace", newline="")
    return open(path, "r", encoding="utf-8-sig", errors="replace", newline="")


def fasta_lengths(path):
    """Stream a FASTA; return ({id: length}, [duplicated ids])."""
    lengths, dups = {}, []
    current, dup_current = None, False
    with open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                parts = line[1:].split()
                current = parts[0] if parts else ""
                if current in lengths:
                    if current not in dups:
                        dups.append(current)
                    dup_current = True
                else:
                    lengths[current] = 0
                    dup_current = False
            elif current is not None and not dup_current:
                lengths[current] += len(line.strip())
    return lengths, dups


def parse_gff(path, seqlen):
    """Stream a GFF3; collect inventory, seqid and coordinate problems."""
    inventory = Counter()
    seqids, missing = set(), []
    bad_coords, short_lines, total = [], 0, 0
    n_bad_coords = 0
    with open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith("##FASTA"):
                break
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 9:
                short_lines += 1
                continue
            total += 1
            seqid, ftype = cols[0], cols[2]
            inventory[ftype] += 1
            if seqid not in seqids:
                seqids.add(seqid)
                if seqid not in seqlen:
                    missing.append(seqid)
            if seqid not in seqlen:
                continue  # reported by the seqid check
            try:
                start, end = int(cols[3]), int(cols[4])
                ok = start >= 1 and start <= end and end <= seqlen[seqid]
            except ValueError:
                ok = False
            if not ok:
                n_bad_coords += 1
                if len(bad_coords) < MAX_EXAMPLES:
                    bad_coords.append("%s:%s-%s(%s)" % (seqid, cols[3], cols[4], ftype))
    return inventory, missing, n_bad_coords, bad_coords, short_lines, total


def gff_model(inv):
    has_gene = inv.get("gene", 0) > 0
    has_mrna = inv.get("mRNA", 0) > 0 or inv.get("transcript", 0) > 0
    if has_mrna:
        return "gene_mrna" if has_gene else "mrna_only"
    if inv.get("CDS", 0) > 0:
        return "cds_only"
    return "none"


def check(name, status, value, message):
    return {"name": name, "status": status, "value": value, "message": message}


def run_raw(args):
    seqlen, dups = fasta_lengths(args.fasta)
    inv, missing, n_bad, bad_examples, short_lines, total = parse_gff(args.gff, seqlen)
    model = gff_model(inv)

    inventory = dict(inv)
    for key in ("gene", "mRNA", "CDS"):
        inventory.setdefault(key, 0)

    checks = [
        check("fasta_duplicate_ids", "FAIL" if dups else "PASS", len(dups),
              "duplicated FASTA IDs: " + ", ".join(dups[:MAX_EXAMPLES]) if dups
              else "no duplicated FASTA IDs"),
        check("gff_seqid_in_fasta", "FAIL" if missing else "PASS", len(missing),
              "GFF seqids missing from FASTA: " + ", ".join(missing[:MAX_EXAMPLES]) if missing
              else "all GFF seqids present in FASTA"),
        check("gff_coords_in_bounds", "FAIL" if n_bad else "PASS", n_bad,
              "features out of bounds: " + ", ".join(bad_examples) if n_bad
              else "all feature coordinates within sequence bounds"),
        check("gff_feature_inventory",
              {"gene_mrna": "PASS", "mrna_only": "PASS", "cds_only": "WARN", "none": "FAIL"}[model],
              total,
              "model=%s; %d feature lines; skipped %d lines with fewer than 9 columns"
              % (model, total, short_lines)),
    ]
    status = max((c["status"] for c in checks), key=SEVERITY.get)
    report = {"id": args.id, "stage": "raw", "status": status, "checks": checks,
              "feature_inventory": inventory, "gff_model": model}
    with open(args.out, "w") as fh:
        json.dump(report, fh, indent=2)
        fh.write("\n")
    return 0


def build_parser():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = p.add_subparsers(dest="cmd", required=True)
    raw = sub.add_parser("raw", help="structural check of raw FASTA + GFF3")
    raw.add_argument("--id", required=True)
    raw.add_argument("--fasta", required=True)
    raw.add_argument("--gff", required=True)
    raw.add_argument("--out", required=True)
    raw.set_defaults(func=run_raw)
    return p


def main(argv=None):
    args = build_parser().parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
