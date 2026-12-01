#!/usr/bin/env python3
"""Structural checks on plantannotator inputs.

Subcommands:
  raw   check a raw genome FASTA + GFF3 pair (first QC gate)
  post  check normalized GFF3 + extracted proteins (+ optional author proteins)

The script always exits 0 after writing its JSON report; a non-zero exit means
the script itself failed (e.g. unreadable or corrupt input), which is a
pipeline error rather than a sample FAIL. Standard library only; sequences are
streamed so only {seqid: length} is kept in memory.
"""
import argparse
import gzip
import json
import re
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


SUFFIX_RULES = [re.compile(r"\.p\d+$"), re.compile(r"-P[A-Z]$"),
                re.compile(r"-R[A-Z]$"), re.compile(r"\.\d+$")]


def normalize_id(s):
    """Strip isoform/protein suffixes; each rule applied once, in order."""
    for rx in SUFFIX_RULES:
        s = rx.sub("", s)
    return s


def read_fasta_seqs(path):
    """Return [(id, seq)] in file order (id = first header token)."""
    out, cur, buf = [], None, []
    with open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if cur is not None:
                    out.append((cur, "".join(buf)))
                parts = line[1:].split()
                cur, buf = (parts[0] if parts else ""), []
            elif cur is not None:
                buf.append(line.strip())
    if cur is not None:
        out.append((cur, "".join(buf)))
    return out


def gff_genes_transcripts(path):
    """Return (gene_ids list, {transcript_id: gene_id or None}) from gene/mRNA/transcript."""
    genes, tx = [], {}
    with open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith("##FASTA"):
                break
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 9 or cols[2] not in ("gene", "mRNA", "transcript"):
                continue
            attrs = dict(kv.split("=", 1) for kv in cols[8].split(";") if "=" in kv)
            fid = attrs.get("ID")
            if not fid:
                continue
            if cols[2] == "gene":
                genes.append(fid)
            else:
                tx[fid] = attrs.get("Parent", "").split(",")[0] or None
    return genes, tx


def clean_seq(s):
    return s.rstrip("*").upper()


def _norm_index(ids):
    """normalized key -> sorted list of distinct IDs sharing it."""
    idx = {}
    for i in ids:
        idx.setdefault(normalize_id(i), set()).add(i)
    return {k: sorted(v) for k, v in idx.items()}


def author_checks(author, genes, tx, ext, min_map):
    all_genes = set(genes) | set(g for g in tx.values() if g)
    t_norm, g_norm = _norm_index(tx), _norm_index(all_genes)
    # longest extracted isoform per gene
    longest = {}
    for t, seq in ext.items():
        g = tx.get(t)
        if g and (g not in longest or len(seq) > len(ext[longest[g]])):
            longest[g] = t
    n_map = compared = identical = 0
    ambiguous = []
    for aid, aseq in author:
        k = normalize_id(aid)
        t = g = None
        if aid in tx:                      # 1. exact transcript
            t = aid
        elif aid in all_genes:             # 2. exact gene
            g = aid
        elif k in t_norm:                  # 3. normalized transcript
            t = t_norm[k][0]
            if len(t_norm[k]) > 1:
                ambiguous.append(aid)
        elif k in g_norm:                  # 4. normalized gene
            g = g_norm[k][0]
            if len(g_norm[k]) > 1:
                ambiguous.append(aid)
        else:
            continue
        n_map += 1
        if t is not None:
            ref = t if t in ext else None
        else:
            ref = longest.get(g)
        if ref is not None:
            compared += 1
            identical += clean_seq(aseq) == clean_seq(ext[ref])
    n = len(author)
    rate = round(n_map / n, 4) if n else 0.0
    checks = [check("author_protein_map_rate", "PASS" if rate >= min_map else "FAIL", rate,
                    "%d/%d author proteins map to GFF transcript or gene IDs" % (n_map, n))]
    afrac = round(len(ambiguous) / n, 4) if n else 0.0
    checks.append(check("author_protein_ambiguous_ids", "WARN" if afrac > 0.10 else "PASS", afrac,
                        "%d author proteins resolved only via a normalized key shared by 2+ GFF IDs%s"
                        % (len(ambiguous), (": " + ", ".join(ambiguous[:MAX_EXAMPLES])) if ambiguous else "")))
    if compared:
        frac = round(identical / compared, 4)
        checks.append(check("author_protein_seq_identical", "PASS" if frac >= 0.90 else "WARN", frac,
                            "identical %d/%d compared; %d mapped but not compared (non-extracted isoforms)"
                            % (identical, compared, n_map - compared)))
    else:
        checks.append(check("author_protein_seq_identical", "WARN", None,
                            "no author protein could be compared with an extracted protein; "
                            "%d mapped but not compared (non-extracted isoforms)" % n_map))
    return checks


def run_post(args):
    genes, tx = gff_genes_transcripts(args.gff)
    ext = dict(read_fasta_seqs(args.extracted_proteins))
    n_internal = sum(1 for s in ext.values() if "*" in s.rstrip("*"))
    frac = round(n_internal / len(ext), 4) if ext else 0.0
    checks = [
        check("n_genes", "PASS" if genes else "FAIL", len(genes),
              "%d gene features in normalized GFF" % len(genes)),
        check("n_extracted_proteins", "PASS" if ext else "FAIL", len(ext),
              "%d extracted proteins" % len(ext)),
        check("internal_stop_fraction", "PASS", frac,
              "%d/%d extracted proteins contain an internal stop (report only)" % (n_internal, len(ext))),
    ]
    if args.author_proteins:
        checks += author_checks(read_fasta_seqs(args.author_proteins), genes, tx, ext, args.min_protein_map)
    status = max((c["status"] for c in checks), key=SEVERITY.get)
    with open(args.out, "w") as fh:
        json.dump({"id": args.id, "stage": "post", "status": status, "checks": checks}, fh, indent=2)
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
    post = sub.add_parser("post", help="check normalized GFF3 + extracted/author proteins")
    post.add_argument("--id", required=True)
    post.add_argument("--gff", required=True)
    post.add_argument("--extracted-proteins", required=True)
    post.add_argument("--author-proteins")
    post.add_argument("--min-protein-map", type=float, default=0.90)
    post.add_argument("--out", required=True)
    post.set_defaults(func=run_post)
    return p


def main(argv=None):
    args = build_parser().parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
