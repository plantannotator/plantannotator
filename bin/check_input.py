#!/usr/bin/env python3
"""Structural checks on plantannotator inputs.

Subcommands:
  raw   check a raw genome FASTA + GFF3 pair (first QC gate)
  post  check normalized GFF3 + extracted proteins (+ optional author proteins)

An input that cannot be read to the end (truncated or corrupt gzip, I/O error)
is a sample FAIL (`input_readable` in raw, `author_protein_readable` in post), so
one bad download stops only its own sample. The script always exits 0 after
writing its JSON report; a non-zero exit means the script itself failed (e.g. a
malformed --raw-report), which is a pipeline error rather than a sample FAIL.
Standard library only; sequences are streamed so only {seqid: length} is kept
in memory.
"""
import argparse
import gzip
import json
import os
import re
import sys
import zlib
from collections import Counter

# What reading a truncated / corrupt (gzip) file raises: EOFError (truncated stream),
# gzip.BadGzipFile and other OSError (bad header, I/O), zlib.error (corrupt deflate data).
READ_ERRORS = (EOFError, OSError, zlib.error)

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


def read_error(kind, path, err):
    return "cannot read %s %s to the end (%s: %s); truncated or corrupt file?" % (
        kind, os.path.basename(path), type(err).__name__, err or "no detail")


def consume_fasta(path):
    """Read a FASTA to the end; return the number of records."""
    n = 0
    with open_text(path) as fh:
        for line in fh:
            n += line.startswith(">")
    return n


def write_json(path, obj):
    with open(path, "w") as fh:
        json.dump(obj, fh, indent=2)
        fh.write("\n")


def run_raw(args):
    inventory = {"gene": 0, "mRNA": 0, "CDS": 0}
    errors, read_ok = [], []
    try:
        seqlen, dups = fasta_lengths(args.fasta)
        read_ok.append("fasta")
    except READ_ERRORS as e:
        errors.append(read_error("fasta", args.fasta, e))
    try:  # read the GFF even when the FASTA failed, so every unreadable file is named
        inv, missing, n_bad, bad_examples, short_lines, total = parse_gff(args.gff, seqlen if not errors else {})
        read_ok.append("gff")
    except READ_ERRORS as e:
        errors.append(read_error("gff", args.gff, e))
    if args.protein:
        try:
            consume_fasta(args.protein)
            read_ok.append("protein")
        except READ_ERRORS as e:
            errors.append(read_error("protein", args.protein, e))
    if errors:
        # Partial results of an unreadable input are discarded: no structural verdict on half a file.
        write_json(args.out, {"id": args.id, "stage": "raw", "status": "FAIL",
                              "checks": [check("input_readable", "FAIL", len(errors), "; ".join(errors))],
                              "feature_inventory": inventory, "gff_model": "none"})
        return 0
    model = gff_model(inv)
    inventory.update(inv)

    checks = [
        check("input_readable", "PASS", 0, "read to the end: " + ", ".join(read_ok)),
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
    write_json(args.out, {"id": args.id, "stage": "raw", "status": status, "checks": checks,
                          "feature_inventory": inventory, "gff_model": model})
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


TX_TYPES = ("mRNA", "transcript")
# Attributes that name a transcript / gene in the main public sources (Ensembl Plants: ID
# transcript:<id> + transcript_id; NCBI RefSeq: ID rna-<acc> + Name / transcript_id, CDS
# protein_id; Phytozome: ID <id>.<assembly> + Name).
TX_ALIAS_ATTRS = ("ID", "Name", "transcript_id", "Alias")
GENE_ALIAS_ATTRS = ("ID", "Name", "gene_id", "locus_tag", "Alias")
CDS_ALIAS_ATTRS = ("protein_id",)
ID_PREFIX = re.compile(r"^(?:gene|transcript|mRNA|mrna|rna|RNA|cds|CDS|protein)[:-]")
PEP_SUFFIX = re.compile(r"\.p$")


def strip_prefix(s):
    return ID_PREFIX.sub("", s)


def _attr_values(attrs, keys):
    out = []
    for k in keys:
        for v in attrs.get(k, "").split(","):
            if v:
                out.append(v)
    return out


def read_post_gff(path):
    """Read a normalized GFF3 for the post check.

    Returns a dict with:
      genes      [gene ID, ...]
      tx         {transcript ID: parent gene ID or None}  (mRNA / transcript features)
      n_tx_lines number of mRNA / transcript feature lines
      tx_alias   {alias: set(transcript IDs)}  from transcript ID/Name/transcript_id/Alias and
                 CDS protein_id (mapped to the CDS Parent transcripts)
      gene_alias {alias: set(gene IDs)}        from gene ID/Name/gene_id/locus_tag/Alias
    """
    genes, tx, n_tx_lines = [], {}, 0
    tx_alias, gene_alias = {}, {}
    with open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith("##FASTA"):
                break
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 9 or cols[2] not in ("gene",) + TX_TYPES + ("CDS",):
                continue
            attrs = dict(kv.strip().split("=", 1) for kv in cols[8].split(";") if "=" in kv)
            if cols[2] == "CDS":
                parents = [t for t in attrs.get("Parent", "").split(",") if t]
                for v in _attr_values(attrs, CDS_ALIAS_ATTRS):
                    tx_alias.setdefault(v, set()).update(parents)
                continue
            fid = attrs.get("ID")
            if cols[2] in TX_TYPES:
                n_tx_lines += 1
            if not fid:
                continue
            if cols[2] == "gene":
                genes.append(fid)
                for v in _attr_values(attrs, GENE_ALIAS_ATTRS):
                    gene_alias.setdefault(v, set()).add(fid)
            else:
                tx[fid] = attrs.get("Parent", "").split(",")[0] or None
                for v in _attr_values(attrs, TX_ALIAS_ATTRS):
                    tx_alias.setdefault(v, set()).add(fid)
    # CDS protein_id may name a Parent that is not an mRNA/transcript feature: keep transcripts only
    known = set(tx)
    tx_alias = {k: v & known for k, v in tx_alias.items() if v & known}
    return {"genes": genes, "tx": tx, "n_tx_lines": n_tx_lines,
            "tx_alias": tx_alias, "gene_alias": gene_alias}


def clean_seq(s):
    return s.rstrip("*").upper()


def _rekey(index, fn):
    """{fn(key): union of targets}; keys mapping to an empty string are dropped."""
    out = {}
    for k, v in index.items():
        nk = fn(k)
        if nk:
            out.setdefault(nk, set()).update(v)
    return out


def _author_forms(aid):
    """The author id, then the id without a peptide `.p` suffix (Phytozome)."""
    forms = [aid]
    p = PEP_SUFFIX.sub("", aid)
    if p != aid:
        forms.append(p)
    return forms


def build_tiers(gff):
    """Lookup tiers, most specific first; each is (label, transcript index, gene index, key fn).

    exact      the GFF ID itself
    alias      any alias attribute value (Name, transcript_id, protein_id, ...)
    prefix     aliases with a source prefix (transcript:, gene:, rna-, cds-, ...) removed
    normalized prefix-stripped aliases with isoform/protein suffixes removed (normalize_id)
    """
    tx, genes = gff["tx"], set(gff["genes"]) | set(g for g in gff["tx"].values() if g)
    exact_tx = {t: {t} for t in tx}
    exact_gene = {g: {g} for g in genes}
    alias_tx = dict(gff["tx_alias"])
    for t in tx:
        alias_tx.setdefault(t, set()).add(t)
    alias_gene = dict(gff["gene_alias"])
    for g in genes:
        alias_gene.setdefault(g, set()).add(g)
    prefix_tx, prefix_gene = _rekey(alias_tx, strip_prefix), _rekey(alias_gene, strip_prefix)

    def norm(k):
        return normalize_id(strip_prefix(k))
    return [
        ("exact", exact_tx, exact_gene, lambda a: [a]),
        ("alias", alias_tx, alias_gene, _author_forms),
        ("prefix", prefix_tx, prefix_gene, lambda a: [strip_prefix(f) for f in _author_forms(a)]),
        ("normalized", _rekey(prefix_tx, normalize_id), _rekey(prefix_gene, normalize_id),
         lambda a: [norm(a)]),
    ]


def resolve(aid, tiers):
    """Return (label, kind 'tx'|'gene', sorted target IDs) for the first tier that hits, else None.

    Within a tier a transcript hit beats a gene hit; more than one target means ambiguous.
    """
    for label, t_idx, g_idx, forms in tiers:
        keys = forms(aid)
        for idx, kind in ((t_idx, "tx"), (g_idx, "gene")):
            for k in keys:
                if k in idx:
                    return label, kind, sorted(idx[k])
    return None


def author_checks(author, gff, ext, min_map):
    tx = gff["tx"]
    tiers = build_tiers(gff)
    # longest extracted isoform per gene
    longest = {}
    for t, seq in ext.items():
        g = tx.get(t)
        if g and (g not in longest or len(seq) > len(ext[longest[g]])):
            longest[g] = t
    n_map = compared = identical = 0
    ambiguous, unmapped = [], []
    by_tier = Counter()
    for aid, aseq in author:
        hit = resolve(aid, tiers)
        if hit is None:
            unmapped.append(aid)
            continue
        label, kind, targets = hit
        n_map += 1
        by_tier[label] += 1
        if len(targets) > 1:
            ambiguous.append(aid)
        if kind == "tx":
            ref = targets[0] if targets[0] in ext else None
        else:
            ref = longest.get(targets[0])
        if ref is not None:
            compared += 1
            identical += clean_seq(aseq) == clean_seq(ext[ref])
    n = len(author)
    rate = round(n_map / n, 4) if n else 0.0
    msg = "%d/%d author proteins map to GFF transcript or gene IDs" % (n_map, n)
    if n_map:
        msg += " (%s)" % ", ".join("%s %d" % (t[0], by_tier[t[0]]) for t in tiers if by_tier[t[0]])
    if unmapped:
        msg += "; unmapped e.g. %s; GFF transcript IDs e.g. %s" % (
            ", ".join(unmapped[:MAX_EXAMPLES]), ", ".join(sorted(tx)[:MAX_EXAMPLES]) or "none")
    checks = [check("author_protein_map_rate", "PASS" if rate >= min_map else "FAIL", rate, msg)]
    afrac = round(len(ambiguous) / n, 4) if n else 0.0
    checks.append(check("author_protein_ambiguous_ids", "WARN" if afrac > 0.10 else "PASS", afrac,
                        "%d author proteins resolved only via a key shared by 2+ GFF IDs%s"
                        % (len(ambiguous), (": " + ", ".join(ambiguous[:MAX_EXAMPLES])) if ambiguous else "")))
    if compared:
        frac = round(identical / compared, 4)
        checks.append(check("author_protein_seq_identical", "PASS" if frac >= 0.90 else "WARN", frac,
                            "identical %d/%d compared; %d mapped but not compared (no extracted "
                            "protein for that transcript or gene)" % (identical, compared, n_map - compared)))
    else:
        checks.append(check("author_protein_seq_identical", "WARN", None,
                            "no author protein could be compared with an extracted protein; "
                            "%d mapped but not compared (no extracted protein for that transcript "
                            "or gene)" % n_map))
    return checks


MIN_TX_KEPT = 0.95


def transcript_count_check(raw_report, n_norm):
    """Compare mRNA + transcript features of the raw GFF (raw stage report) with the normalized GFF.

    A normalisation that silently drops features (e.g. a truncated read) would otherwise pass as
    long as one gene survives. FAIL below MIN_TX_KEPT x raw, WARN on any smaller loss. Skipped for
    a cds_only raw GFF, whose transcripts are built by the normalisation.
    """
    try:
        with open(raw_report, encoding="utf-8") as fh:
            raw = json.load(fh)
        inv, model = raw["feature_inventory"], raw["gff_model"]
    except (OSError, ValueError, KeyError, TypeError) as e:
        sys.exit("ERROR: raw report %s has no feature_inventory / gff_model: %s" % (raw_report, e))
    n_raw = int(inv.get("mRNA", 0)) + int(inv.get("transcript", 0))
    name = "transcript_count_preserved"
    if model == "cds_only" or n_raw == 0:
        return check(name, "PASS", None,
                     "not compared: raw GFF model is %s (no mRNA/transcript features; the "
                     "normalisation builds them); normalized GFF has %d" % (model, n_norm))
    ratio = round(n_norm / n_raw, 4)
    status = "FAIL" if n_norm < MIN_TX_KEPT * n_raw else ("WARN" if n_norm < n_raw else "PASS")
    msg = ("normalized GFF has %d mRNA/transcript features, raw GFF has %d (%.1f%%)"
           % (n_norm, n_raw, 100.0 * ratio))
    if status == "FAIL":
        msg += "; more than %d%% lost during normalisation: the normalized annotation is incomplete" \
            % round(100 * (1 - MIN_TX_KEPT))
    elif status == "WARN":
        msg += "; %d lost during normalisation" % (n_raw - n_norm)
    return check(name, status, ratio, msg)


def run_post(args):
    gff = read_post_gff(args.gff)
    genes = gff["genes"]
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
    if args.raw_report:
        checks.append(transcript_count_check(args.raw_report, gff["n_tx_lines"]))
    if args.author_proteins:
        try:
            author = read_fasta_seqs(args.author_proteins)
        except READ_ERRORS as e:
            author = None
            checks.append(check("author_protein_readable", "FAIL", None,
                                read_error("author protein", args.author_proteins, e)))
        if author is not None:
            checks += author_checks(author, gff, ext, args.min_protein_map)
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
    raw.add_argument("--protein", help="author protein FASTA: only checked to be readable to the end")
    raw.add_argument("--out", required=True)
    raw.set_defaults(func=run_raw)
    post = sub.add_parser("post", help="check normalized GFF3 + extracted/author proteins")
    post.add_argument("--id", required=True)
    post.add_argument("--gff", required=True)
    post.add_argument("--extracted-proteins", required=True)
    post.add_argument("--author-proteins")
    post.add_argument("--raw-report", help="raw-stage JSON of the same sample (transcript count check)")
    post.add_argument("--min-protein-map", type=float, default=0.90)
    post.add_argument("--out", required=True)
    post.set_defaults(func=run_post)
    return p


def main(argv=None):
    args = build_parser().parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
