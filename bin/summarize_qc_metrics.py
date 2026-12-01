#!/usr/bin/env python3
"""Per-sample completeness / telomere / contamination metrics for plantannotator.

Reads one sample's tool outputs and writes a stage JSON
`{"id", "stage": "metrics", "status", "checks": [{"name", "status", "value", "message"}]}`.

Checks (WARN becomes FAIL with --strict; metrics never stop the sample's other outputs):
  busco_protein_complete    BUSCO protein-mode C% (from short_summary.json
                            results."Complete percentage"); WARN if < --min-busco-protein.
  busco_genome_protein_gap  genome C% minus protein C%; WARN if > --max-busco-gap. Genome C% is
                            compleasm summary.txt S + D (--tool compleasm) or BUSCO genome-mode
                            short_summary.json "Complete percentage" (--tool busco).
  telomere_ends             report only, always PASS. Heuristic: the number of sequences whose
                            first AND last window in the `tidk search` TSV (tidk default window
                            size) each hold >= 1 telomeric repeat, forward + reverse counts
                            summed. A sequence shorter than one window has a single window, which
                            is both its first and its last.
  contamination             only when --fcs-adaptor and/or --fcsgx is given. WARN if the
                            FCS-adaptor report lists any sequence, or the FCS-GX report has any
                            EXCLUDE / TRIM / FIX action line (REVIEW / INFO lines do not count).

Exit 0 after writing the JSON, whatever the sample status. A non-zero exit means an input could
not be read or a required number could not be parsed: a script error, not a sample status.
Standard library only.
"""
import argparse
import json
import re
import sys

SEVERITY = {"PASS": 0, "WARN": 1, "FAIL": 2}
GX_ACTIONS = {"EXCLUDE", "TRIM", "FIX"}
MAX_EXAMPLES = 5


class InputError(Exception):
    pass


def read_lines(path):
    try:
        with open(path, encoding="utf-8") as fh:
            return fh.read().splitlines()
    except OSError as e:
        raise InputError("cannot read %s: %s" % (path, e))


def busco_complete(path):
    """C% from a BUSCO (5/6) short_summary.json: results."Complete percentage"."""
    try:
        with open(path, encoding="utf-8") as fh:
            obj = json.load(fh)
    except (OSError, ValueError) as e:
        raise InputError("cannot read BUSCO JSON %s: %s" % (path, e))
    try:
        value = obj["results"]["Complete percentage"]
    except (KeyError, TypeError):
        raise InputError('%s: no results."Complete percentage" (not a BUSCO short_summary.json?)' % path)
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise InputError('%s: "Complete percentage" is not a number: %r' % (path, value))
    return float(value)


def compleasm_complete(path):
    """C% = S + D from a compleasm summary.txt (lines like `S:93.10%, 1234`)."""
    found = {}
    for line in read_lines(path):
        m = re.match(r"^([SD]):\s*([0-9]+(?:\.[0-9]+)?)%", line.strip())
        if m:
            found[m.group(1)] = float(m.group(2))
    missing = [k for k in ("S", "D") if k not in found]
    if missing:
        raise InputError("%s: no %s line (not a compleasm summary.txt?)" % (path, " / ".join(missing)))
    return round(found["S"] + found["D"], 2)


def telomere_ends(path):
    """(sequences with repeats in first and last tidk window, total sequences)."""
    lines = [l for l in read_lines(path) if l.strip()]
    if not lines:
        raise InputError("%s: empty tidk TSV (no header)" % path)
    header = lines[0].split("\t")
    try:
        i_id, i_win = header.index("id"), header.index("window")
        i_fwd, i_rev = header.index("forward_repeat_number"), header.index("reverse_repeat_number")
    except ValueError:
        raise InputError("%s: not a tidk search TSV (header %r)" % (path, lines[0]))
    windows = {}
    for n, line in enumerate(lines[1:], start=2):
        f = line.split("\t")
        try:
            windows.setdefault(f[i_id], []).append((int(f[i_win]), int(f[i_fwd]) + int(f[i_rev])))
        except (IndexError, ValueError):
            raise InputError("%s line %d: malformed tidk row %r" % (path, n, line))
    both = 0
    for wins in windows.values():
        wins.sort()
        if wins[0][1] >= 1 and wins[-1][1] >= 1:
            both += 1
    return both, len(windows)


def adaptor_hits(path):
    lines = [l for l in read_lines(path) if l.strip()]
    if not lines or not lines[0].startswith("#accession"):
        raise InputError("%s: not an FCS-adaptor report (missing #accession header)" % path)
    return [l.split("\t")[0] for l in lines[1:] if not l.startswith("#")]


def gx_actions(path):
    lines = read_lines(path)
    header = next((l for l in lines if l.startswith("#seq_id")), None)
    if header is None:
        raise InputError("%s: not an FCS-GX report (missing #seq_id header)" % path)
    i_act = header.lstrip("#").split("\t").index("action")
    hits = []
    for l in lines:
        if not l.strip() or l.startswith("#"):
            continue
        f = l.split("\t")
        if len(f) <= i_act:
            raise InputError("%s: malformed FCS-GX row %r" % (path, l))
        if f[i_act] in GX_ACTIONS:
            hits.append("%s:%s" % (f[0], f[i_act]))
    return hits


def check(name, status, value, message):
    return {"name": name, "status": status, "value": value, "message": message}


def summarize(args):
    bad = "FAIL" if args.strict else "WARN"
    checks = []

    prot = busco_complete(args.busco_protein)
    checks.append(check(
        "busco_protein_complete", bad if prot < args.min_busco_protein else "PASS", prot,
        "BUSCO protein complete %.2f%% (min %s%%)" % (prot, args.min_busco_protein)))

    genome = compleasm_complete(args.genome_completeness) if args.tool == "compleasm" \
        else busco_complete(args.genome_completeness)
    gap = round(genome - prot, 2)
    checks.append(check(
        "busco_genome_protein_gap", bad if gap > args.max_busco_gap else "PASS", gap,
        "genome complete (%s) %.2f%% - protein complete %.2f%% = %.2f points (max %s)"
        % (args.tool, genome, prot, gap, args.max_busco_gap)))

    n_both, n_seq = telomere_ends(args.tidk)
    checks.append(check(
        "telomere_ends", "PASS", n_both,
        "%d of %d sequences have >=1 telomeric repeat (forward + reverse) in both their first and last "
        "tidk search window (report only; a sequence shorter than one window counts its single window "
        "as both ends)" % (n_both, n_seq)))

    if args.fcs_adaptor or args.fcsgx:
        found = []
        if args.fcs_adaptor:
            hits = adaptor_hits(args.fcs_adaptor)
            if hits:
                found.append("FCS-adaptor: %d sequence(s) with adaptor hits (%s)"
                             % (len(hits), ", ".join(hits[:MAX_EXAMPLES])))
        if args.fcsgx:
            hits = gx_actions(args.fcsgx)
            if hits:
                found.append("FCS-GX: %d EXCLUDE/TRIM/FIX action(s) (%s)"
                             % (len(hits), ", ".join(hits[:MAX_EXAMPLES])))
        screens = [s for s, on in (("FCS-adaptor", args.fcs_adaptor), ("FCS-GX", args.fcsgx)) if on]
        checks.append(check(
            "contamination", bad if found else "PASS", len(found),
            "; ".join(found) + "; sequences are not removed" if found
            else "no contamination reported by %s" % " / ".join(screens)))

    status = max((c["status"] for c in checks), key=lambda s: SEVERITY[s])
    report = {"id": args.id, "stage": "metrics", "status": status, "checks": checks}
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2)
        fh.write("\n")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--id", required=True)
    ap.add_argument("--busco-protein", required=True, help="BUSCO protein-mode short_summary.json")
    ap.add_argument("--genome-completeness", required=True,
                    help="compleasm summary.txt or BUSCO genome-mode short_summary.json")
    ap.add_argument("--tool", required=True, choices=["compleasm", "busco"],
                    help="which tool wrote --genome-completeness")
    ap.add_argument("--tidk", required=True, help="tidk search TSV")
    ap.add_argument("--min-busco-protein", type=float, required=True)
    ap.add_argument("--max-busco-gap", type=float, required=True)
    ap.add_argument("--fcs-adaptor", help="FCS-adaptor fcs_adaptor_report.txt")
    ap.add_argument("--fcsgx", help="FCS-GX fcs_gx_report.txt")
    ap.add_argument("--strict", action="store_true", help="WARN checks become FAIL")
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)
    try:
        summarize(args)
    except InputError as e:
        sys.stderr.write("ERROR: %s\n" % e)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
