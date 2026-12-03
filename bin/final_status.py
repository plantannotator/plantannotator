#!/usr/bin/env python3
"""Per-sample final status for a plantannotator run.

summarize: read status JSONs from every stage and write one TSV row per sample
    (`id<TAB>status<TAB>failed_checks<TAB>warned_checks`, sorted by id). Two JSON shapes are read:
      stage JSON       {"id", "stage", "status", "checks": [{"name", "status", ...}]}
      duplicates JSON  {"<id>": {"status", "duplicates_with": [...]}, ...}
    A sample's status is the worst status over all its entries. failed_checks
    lists `<stage>:<check>` for every FAIL check (duplicates FAIL is
    `duplicates:md5`, an input that could not be read is `duplicates:unreadable_<kind>`;
    a FAIL stage without a FAIL check is `<stage>:status`), or
    `-`; warned_checks lists every WARN check the same way. A sample with no entry
    at all is FAIL `missing:status`. `--require`
    stages must exist for every sample (else `missing:<stage>`); `--require-if-pass`
    stages must exist for every sample that is not already FAIL. `--expect-outputs`
    kinds must appear in `--done-file` (lines `<kind>:<id>`, one per finished
    downstream output) for every sample that is not already FAIL, else
    `missing:<kind>` (e.g. a per-sample task that crashed under errorStrategy ignore).
    `--warn-if-missing` stages (e.g. metrics) are optional for the run but never silent:
    a not-yet-FAIL sample without one gets WARN `missing:<stage>` in warned_checks, or
    FAIL `missing:<stage>` in failed_checks with `--strict`.
    Exit 1 after writing the TSV if any row is FAIL (unless --exit-zero).

check: read a summarize TSV; print FAIL rows to stderr and exit 1 if there are any.

Exit 2 means malformed input (a pipeline error, not a sample status).
Standard library only.
"""
import argparse
import json
import sys

SEVERITY = {"PASS": 0, "WARN": 1, "FAIL": 2}
HEADER = ["id", "status", "failed_checks", "warned_checks"]
STAGE_ORDER = {"raw": 0, "duplicates": 1, "post": 2, "metrics": 3}


def die(msg):
    sys.stderr.write("ERROR: %s\n" % msg)
    sys.exit(2)


def worst(statuses):
    return max(statuses, key=lambda s: SEVERITY[s])


def load_entries(paths):
    """Return {id: {stage: (status, [failed check names], [warned check names])}}."""
    entries = {}
    for path in paths:
        try:
            with open(path, encoding="utf-8") as fh:
                obj = json.load(fh)
        except (OSError, ValueError) as e:
            die("cannot read JSON %s: %s" % (path, e))
        if not isinstance(obj, dict):
            die("%s: expected a JSON object" % path)
        # Classify by shape, not by key presence: a duplicates JSON maps ids (any string, including
        # "stage" or "status") to objects, while a stage JSON has a string "stage" and a "checks" list.
        if isinstance(obj.get("stage"), str) and isinstance(obj.get("checks"), list):
            sid, stage, status = obj.get("id"), obj.get("stage"), obj.get("status")
            if not sid or not stage or status not in SEVERITY:
                die("%s: stage JSON needs id, stage and a PASS/WARN/FAIL status" % path)
            failed = [c.get("name", "?") for c in obj.get("checks", []) if c.get("status") == "FAIL"]
            warned = [c.get("name", "?") for c in obj.get("checks", []) if c.get("status") == "WARN"]
            if status == "FAIL" and not failed:
                failed = ["status"]
            if status == "WARN" and not warned:
                warned = ["status"]
            entries.setdefault(sid, {})[stage] = (status, failed, warned)
        elif all(isinstance(rec, dict) for rec in obj.values()):
            for sid, rec in obj.items():
                status = rec.get("status")
                if status not in SEVERITY:
                    die("%s: duplicates entry %r needs a PASS/WARN/FAIL status" % (path, sid))
                # An unreadable input (md5 marker UNREADABLE) is FAIL, named per file kind
                # (`unreadable_<kind>`); a duplicate is `md5`, in failed or warned by the status.
                unreadable = ["unreadable_%s" % k for k in rec.get("unreadable", [])]
                dup_sev = rec.get("duplicate_status", status)   # severity of the duplicate itself
                md5 = ["md5"] if dup_sev != "PASS" and (rec.get("duplicates_with") or not unreadable) else []
                entries.setdefault(sid, {})["duplicates"] = (
                    status, unreadable + (md5 if dup_sev == "FAIL" else []), md5 if dup_sev == "WARN" else [])
        else:
            die("%s: neither a stage JSON (string \"stage\", list \"checks\") nor a duplicates JSON "
                "(id -> object)" % path)
    return entries


def summarize(args):
    with open(args.ids_file, encoding="utf-8") as fh:
        ids = sorted({line.strip() for line in fh if line.strip()})
    entries = load_entries(args.jsons)
    required = [s for s in args.require.split(",") if s]
    required_if_pass = [s for s in args.require_if_pass.split(",") if s]
    expected = [k for k in args.expect_outputs.split(",") if k]
    warn_if_missing = [s for s in args.warn_if_missing.split(",") if s]
    done = set()
    if args.done_file:
        with open(args.done_file, encoding="utf-8") as fh:
            for line in fh:
                line = line.strip()
                if line:
                    kind, _, sid = line.partition(":")
                    if not sid:
                        die("%s: expected <kind>:<id>, got %r" % (args.done_file, line))
                    done.add((kind, sid))
    elif expected:
        die("--expect-outputs needs --done-file")
    extra = sorted(set(entries) - set(ids))
    if extra:
        sys.stderr.write("WARNING: status JSON for ids not in the samplesheet ignored: %s\n" % ", ".join(extra))
    rows = []
    for sid in ids:
        stages = entries.get(sid, {})
        if not stages:
            rows.append((sid, "FAIL", ["missing:status"], []))
            continue
        ordered = sorted(stages, key=lambda s: (STAGE_ORDER.get(s, 99), s))
        status = worst(stages[s][0] for s in ordered)
        failed = ["%s:%s" % (s, name) for s in ordered for name in stages[s][1]]
        warned = ["%s:%s" % (s, name) for s in ordered for name in stages[s][2]]
        missing = [s for s in required if s not in stages]
        if status != "FAIL" and not missing:
            missing = [s for s in required_if_pass if s not in stages]
        if status != "FAIL" and not missing:
            missing = [k for k in expected if (k, sid) not in done]
        if missing:
            status = "FAIL"
            failed += ["missing:%s" % s for s in missing]
        absent = [s for s in warn_if_missing if s not in stages] if status != "FAIL" else []
        if absent and args.strict:
            status = "FAIL"
            failed += ["missing:%s" % s for s in absent]
        elif absent:
            status = worst([status, "WARN"])
            warned += ["missing:%s" % s for s in absent]
        rows.append((sid, status, failed, warned))
    with open(args.out, "w", encoding="utf-8") as fh:
        fh.write("\t".join(HEADER) + "\n")
        for sid, status, failed, warned in rows:
            fh.write("%s\t%s\t%s\t%s\n" % (sid, status, ",".join(failed) or "-", ",".join(warned) or "-"))
    n_fail = sum(1 for r in rows if r[1] == "FAIL")
    if n_fail:
        sys.stderr.write("%d/%d samples FAIL; see %s\n" % (n_fail, len(rows), args.out))
    return 1 if n_fail and not args.exit_zero else 0


def check(args):
    try:
        with open(args.tsv, encoding="utf-8") as fh:
            lines = [l.rstrip("\r\n") for l in fh if l.strip()]
    except OSError as e:
        die("cannot read %s: %s" % (args.tsv, e))
    if not lines or lines[0].split("\t") != HEADER:
        die("%s: expected header %s" % (args.tsv, "\\t".join(HEADER)))
    failed = [l.split("\t") for l in lines[1:] if l.split("\t")[1:2] == ["FAIL"]]
    if failed:
        sys.stderr.write("%d sample(s) failed the QC gate or a later stage:\n" % len(failed))
        for f in failed:
            sys.stderr.write("  %s: %s\n" % (f[0], f[2] if len(f) > 2 else "-"))
        return 1
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("summarize", help="write sample_status.tsv from status JSONs")
    s.add_argument("--ids-file", required=True, help="one samplesheet id per line")
    s.add_argument("--out", required=True)
    s.add_argument("--require", default="", help="comma-separated stages every sample must have")
    s.add_argument("--require-if-pass", default="",
                   help="comma-separated stages every not-yet-FAIL sample must have")
    s.add_argument("--done-file", help="finished downstream outputs, one `<kind>:<id>` per line")
    s.add_argument("--expect-outputs", default="",
                   help="comma-separated output kinds every not-yet-FAIL sample must have in --done-file")
    s.add_argument("--warn-if-missing", default="",
                   help="comma-separated stages whose absence makes a not-yet-FAIL sample WARN (FAIL with --strict)")
    s.add_argument("--strict", action="store_true", help="--warn-if-missing gaps are FAIL instead of WARN")
    s.add_argument("--exit-zero", action="store_true", help="exit 0 even if a sample FAILs")
    s.add_argument("jsons", nargs="*")
    s.set_defaults(func=summarize)
    c = sub.add_parser("check", help="exit 1 if a summarize TSV has a FAIL row")
    c.add_argument("tsv")
    c.set_defaults(func=check)
    args = ap.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
