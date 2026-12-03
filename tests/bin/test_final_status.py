import json, subprocess, sys

SCRIPT = "bin/final_status.py"
HEADER = "id\tstatus\tfailed_checks\twarned_checks"


def stage(sid, st, status, checks=()):
    return {"id": sid, "stage": st, "status": status,
            "checks": [{"name": n, "status": s, "value": None, "message": ""} for n, s in checks]}


def write_jsons(tmp_path, objs):
    paths = []
    for i, (name, obj) in enumerate(objs):
        p = tmp_path / ("%02d_%s" % (i, name))
        p.write_text(json.dumps(obj))
        paths.append(str(p))
    return paths


def summarize(tmp_path, ids, objs, extra=()):
    ids_file = tmp_path / "ids.txt"
    ids_file.write_text("".join(i + "\n" for i in ids))
    out = tmp_path / "sample_status.tsv"
    p = subprocess.run([sys.executable, SCRIPT, "summarize", "--ids-file", str(ids_file),
                        "--out", str(out), *extra, *write_jsons(tmp_path, objs)],
                       capture_output=True, text=True)
    rows = out.read_text().splitlines() if out.exists() else None
    return p, rows


def dups(**kw):
    return {i: {"status": s, "duplicates_with": [] if s == "PASS" else ["x:fasta"]} for i, s in kw.items()}


def test_all_pass_exit0_sorted_rows(tmp_path):
    objs = [("b.raw.json", stage("b", "raw", "PASS", [("c1", "PASS")])),
            ("a.raw.json", stage("a", "raw", "PASS")),
            ("duplicates.json", dups(a="PASS", b="PASS")),
            ("a.post.json", stage("a", "post", "PASS")),
            ("b.post.json", stage("b", "post", "PASS"))]
    p, rows = summarize(tmp_path, ["b", "a"], objs)
    assert p.returncode == 0, p.stderr
    assert rows == [HEADER, "a\tPASS\t-\t-", "b\tPASS\t-\t-"]


def test_fail_written_then_exit1(tmp_path):
    objs = [("a.raw.json", stage("a", "raw", "FAIL", [("gff_seqid_in_fasta", "FAIL"), ("x", "PASS")])),
            ("g.raw.json", stage("g", "raw", "PASS")),
            ("duplicates.json", dups(a="PASS", g="PASS")),
            ("g.post.json", stage("g", "post", "PASS"))]
    p, rows = summarize(tmp_path, ["g", "a"], objs)
    assert p.returncode == 1
    assert rows == [HEADER, "a\tFAIL\traw:gff_seqid_in_fasta\t-", "g\tPASS\t-\t-"]


def test_exit_zero_flag_still_writes(tmp_path):
    objs = [("a.raw.json", stage("a", "raw", "FAIL", [("c", "FAIL")])), ("duplicates.json", dups(a="PASS"))]
    p, rows = summarize(tmp_path, ["a"], objs, extra=["--exit-zero"])
    assert p.returncode == 0, p.stderr
    assert rows[1] == "a\tFAIL\traw:c\t-"


def test_duplicate_fail_reported_as_duplicates_md5(tmp_path):
    objs = [("a.raw.json", stage("a", "raw", "PASS")), ("b.raw.json", stage("b", "raw", "PASS")),
            ("duplicates.json", dups(a="FAIL", b="FAIL"))]
    p, rows = summarize(tmp_path, ["a", "b"], objs, extra=["--exit-zero"])
    assert rows[1:] == ["a\tFAIL\tduplicates:md5\t-", "b\tFAIL\tduplicates:md5\t-"]


def test_duplicate_warn_and_raw_warn_listed_in_warned_checks(tmp_path):
    objs = [("a.raw.json", stage("a", "raw", "WARN", [("gff_model", "WARN")])),
            ("duplicates.json", dups(a="WARN")), ("a.post.json", stage("a", "post", "PASS"))]
    p, rows = summarize(tmp_path, ["a"], objs)
    assert p.returncode == 0
    assert rows[1] == "a\tWARN\t-\traw:gff_model,duplicates:md5"


def test_worst_status_across_stages_and_multiple_fails_in_order(tmp_path):
    objs = [("a.post.json", stage("a", "post", "FAIL", [("n_genes", "FAIL"), ("author_protein_map_rate", "FAIL")])),
            ("a.raw.json", stage("a", "raw", "WARN", [("gff_model", "WARN")])),
            ("duplicates.json", dups(a="FAIL"))]
    p, rows = summarize(tmp_path, ["a"], objs, extra=["--exit-zero"])
    assert rows[1] == "a\tFAIL\tduplicates:md5,post:n_genes,post:author_protein_map_rate\traw:gff_model"


def test_sample_without_any_json_is_missing_status(tmp_path):
    objs = [("a.raw.json", stage("a", "raw", "PASS")), ("duplicates.json", dups(a="PASS")),
            ("a.post.json", stage("a", "post", "PASS"))]
    p, rows = summarize(tmp_path, ["a", "lost"], objs, extra=["--exit-zero"])
    assert rows[1:] == ["a\tPASS\t-\t-", "lost\tFAIL\tmissing:status\t-"]


def test_raw_fail_without_post_is_fine(tmp_path):
    objs = [("a.raw.json", stage("a", "raw", "FAIL", [("c", "FAIL")])), ("duplicates.json", dups(a="PASS"))]
    p, rows = summarize(tmp_path, ["a"], objs, extra=["--exit-zero", "--require", "raw,duplicates",
                                                         "--require-if-pass", "post"])
    assert rows[1] == "a\tFAIL\traw:c\t-"


def test_passing_sample_missing_required_post_fails(tmp_path):
    objs = [("a.raw.json", stage("a", "raw", "PASS")), ("duplicates.json", dups(a="PASS"))]
    p, rows = summarize(tmp_path, ["a"], objs, extra=["--require", "raw,duplicates",
                                                         "--require-if-pass", "post"])
    assert p.returncode == 1
    assert rows[1] == "a\tFAIL\tmissing:post\t-"


def test_missing_required_raw_reported(tmp_path):
    objs = [("duplicates.json", dups(a="PASS")), ("a.post.json", stage("a", "post", "PASS"))]
    p, rows = summarize(tmp_path, ["a"], objs, extra=["--exit-zero", "--require", "raw,duplicates"])
    assert rows[1] == "a\tFAIL\tmissing:raw\t-"


def test_stage_fail_without_failing_check_names_stage_status(tmp_path):
    objs = [("a.raw.json", stage("a", "raw", "FAIL", [("c", "PASS")])), ("duplicates.json", dups(a="PASS"))]
    p, rows = summarize(tmp_path, ["a"], objs, extra=["--exit-zero"])
    assert rows[1] == "a\tFAIL\traw:status\t-"


def test_json_for_unknown_id_is_ignored_with_warning(tmp_path):
    objs = [("a.raw.json", stage("a", "raw", "PASS")), ("z.raw.json", stage("z", "raw", "FAIL", [("c", "FAIL")])),
            ("duplicates.json", dups(a="PASS", z="PASS"))]
    p, rows = summarize(tmp_path, ["a"], objs)
    assert p.returncode == 0
    assert rows == [HEADER, "a\tPASS\t-\t-"]
    assert "z" in p.stderr


def test_malformed_json_is_pipeline_error(tmp_path):
    bad = tmp_path / "bad.json"
    bad.write_text("{not json")
    ids = tmp_path / "ids.txt"
    ids.write_text("a\n")
    p = subprocess.run([sys.executable, SCRIPT, "summarize", "--ids-file", str(ids),
                        "--out", str(tmp_path / "o.tsv"), str(bad)], capture_output=True, text=True)
    assert p.returncode == 2


def check(tmp_path, text):
    t = tmp_path / "s.tsv"
    t.write_text(text)
    return subprocess.run([sys.executable, SCRIPT, "check", str(t)], capture_output=True, text=True)


def test_check_exit1_and_lists_failed_samples(tmp_path):
    p = check(tmp_path, HEADER + "\na\tPASS\t-\t-\nb\tFAIL\traw:c\t-\nc\tWARN\t-\tmetrics:x\n")
    assert p.returncode == 1
    assert "b" in p.stderr and "raw:c" in p.stderr
    assert "a\t" not in p.stderr


def test_check_exit0_without_fail(tmp_path):
    p = check(tmp_path, HEADER + "\na\tPASS\t-\t-\nc\tWARN\t-\tmissing:metrics\n")
    assert p.returncode == 0, p.stderr


def test_check_rejects_bad_header(tmp_path):
    p = check(tmp_path, "foo\tbar\n")
    assert p.returncode == 2


def test_check_rejects_old_three_column_header(tmp_path):
    p = check(tmp_path, "id\tstatus\tfailed_checks\na\tPASS\t-\n")
    assert p.returncode == 2


def ok(sid):
    return [("%s.raw.json" % sid, stage(sid, "raw", "PASS")), ("%s.post.json" % sid, stage(sid, "post", "PASS"))]


def run_done(tmp_path, ids, objs, done_lines, expect="agat_stats,gfastats,sequences"):
    done = tmp_path / "done.txt"
    done.write_text("".join(l + "\n" for l in done_lines))
    return summarize(tmp_path, ids, objs, extra=["--exit-zero", "--done-file", str(done), "--expect-outputs", expect])


def test_expected_outputs_present_pass(tmp_path):
    objs = ok("a") + [("duplicates.json", dups(a="PASS"))]
    p, rows = run_done(tmp_path, ["a"], objs, ["agat_stats:a", "gfastats:a", "sequences:a"])
    assert p.returncode == 0, p.stderr
    assert rows[1] == "a\tPASS\t-\t-"


def test_missing_expected_output_of_passing_sample_fails(tmp_path):
    # e.g. a crashed (errorStrategy ignore) GFASTATS or PUBLISH_SEQUENCES task
    objs = ok("a") + ok("b") + [("duplicates.json", dups(a="PASS", b="PASS"))]
    p, rows = run_done(tmp_path, ["a", "b"], objs, ["agat_stats:a", "sequences:a", "agat_stats:b", "gfastats:b", "sequences:b"])
    assert rows[1:] == ["a\tFAIL\tmissing:gfastats\t-", "b\tPASS\t-\t-"]


def test_expected_outputs_not_required_from_failed_sample(tmp_path):
    objs = [("a.raw.json", stage("a", "raw", "FAIL", [("c", "FAIL")])), ("duplicates.json", dups(a="PASS"))]
    p, rows = run_done(tmp_path, ["a"], objs, [])
    assert rows[1] == "a\tFAIL\traw:c\t-"


def test_ids_with_colon_in_done_file(tmp_path):
    objs = ok("x:1") + [("duplicates.json", {"x:1": {"status": "PASS", "duplicates_with": []}})]
    p, rows = run_done(tmp_path, ["x:1"], objs, ["agat_stats:x:1", "gfastats:x:1", "sequences:x:1"])
    assert rows[1] == "x:1\tPASS\t-\t-"


def test_crash_before_post_gives_missing_post_not_outputs(tmp_path):
    objs = [("a.raw.json", stage("a", "raw", "PASS")), ("duplicates.json", dups(a="PASS"))]
    p, rows = run_done(tmp_path, ["a"], objs, [])
    p2, rows2 = summarize(tmp_path, ["a"], objs, extra=["--exit-zero", "--require", "raw,duplicates",
                                                          "--require-if-pass", "post",
                                                          "--done-file", str(tmp_path / "done.txt"),
                                                          "--expect-outputs", "agat_stats,gfastats,sequences"])
    assert rows2[1] == "a\tFAIL\tmissing:post\t-"


# ---- metrics stage: --warn-if-missing / --strict (Task 8) ------------------------------------

def base(sid):
    return ok(sid) + [("duplicates.json", dups(**{sid: "PASS"}))]


def test_metrics_warn_check_listed_in_warned_checks(tmp_path):
    objs = base("a") + [("a.metrics.json", stage("a", "metrics", "WARN",
                                                 [("busco_protein_complete", "WARN"), ("telomere_ends", "PASS")]))]
    p, rows = summarize(tmp_path, ["a"], objs, extra=["--warn-if-missing", "metrics"])
    assert p.returncode == 0, p.stderr
    assert rows[1] == "a\tWARN\t-\tmetrics:busco_protein_complete"


def test_strict_metrics_fail_check_listed_in_failed_checks(tmp_path):
    objs = base("a") + [("a.metrics.json", stage("a", "metrics", "FAIL", [("busco_genome_protein_gap", "FAIL")]))]
    p, rows = summarize(tmp_path, ["a"], objs, extra=["--warn-if-missing", "metrics", "--strict"])
    assert p.returncode == 1
    assert rows[1] == "a\tFAIL\tmetrics:busco_genome_protein_gap\t-"


def test_missing_metrics_warns_never_silent_pass(tmp_path):
    # e.g. BUSCO crashed under errorStrategy ignore: no metrics JSON for a passing sample
    objs = base("a") + base("b") + [("b.metrics.json", stage("b", "metrics", "PASS"))]
    objs = [o for o in objs if o[0] != "duplicates.json"] + [("duplicates.json", dups(a="PASS", b="PASS"))]
    p, rows = summarize(tmp_path, ["a", "b"], objs, extra=["--warn-if-missing", "metrics"])
    assert p.returncode == 0, p.stderr
    assert rows[1:] == ["a\tWARN\t-\tmissing:metrics", "b\tPASS\t-\t-"]


def test_missing_metrics_fails_when_strict(tmp_path):
    p, rows = summarize(tmp_path, ["a"], base("a"), extra=["--warn-if-missing", "metrics", "--strict"])
    assert p.returncode == 1
    assert rows[1] == "a\tFAIL\tmissing:metrics\t-"


def test_missing_metrics_not_flagged_for_failed_sample(tmp_path):
    objs = [("a.raw.json", stage("a", "raw", "FAIL", [("c", "FAIL")])), ("duplicates.json", dups(a="PASS"))]
    p, rows = summarize(tmp_path, ["a"], objs, extra=["--exit-zero", "--warn-if-missing", "metrics", "--strict"])
    assert rows[1] == "a\tFAIL\traw:c\t-"


def test_missing_metrics_keeps_other_warnings(tmp_path):
    objs = [("a.raw.json", stage("a", "raw", "WARN", [("gff_model", "WARN")])),
            ("a.post.json", stage("a", "post", "PASS")), ("duplicates.json", dups(a="PASS"))]
    p, rows = summarize(tmp_path, ["a"], objs, extra=["--warn-if-missing", "metrics"])
    assert rows[1] == "a\tWARN\t-\traw:gff_model,missing:metrics"


def test_missing_required_output_takes_precedence_over_missing_metrics(tmp_path):
    p, rows = run_done(tmp_path, ["a"], base("a"), ["agat_stats:a", "sequences:a"])
    p2, rows2 = summarize(tmp_path, ["a"], base("a"),
                          extra=["--exit-zero", "--done-file", str(tmp_path / "done.txt"),
                                 "--expect-outputs", "agat_stats,gfastats,sequences", "--warn-if-missing", "metrics"])
    assert rows2[1] == "a\tFAIL\tmissing:gfastats\t-"


def test_metrics_stage_ordered_after_post(tmp_path):
    objs = [("a.metrics.json", stage("a", "metrics", "WARN", [("m", "WARN")])),
            ("a.raw.json", stage("a", "raw", "WARN", [("r", "WARN")])),
            ("a.post.json", stage("a", "post", "WARN", [("p", "WARN")])), ("duplicates.json", dups(a="PASS"))]
    p, rows = summarize(tmp_path, ["a"], objs)
    assert rows[1] == "a\tWARN\t-\traw:r,post:p,metrics:m"


def test_ids_named_like_json_keys_are_classified_by_shape(tmp_path):
    # M-1: a duplicates JSON whose sample ids are "stage", "status", "id" or "checks" must not be
    # mistaken for a stage JSON (and a stage JSON for such an id must still be read as one).
    ids = ["stage", "status", "id", "checks"]
    objs = [("%s.raw.json" % i, stage(i, "raw", "PASS")) for i in ids]
    objs += [("%s.post.json" % i, stage(i, "post", "PASS")) for i in ids]
    objs.append(("duplicates.json", dups(stage="PASS", status="PASS", id="PASS", checks="FAIL")))
    p, rows = summarize(tmp_path, ids, objs, extra=("--exit-zero",))
    assert p.returncode == 0, p.stderr
    assert rows == [HEADER, "checks\tFAIL\tduplicates:md5\t-", "id\tPASS\t-\t-",
                    "stage\tPASS\t-\t-", "status\tPASS\t-\t-"]


def test_json_of_unknown_shape_is_pipeline_error(tmp_path):
    p, _ = summarize(tmp_path, ["a"], [("x.json", {"a": "PASS"})])
    assert p.returncode == 2 and "x.json" in p.stderr


def test_unreadable_input_named_in_failed_checks(tmp_path):
    objs = [("a.raw.json", stage("a", "raw", "FAIL", [("input_readable", "FAIL")])),
            ("g.raw.json", stage("g", "raw", "PASS")),
            ("g.post.json", stage("g", "post", "PASS")),
            ("duplicates.json", {"a": {"status": "FAIL", "duplicates_with": [], "unreadable": ["fasta", "protein"]},
                                 "g": {"status": "PASS", "duplicates_with": []}})]
    p, rows = summarize(tmp_path, ["a", "g"], objs, extra=("--exit-zero",))
    assert p.returncode == 0, p.stderr
    assert rows == [HEADER, "a\tFAIL\traw:input_readable,duplicates:unreadable_fasta,duplicates:unreadable_protein\t-",
                    "g\tPASS\t-\t-"]


def test_unreadable_sample_with_partial_duplicate_warns_md5(tmp_path):
    # a's GFF is unreadable (FAIL) and a shares only its FASTA with b (WARN): md5 is a warning
    objs = [("a.raw.json", stage("a", "raw", "FAIL", [("input_readable", "FAIL")])),
            ("b.raw.json", stage("b", "raw", "PASS")),
            ("b.post.json", stage("b", "post", "PASS")),
            ("duplicates.json", {"a": {"status": "FAIL", "duplicate_status": "WARN",
                                       "duplicates_with": ["b:fasta"], "unreadable": ["gff"]},
                                 "b": {"status": "WARN", "duplicates_with": ["a:fasta"]}})]
    p, rows = summarize(tmp_path, ["a", "b"], objs, extra=("--exit-zero",))
    assert p.returncode == 0, p.stderr
    assert rows == [HEADER, "a\tFAIL\traw:input_readable,duplicates:unreadable_gff\tduplicates:md5",
                    "b\tWARN\t-\tduplicates:md5"]
