import json, subprocess, sys

SCRIPT = "bin/check_duplicates.py"


def run(tmp_path, rows, extra=(), header=False, raw=None, check=True):
    table = tmp_path / "md5s.tsv"
    if raw is None:
        lines = (["id\tkind\tmd5"] if header else []) + ["\t".join(r) for r in rows]
        raw = "\n".join(lines) + "\n"
    table.write_text(raw)
    out = tmp_path / "duplicates.json"
    p = subprocess.run([sys.executable, SCRIPT, "--table", str(table), "--out", str(out), *extra],
                       capture_output=True, text=True)
    if check:
        assert p.returncode == 0, p.stderr
        return json.loads(out.read_text())
    return p


def test_no_duplicates_all_pass(tmp_path):
    r = run(tmp_path, [("A", "fasta", "m1"), ("B", "fasta", "m2"), ("C", "fasta", "m3")])
    assert r == {i: {"status": "PASS", "duplicates_with": []} for i in "ABC"}


def test_same_fasta_and_gff_fails_both(tmp_path):
    r = run(tmp_path, [("A", "fasta", "m1"), ("B", "fasta", "m1"), ("C", "fasta", "m2"),
                       ("A", "gff", "g1"), ("B", "gff", "g1"), ("C", "gff", "g2")])
    assert r["A"] == {"status": "FAIL", "duplicates_with": ["B:fasta", "B:gff"]}
    assert r["B"] == {"status": "FAIL", "duplicates_with": ["A:fasta", "A:gff"]}
    assert r["C"]["status"] == "PASS"


def test_same_fasta_different_gff_only_warns(tmp_path):
    # one assembly with two annotation versions is a normal comparison, not a mix-up
    r = run(tmp_path, [("v1", "fasta", "m1"), ("v2", "fasta", "m1"),
                       ("v1", "gff", "g1"), ("v2", "gff", "g2")])
    assert r["v1"] == {"status": "WARN", "duplicates_with": ["v2:fasta"]}
    assert r["v2"] == {"status": "WARN", "duplicates_with": ["v1:fasta"]}


def test_only_protein_shared_warns(tmp_path):
    r = run(tmp_path, [("A", "fasta", "m1"), ("B", "fasta", "m2"), ("A", "gff", "g1"),
                       ("B", "gff", "g2"), ("A", "protein", "p1"), ("B", "protein", "p1")])
    assert r["A"] == {"status": "WARN", "duplicates_with": ["B:protein"]}


def test_worst_partner_wins(tmp_path):
    # A is a full duplicate of B (FAIL) and shares only the FASTA with C (WARN)
    r = run(tmp_path, [("A", "fasta", "m1"), ("B", "fasta", "m1"), ("C", "fasta", "m1"),
                       ("A", "gff", "g1"), ("B", "gff", "g1"), ("C", "gff", "g2")])
    assert r["A"]["status"] == "FAIL" and r["B"]["status"] == "FAIL"
    assert r["C"] == {"status": "WARN", "duplicates_with": ["A:fasta", "B:fasta"]}


def test_same_md5_different_kind_not_duplicate(tmp_path):
    r = run(tmp_path, [("A", "fasta", "m1"), ("B", "protein", "m1")])
    assert r["A"]["status"] == "PASS" and r["B"]["status"] == "PASS"
    assert r["A"]["duplicates_with"] == [] and r["B"]["duplicates_with"] == []


def test_allow_duplicate_downgrades_to_warn(tmp_path):
    r = run(tmp_path, [("A", "fasta", "f1"), ("B", "fasta", "f1"), ("A", "gff", "m1"), ("B", "gff", "m1")],
            extra=["--allow-duplicate"])
    assert r["A"]["status"] == "WARN" and r["B"]["status"] == "WARN"
    assert r["A"]["duplicates_with"] == ["B:fasta", "B:gff"]


def test_haplotypes_with_different_sequences_pass(tmp_path):
    r = run(tmp_path, [("H1", "fasta", "m1"), ("H2", "fasta", "m2"),
                       ("H1", "gff", "g1"), ("H2", "gff", "g2")])
    assert r["H1"]["status"] == "PASS" and r["H2"]["status"] == "PASS"


def test_missing_protein_md5_ignored(tmp_path):
    r = run(tmp_path, [("A", "fasta", "m1"), ("A", "protein", ""),
                       ("B", "fasta", "m2"), ("B", "protein", "-")])
    assert r["A"]["status"] == "PASS" and r["B"]["status"] == "PASS"
    r = run(tmp_path, [("A", "protein", ""), ("B", "protein", ""),
                       ("C", "protein", "-"), ("D", "protein", "-")])
    assert all(v == {"status": "PASS", "duplicates_with": []} for v in r.values())
    assert set(r) == set("ABCD")


def test_same_sample_fasta_gff_equal_not_duplicate(tmp_path):
    r = run(tmp_path, [("A", "fasta", "m1"), ("A", "gff", "m1")])
    assert r["A"] == {"status": "PASS", "duplicates_with": []}


def test_multiple_partners_across_kinds(tmp_path):
    r = run(tmp_path, [("A", "fasta", "f1"), ("B", "fasta", "f1"),
                       ("A", "gff", "g1"), ("C", "gff", "g1")])
    assert r["A"] == {"status": "WARN", "duplicates_with": ["B:fasta", "C:gff"]}
    assert r["B"]["duplicates_with"] == ["A:fasta"]
    assert r["C"]["duplicates_with"] == ["A:gff"]


def test_header_and_blank_lines_tolerated(tmp_path):
    raw = "id\tkind\tmd5\n\nA\tfasta\tm1\n\nB\tfasta\tm1\nA\tgff\tg1\nB\tgff\tg1\n\n"
    r = run(tmp_path, None, raw=raw)
    assert r["A"]["status"] == "FAIL"


def test_malformed_lines_are_script_errors(tmp_path):
    for raw in ("A\tfasta\n", "A\tbogus\tm1\n", "A\tfasta\tm1\textra\n"):
        p = run(tmp_path, None, raw=raw, check=False)
        assert p.returncode != 0 and p.stderr.strip()


def test_unreadable_marker_fails_sample_and_is_never_a_duplicate(tmp_path):
    # MD5_INPUTS writes UNREADABLE when a file cannot be decompressed; two such samples are
    # not duplicates of each other, and the FAIL holds even with --allow-duplicate
    for extra in ((), ("--allow-duplicate",)):
        j = run(tmp_path, [("a", "fasta", "UNREADABLE"), ("a", "gff", "x1"),
                           ("b", "fasta", "UNREADABLE"), ("b", "gff", "x2"),
                           ("c", "fasta", "y1"), ("c", "gff", "y2"), ("c", "protein", "UNREADABLE")], extra=extra)
        assert j["a"] == {"status": "FAIL", "duplicates_with": [], "unreadable": ["fasta"]}
        assert j["b"] == {"status": "FAIL", "duplicates_with": [], "unreadable": ["fasta"]}
        assert j["c"] == {"status": "FAIL", "duplicates_with": [], "unreadable": ["protein"]}


def test_readable_samples_have_no_unreadable_key(tmp_path):
    j = run(tmp_path, [("a", "fasta", "x1"), ("b", "fasta", "x2")])
    assert j["a"] == {"status": "PASS", "duplicates_with": []}


def test_unreadable_keeps_duplicate_severity_separately(tmp_path):
    j = run(tmp_path, [("a", "fasta", "f1"), ("a", "gff", "UNREADABLE"),
                       ("b", "fasta", "f1"), ("b", "gff", "g2")])
    assert j["a"] == {"status": "FAIL", "duplicate_status": "WARN",
                      "duplicates_with": ["b:fasta"], "unreadable": ["gff"]}
    assert j["b"] == {"status": "WARN", "duplicates_with": ["a:fasta"]}
