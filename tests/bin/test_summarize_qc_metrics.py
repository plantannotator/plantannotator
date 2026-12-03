"""Tests for bin/summarize_qc_metrics.py.

Inputs are real tool outputs (tests/fixtures/metrics/tool_outputs, see its README); cases that
need other percentages rewrite the numbers in a copy of a real file, so the format stays real.
"""
import json
import pathlib
import re
import subprocess
import sys

ROOT = pathlib.Path(__file__).parents[2]
SCRIPT = ROOT / "bin" / "summarize_qc_metrics.py"
T = ROOT / "tests" / "fixtures" / "metrics" / "tool_outputs"


def busco_json(tmp_path, complete, name="p.json", src="busco_proteins.synthmini.short_summary.json"):
    """Copy a real BUSCO 6.1.0 short_summary.json with `Complete percentage` set to `complete`."""
    d = json.loads((T / src).read_text())
    d["results"]["Complete percentage"] = complete
    d["results"]["one_line_summary"] = re.sub(r"C:[0-9.]+%", "C:%s%%" % complete, d["results"]["one_line_summary"])
    p = tmp_path / name
    p.write_text(json.dumps(d, indent=4))
    return p


def compleasm_summary(tmp_path, s, d, name="summary.txt"):
    """Copy the real compleasm 0.2.9 summary.txt with S and D percentages replaced."""
    txt = (T / "compleasm.synthmini.summary.txt").read_text()
    txt = re.sub(r"^S:[0-9.]+%", "S:%.2f%%" % s, txt, flags=re.M)
    txt = re.sub(r"^D:[0-9.]+%", "D:%.2f%%" % d, txt, flags=re.M)
    p = tmp_path / name
    p.write_text(txt)
    return p


def run(tmp_path, protein, genome, tool="compleasm", tidk=T / "tidk.metrics_good.tsv", strict=False,
        extra=(), check=True):
    out = tmp_path / "t.metrics_check.json"
    cmd = [sys.executable, str(SCRIPT), "--id", "t", "--busco-protein", str(protein),
           "--genome-completeness", str(genome), "--tool", tool, "--tidk", str(tidk),
           "--min-busco-protein", "80", "--max-busco-gap", "15", "--out", str(out)] + list(extra)
    if strict:
        cmd.append("--strict")
    r = subprocess.run(cmd, capture_output=True, text=True)
    if check:
        assert r.returncode == 0, r.stderr
        return json.loads(out.read_text())
    return r


def chk(report, name):
    return next(c for c in report["checks"] if c["name"] == name)


# ---- brief cases ----------------------------------------------------------------------------

def test_low_busco_warns(tmp_path):
    r = run(tmp_path, busco_json(tmp_path, 60.0), compleasm_summary(tmp_path, 60.0, 0.0))
    c = chk(r, "busco_protein_complete")
    assert c["status"] == "WARN" and c["value"] == 60.0
    assert r["status"] == "WARN"
    assert r["id"] == "t" and r["stage"] == "metrics"


def test_gap_warns(tmp_path):
    r = run(tmp_path, busco_json(tmp_path, 70.0), compleasm_summary(tmp_path, 90.0, 5.0))
    gap = chk(r, "busco_genome_protein_gap")
    assert gap["status"] == "WARN"
    assert gap["value"] == 25.0
    assert "95" in gap["message"] and "70" in gap["message"]


def test_strict_turns_warn_into_fail(tmp_path):
    r = run(tmp_path, busco_json(tmp_path, 70.0), compleasm_summary(tmp_path, 90.0, 5.0), strict=True)
    assert chk(r, "busco_protein_complete")["status"] == "FAIL"
    assert chk(r, "busco_genome_protein_gap")["status"] == "FAIL"
    assert chk(r, "telomere_ends")["status"] == "PASS"     # report-only, never escalated
    assert r["status"] == "FAIL"


def test_good_metrics_pass(tmp_path):
    r = run(tmp_path, busco_json(tmp_path, 92.0), compleasm_summary(tmp_path, 93.0, 2.0))
    assert chk(r, "busco_protein_complete")["status"] == "PASS"
    gap = chk(r, "busco_genome_protein_gap")
    assert gap["status"] == "PASS" and gap["value"] == 3.0
    assert r["status"] == "PASS"
    assert [c["name"] for c in r["checks"]] == ["busco_protein_complete", "busco_genome_protein_gap", "telomere_ends"]


def test_compleasm_and_busco_formats_both_parse(tmp_path):
    p = T / "busco_proteins.synthmini.short_summary.json"
    a = run(tmp_path, p, T / "compleasm.synthmini.summary.txt", tool="compleasm")
    b = run(tmp_path, p, T / "busco_genome.synthmini.short_summary.json", tool="busco")
    for r in (a, b):
        assert chk(r, "busco_protein_complete")["value"] == 100.0
        assert chk(r, "busco_genome_protein_gap")["value"] == 0.0
        assert r["status"] == "PASS"
    assert "compleasm" in chk(a, "busco_genome_protein_gap")["message"]
    assert "busco" in chk(b, "busco_genome_protein_gap")["message"]


# ---- parsing details ------------------------------------------------------------------------

def test_compleasm_complete_is_single_plus_duplicated(tmp_path):
    r = run(tmp_path, busco_json(tmp_path, 50.0), compleasm_summary(tmp_path, 60.5, 2.25))
    assert chk(r, "busco_genome_protein_gap")["value"] == 12.75


def test_real_zero_outputs_parse(tmp_path):
    # real synthmini_odb12 runs on a genome/proteome with none of its BUSCO genes: 0%, not an error
    r = run(tmp_path, T / "busco_proteins.synthmini_zero.short_summary.json",
            T / "compleasm.synthmini_zero.summary.txt", tidk=T / "tidk.good.tsv")
    assert chk(r, "busco_protein_complete")["value"] == 0.0
    assert chk(r, "busco_protein_complete")["status"] == "WARN"
    assert chk(r, "busco_genome_protein_gap")["value"] == 0.0
    assert chk(r, "telomere_ends")["value"] == 0


def test_busco_json_without_complete_percentage_is_script_error(tmp_path):
    d = json.loads((T / "busco_proteins.synthmini.short_summary.json").read_text())
    del d["results"]["Complete percentage"]
    (tmp_path / "bad.json").write_text(json.dumps(d))
    r = run(tmp_path, tmp_path / "bad.json", T / "compleasm.synthmini.summary.txt", check=False)
    assert r.returncode != 0
    assert not (tmp_path / "t.metrics_check.json").exists()


def test_compleasm_summary_without_d_line_is_script_error(tmp_path):
    txt = "\n".join(l for l in (T / "compleasm.synthmini.summary.txt").read_text().splitlines()
                    if not l.startswith("D:"))
    (tmp_path / "s.txt").write_text(txt + "\n")
    r = run(tmp_path, T / "busco_proteins.synthmini.short_summary.json", tmp_path / "s.txt", check=False)
    assert r.returncode != 0


def test_wrong_tool_format_is_script_error(tmp_path):
    # a compleasm summary passed as --tool busco is not silently read as 0%
    r = run(tmp_path, T / "busco_proteins.synthmini.short_summary.json",
            T / "compleasm.synthmini.summary.txt", tool="busco", check=False)
    assert r.returncode != 0


# ---- telomere_ends --------------------------------------------------------------------------

def test_telomere_ends_counts_sequences_with_repeats_in_first_and_last_window(tmp_path):
    r = run(tmp_path, busco_json(tmp_path, 92.0), compleasm_summary(tmp_path, 93.0, 2.0))
    t = chk(r, "telomere_ends")
    assert t["status"] == "PASS"
    assert t["value"] == 1                      # ctg1 yes; ctg2 (one window, no repeat) no
    assert "first and last" in t["message"] and "of 2" in t["message"]


def test_telomere_ends_single_window_sequence_and_one_sided(tmp_path):
    tsv = tmp_path / "tidk.tsv"
    tsv.write_text("id\twindow\tforward_repeat_number\treverse_repeat_number\ttelomeric_repeat\n"
                   "short\t4000\t0\t3\tTTTAGGG\n"          # one window: first == last, has repeats
                   "left\t10000\t0\t20\tTTTAGGG\n"
                   "left\t20000\t0\t0\tTTTAGGG\n"          # only the first window
                   "both\t10000\t0\t1\tTTTAGGG\n"
                   "both\t20000\t0\t0\tTTTAGGG\n"
                   "both\t25000\t1\t0\tTTTAGGG\n")
    r = run(tmp_path, busco_json(tmp_path, 92.0), compleasm_summary(tmp_path, 93.0, 2.0), tidk=tsv)
    assert chk(r, "telomere_ends")["value"] == 2


def test_tidk_without_header_is_script_error(tmp_path):
    (tmp_path / "x.tsv").write_text("")
    r = run(tmp_path, busco_json(tmp_path, 92.0), compleasm_summary(tmp_path, 93.0, 2.0),
            tidk=tmp_path / "x.tsv", check=False)
    assert r.returncode != 0


# ---- contamination (FCS) --------------------------------------------------------------------

def good(tmp_path):
    return busco_json(tmp_path, 92.0), compleasm_summary(tmp_path, 93.0, 2.0)


def test_contamination_absent_without_fcs(tmp_path):
    r = run(tmp_path, *good(tmp_path))
    assert not [c for c in r["checks"] if c["name"] == "contamination"]


def test_adaptor_clean_passes(tmp_path):
    r = run(tmp_path, *good(tmp_path), extra=["--fcs-adaptor", str(T / "fcs_adaptor.clean.report.txt")])
    c = chk(r, "contamination")
    assert c["status"] == "PASS" and r["status"] == "PASS"


def test_adaptor_hit_warns_and_strict_fails(tmp_path):
    r = run(tmp_path, *good(tmp_path), extra=["--fcs-adaptor", str(T / "fcs_adaptor.hit.report.txt")])
    c = chk(r, "contamination")
    assert c["status"] == "WARN" and r["status"] == "WARN"
    assert "adaptor" in c["message"] and "ctgA" in c["message"]
    s = run(tmp_path, *good(tmp_path), strict=True,
            extra=["--fcs-adaptor", str(T / "fcs_adaptor.hit.report.txt")])
    assert chk(s, "contamination")["status"] == "FAIL"


def test_gx_action_warns(tmp_path):
    r = run(tmp_path, *good(tmp_path), extra=["--fcsgx", str(T / "fcsgx.exclude.report.txt")])
    c = chk(r, "contamination")
    assert c["status"] == "WARN" and "EXCLUDE" in c["message"]


def test_gx_clean_and_review_only_pass(tmp_path):
    review = tmp_path / "review.txt"
    review.write_text((T / "fcsgx.clean.report.txt").read_text()
                      + "ctg5\t1\t900\t900\tREVIEW\tprok:CFB group bacteria\t10\tFlavobacterium sp.\n")
    for rep in (T / "fcsgx.clean.report.txt", review):
        r = run(tmp_path, *good(tmp_path), extra=["--fcsgx", str(rep), "--fcs-adaptor",
                                                  str(T / "fcs_adaptor.clean.report.txt")])
        assert chk(r, "contamination")["status"] == "PASS"
        assert len([c for c in r["checks"] if c["name"] == "contamination"]) == 1


def test_adaptor_report_without_header_is_script_error(tmp_path):
    (tmp_path / "a.txt").write_text("")
    r = run(tmp_path, *good(tmp_path), extra=["--fcs-adaptor", str(tmp_path / "a.txt")], check=False)
    assert r.returncode != 0
