import json, subprocess, sys


def run(tmp_path, text):
    i, o, r = tmp_path / "i.faa", tmp_path / "o.faa", tmp_path / "r.json"
    i.write_text(text)
    subprocess.run([sys.executable, "bin/clean_proteins.py", "--in", str(i),
                    "--out", str(o), "--report", str(r)], check=True)
    return o.read_text(), json.loads(r.read_text())


def test_trailing_stop_removed_internal_to_X(tmp_path):
    out, rep = run(tmp_path, ">a\nMK*\n>b\nMK*L*\n")
    assert out == ">a\nMK\n>b\nMKXL\n"
    assert rep == {"n_seqs": 2, "n_trailing_stop": 2, "n_internal_stop": 1, "n_empty": 0}


def test_header_first_token_and_wrap60(tmp_path):
    out, rep = run(tmp_path, ">a some desc\n" + "M" * 130 + "\n")
    lines = out.splitlines()
    assert lines[0] == ">a"
    assert [len(x) for x in lines[1:]] == [60, 60, 10]


def test_empty_after_cleaning_kept_and_counted(tmp_path):
    out, rep = run(tmp_path, ">a\n***\n>b\nMK\n")
    assert ">a\n" in out and rep["n_empty"] == 1 and rep["n_seqs"] == 2
    assert rep["n_internal_stop"] == 0
