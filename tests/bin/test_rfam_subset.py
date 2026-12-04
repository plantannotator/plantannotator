import subprocess, sys

NAMES = "assets/rfam/rfam_15.1_families.txt"


def run(tmp_path, *args):
    out = tmp_path / "out.txt"
    p = subprocess.run([sys.executable, "bin/rfam_subset.py", *args, "--out", str(out)],
                       capture_output=True, text=True)
    lines = out.read_text().splitlines() if out.exists() else None
    return p, lines


def test_mirna_15_1_count(tmp_path):
    p, lines = run(tmp_path, "--names", NAMES, "--set", "mirna")
    assert p.returncode == 0
    assert len(lines) == 313 and all(n.startswith("MIR") for n in lines)


def test_plant_15_1_count(tmp_path):
    p, lines = run(tmp_path, "--names", NAMES, "--set", "plant")
    assert p.returncode == 0
    assert len(lines) == 632
    for n in ("Sacc_telomerase", "Plant_SRP", "U2", "snoR138"):
        assert n in lines
    for n in ("5S_rRNA", "tRNA"):
        assert n not in lines


def test_all_15_1(tmp_path):
    p, lines = run(tmp_path, "--names", NAMES, "--set", "all")
    allnames = open(NAMES).read().splitlines()
    assert p.returncode == 0 and len(lines) == 4227 and lines == allnames


def test_custom_ok(tmp_path):
    cl = tmp_path / "c.txt"
    cl.write_text("U2\nMIR159\n")
    p, lines = run(tmp_path, "--names", NAMES, "--set", "custom", "--custom-list", str(cl))
    assert p.returncode == 0
    allnames = open(NAMES).read().splitlines()
    assert lines == [n for n in allnames if n in ("U2", "MIR159")]  # input order


def test_custom_missing_name_exit2(tmp_path):
    cl = tmp_path / "c.txt"
    cl.write_text("U2\nNOT_A_MODEL\n")
    p, _ = run(tmp_path, "--names", NAMES, "--set", "custom", "--custom-list", str(cl))
    assert p.returncode == 2 and "NOT_A_MODEL" in p.stderr


def test_custom_ignores_blank_and_comment_lines(tmp_path):
    cl = tmp_path / "c.txt"
    cl.write_text("# header\n\n  \nU2\n  # indented comment\n")
    p, lines = run(tmp_path, "--names", NAMES, "--set", "custom", "--custom-list", str(cl))
    assert p.returncode == 0 and lines == ["U2"]


def test_empty_result_exit2(tmp_path):
    names = tmp_path / "n.txt"
    names.write_text("U2\n5S_rRNA\n")
    p, _ = run(tmp_path, "--names", str(names), "--set", "mirna")
    assert p.returncode == 2 and "0 models" in p.stderr


def test_cm_input_reads_first_name_per_model(tmp_path):
    p, lines = run(tmp_path, "--cm", "tests/fixtures/ncrna/mini.cm", "--set", "all")
    assert p.returncode == 0
    assert lines == ["MIR159", "U2", "5S_rRNA"]  # one per model, not two
