import subprocess, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "bin" / "cmscan_tbl2gff3.py"
FIXTURE = ROOT / "tests" / "fixtures" / "ncrna" / "fmt2_sample.tbl"


def run(tmp_path, tbl=FIXTURE):
    a, m = tmp_path / "all.gff3", tmp_path / "mirna.gff3"
    p = subprocess.run([sys.executable, str(SCRIPT), "--tbl", str(tbl), "--out-all", str(a),
                        "--out-mirna", str(m)], capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    rows = lambda f: [l.split("\t") for l in f.read_text().splitlines() if not l.startswith("#")]
    return a, m, rows(a), rows(m)


def attrs(row):
    return dict(kv.split("=", 1) for kv in row[8].split(";"))


def test_filters_inc_and_olp(tmp_path):
    a, m, rows, _ = run(tmp_path)
    names = [attrs(r)["Name"] for r in rows]
    assert "5S_rRNA" not in names      # olp "="
    assert "tRNA" not in names         # inc "?"
    assert sorted(names) == ["MIR159", "Plant_U3", "U2", "U6"]  # "*" and "^" kept


def test_seqid_is_target_name(tmp_path):
    _, _, rows, _ = run(tmp_path)
    assert {r[0] for r in rows} == {"Chr4", "seg2", "Chr1"}
    assert all(r[1] == "Infernal" for r in rows)


def test_sorted_and_ids_after_sort(tmp_path):
    _, _, rows, _ = run(tmp_path)
    keys = [(r[0], int(r[3]), int(r[4])) for r in rows]
    assert keys == sorted(keys)
    assert [attrs(r)["ID"] for r in rows] == [f"ncRNA_{i:06d}" for i in range(1, 5)]
    mir = [r for r in rows if attrs(r)["Name"] == "MIR159"][0]
    assert (mir[3], mir[4], mir[6]) == ("120201", "120300", "-")   # min/max for minus strand
    assert mir[5] == "80.1"


def test_types(tmp_path):
    _, _, rows, _ = run(tmp_path)
    t = {attrs(r)["Name"]: r[2] for r in rows}
    assert t["MIR159"] == "miRNA" and t["U2"] == "snRNA" and t["U6"] == "snRNA"


def test_percent_encoding(tmp_path):
    _, _, rows, _ = run(tmp_path)
    mir = [r for r in rows if attrs(r)["Name"] == "MIR159"][0]
    assert attrs(mir)["description"] == "microRNA MIR159%3B a%3Db%2C c"
    assert "%25" not in mir[8]  # no double encoding


def test_percent_sign_encoded_once(tmp_path):
    tbl = tmp_path / "p.tbl"
    tbl.write_text("1 U2 RF00004 s1 - - cm 1 9 1 9 + no 1 0.4 0.0 50.0 1e-9 ! * - - - - - - 9 100 50% GC\n")
    _, _, rows, _ = run(tmp_path, tbl)
    assert attrs(rows[0])["description"] == "50%25 GC"


def test_mirna_subset_same_ids(tmp_path):
    _, _, rows, mrows = run(tmp_path)
    assert len(mrows) == 1 and mrows[0][2] == "miRNA"
    assert mrows[0] == [r for r in rows if r[2] == "miRNA"][0]
    assert attrs(mrows[0])["ID"] == "ncRNA_000002"


def test_zero_hits_header_only(tmp_path):
    tbl = tmp_path / "z.tbl"
    tbl.write_text("#idx target name\n#\n")
    a, m, _, _ = run(tmp_path, tbl)
    assert a.read_text() == "##gff-version 3\n" and m.read_text() == "##gff-version 3\n"
