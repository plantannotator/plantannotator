import json, subprocess, sys, pathlib
F = pathlib.Path(__file__).parents[1] / "fixtures" / "raw"
def run(fa, gff, tmp_path):
    out = tmp_path / "o.json"
    subprocess.run([sys.executable, "bin/check_input.py", "raw", "--id", "t",
                    "--fasta", str(F/fa), "--gff", str(F/gff), "--out", str(out)], check=True)
    return json.loads(out.read_text())
def check(r, name): return next(c for c in r["checks"] if c["name"] == name)

def test_good_passes(tmp_path):
    r = run("good.fa", "good.gff3", tmp_path)
    assert r["status"] == "PASS" and r["gff_model"] == "gene_mrna"
def test_gzip_same_as_plain(tmp_path):
    assert run("good.fa.gz", "good.gff3.gz", tmp_path)["status"] == "PASS"
def test_header_description_ignored(tmp_path):
    assert check(run("good_desc.fa", "good.gff3", tmp_path), "gff_seqid_in_fasta")["status"] == "PASS"
def test_crlf_parsed(tmp_path):
    assert run("good_crlf.fa", "good_crlf.gff3", tmp_path)["status"] == "PASS"
def test_embedded_fasta_section_not_features(tmp_path):
    r = run("good.fa", "embedded_fasta.gff3", tmp_path)
    assert r["status"] == "PASS" and r["feature_inventory"]["gene"] == 2
def test_mrna_only_passes(tmp_path):
    r = run("good.fa", "mrna_only.gff3", tmp_path)
    assert r["status"] == "PASS" and r["gff_model"] == "mrna_only"
def test_cds_only_warns(tmp_path):
    r = run("good.fa", "cds_only.gff3", tmp_path)
    assert r["status"] == "WARN" and r["gff_model"] == "cds_only"
def test_bad_seqid_fails(tmp_path):
    r = run("good.fa", "bad_seqid.gff3", tmp_path)
    assert r["status"] == "FAIL" and check(r, "gff_seqid_in_fasta")["value"] >= 1
def test_coord_out_of_bounds_fails(tmp_path):
    assert check(run("good.fa", "bad_coord.gff3", tmp_path), "gff_coords_in_bounds")["status"] == "FAIL"
def test_duplicate_fasta_ids_fail(tmp_path):
    assert check(run("dup_ids.fa", "good.gff3", tmp_path), "fasta_duplicate_ids")["status"] == "FAIL"
def test_no_features_fails(tmp_path):
    r = run("good.fa", "no_features.gff3", tmp_path)
    assert r["status"] == "FAIL" and r["gff_model"] == "none"

# --- extra tests ---
def test_gzip_detected_by_magic_bytes_not_extension(tmp_path):
    assert run("good_gz_noext.fa", "good.gff3", tmp_path)["status"] == "PASS"
def test_transcript_counts_as_mrna_level(tmp_path):
    r = run("good.fa", "transcript_model.gff3", tmp_path)
    assert r["status"] == "PASS" and r["gff_model"] == "gene_mrna"
    assert r["feature_inventory"]["transcript"] == 1 and r["feature_inventory"]["mRNA"] == 0
def test_short_line_skipped_and_reported(tmp_path):
    r = run("good.fa", "short_line.gff3", tmp_path)
    inv = check(r, "gff_feature_inventory")
    assert r["status"] == "PASS" and inv["value"] == 6 and "1" in inv["message"]
def test_inventory_keys_always_present(tmp_path):
    inv = run("good.fa", "no_features.gff3", tmp_path)["feature_inventory"]
    assert inv["gene"] == 0 and inv["mRNA"] == 0 and inv["CDS"] == 0
def test_check_names_and_inventory_status(tmp_path):
    r = run("good.fa", "cds_only.gff3", tmp_path)
    assert [c["name"] for c in r["checks"]] == ["input_readable", "fasta_duplicate_ids", "gff_seqid_in_fasta",
                                                 "gff_coords_in_bounds", "gff_feature_inventory"]
    assert check(r, "gff_feature_inventory")["status"] == "WARN"

# --- fix round 1: BOM and coordinate edge cases ---
import gzip
import pytest

BOM = b"\xef\xbb\xbf"
FA_BYTES = (F / "good.fa").read_bytes()
GFF_BYTES = (F / "good.gff3").read_bytes()

def test_bom_fasta_passes(tmp_path):
    (tmp_path / "bom.fa").write_bytes(BOM + FA_BYTES)
    assert run(str(tmp_path / "bom.fa"), "good.gff3", tmp_path)["status"] == "PASS"
def test_bom_gff_feature_first_line_passes(tmp_path):
    body = b"".join(l + b"\n" for l in GFF_BYTES.splitlines() if not l.startswith(b"#"))
    (tmp_path / "bom.gff3").write_bytes(BOM + body)
    assert run("good.fa", str(tmp_path / "bom.gff3"), tmp_path)["status"] == "PASS"
def test_bom_gzip_fasta_passes(tmp_path):
    with gzip.open(tmp_path / "bom.fa.gz", "wb") as fh:
        fh.write(BOM + FA_BYTES)
    assert run(str(tmp_path / "bom.fa.gz"), "good.gff3", tmp_path)["status"] == "PASS"

# chr1 has length 50 in good.fa
@pytest.mark.parametrize("start,end,status,value", [
    ("0", "10", "FAIL", 1),     # start < 1
    ("20", "10", "FAIL", 1),    # start > end
    ("abc", "10", "FAIL", 1),   # non-integer
    ("10", "abc", "FAIL", 1),   # non-integer end
    ("10", "10", "PASS", 0),    # start == end
    ("1", "50", "PASS", 0),     # end == seqlen
    ("1", "51", "FAIL", 1),     # end == seqlen + 1
])
def test_coord_edge_cases(tmp_path, start, end, status, value):
    gff = tmp_path / "e.gff3"
    gff.write_text("##gff-version 3\nchr1\tt\tgene\t%s\t%s\t.\t+\t.\tID=g1\n"
                   "chr1\tt\tmRNA\t1\t10\t.\t+\t.\tID=m1;Parent=g1\n" % (start, end))
    c = check(run("good.fa", str(gff), tmp_path), "gff_coords_in_bounds")
    assert c["status"] == status and c["value"] == value


# --- unreadable (truncated / corrupt) inputs: a sample FAIL, never a script error (spec 5.1) ---
def _corrupt(tmp_path, name, src, mode):
    data = gzip.compress((F / src).read_bytes(), mtime=0)
    if mode == "truncated":
        data = data[: len(data) // 2]
    elif mode == "garbage":
        data = data[:10] + bytes(range(256)) * 4   # valid gzip header, corrupt deflate stream
    p = tmp_path / name
    p.write_bytes(data)
    return p


def run_raw(tmp_path, fa, gff, protein=None):
    out = tmp_path / "o.json"
    cmd = [sys.executable, "bin/check_input.py", "raw", "--id", "t", "--fasta", str(fa),
           "--gff", str(gff), "--out", str(out)]
    if protein is not None:
        cmd += ["--protein", str(protein)]
    p = subprocess.run(cmd, capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    return json.loads(out.read_text())


@pytest.mark.parametrize("mode", ["truncated", "garbage"])
def test_corrupt_gz_fasta_is_sample_fail(tmp_path, mode):
    r = run_raw(tmp_path, _corrupt(tmp_path, "bad.fa.gz", "good.fa", mode), F / "good.gff3")
    c = check(r, "input_readable")
    assert r["status"] == "FAIL" and c["status"] == "FAIL"
    assert "fasta" in c["message"] and "bad.fa.gz" in c["message"]
    assert r["gff_model"] == "none" and r["feature_inventory"]["gene"] == 0


def test_committed_truncated_fixture_is_sample_fail(tmp_path):
    r = run_raw(tmp_path, F / "truncated.fa.gz", F / "good.gff3")
    assert r["status"] == "FAIL" and check(r, "input_readable")["status"] == "FAIL"


@pytest.mark.parametrize("mode", ["truncated", "garbage"])
def test_corrupt_gz_gff_is_sample_fail(tmp_path, mode):
    r = run_raw(tmp_path, F / "good.fa", _corrupt(tmp_path, "bad.gff3.gz", "good.gff3", mode))
    c = check(r, "input_readable")
    assert r["status"] == "FAIL" and "gff" in c["message"] and "bad.gff3.gz" in c["message"]


def test_corrupt_gz_protein_is_sample_fail(tmp_path):
    r = run_raw(tmp_path, F / "good.fa", F / "good.gff3", _corrupt(tmp_path, "bad.faa.gz", "good.fa", "truncated"))
    c = check(r, "input_readable")
    assert r["status"] == "FAIL" and "protein" in c["message"] and "bad.faa.gz" in c["message"]


def test_readable_protein_passes(tmp_path):
    r = run_raw(tmp_path, F / "good.fa", F / "good.gff3", F / "good.fa.gz")
    c = check(r, "input_readable")
    assert r["status"] == "PASS" and c["status"] == "PASS" and "protein" in c["message"]


def test_every_unreadable_file_is_named(tmp_path):
    r = run_raw(tmp_path, _corrupt(tmp_path, "bad.fa.gz", "good.fa", "truncated"),
                _corrupt(tmp_path, "bad.gff3.gz", "good.gff3", "garbage"))
    c = check(r, "input_readable")
    assert c["value"] == 2 and "bad.fa.gz" in c["message"] and "bad.gff3.gz" in c["message"]
