import subprocess, sys, time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "bin" / "split_fasta_bins.py"


def write_fa(path, seqs, nl="\n"):
    path.write_bytes("".join(f">{h}{nl}{s}{nl}" for h, s in seqs).encode())


def run(tmp_path, seqs, bins, nl="\n"):
    fa = tmp_path / "in.fa"
    write_fa(fa, seqs, nl)
    out = tmp_path / "out"
    p = subprocess.run([sys.executable, str(SCRIPT), "--fasta", str(fa), "--bins", str(bins),
                        "--outdir", str(out)], capture_output=True, text=True)
    return p, out


def records(path):
    recs, h = {}, None
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            h = line[1:]
            recs[h] = ""
        else:
            recs[h] += line
    return recs


def test_greedy_balanced(tmp_path):
    seqs = [("a", "A" * 10), ("b", "A" * 100), ("c", "A" * 50), ("d", "A" * 90), ("e", "A" * 40)]
    p, out = run(tmp_path, seqs, 3)
    assert p.returncode == 0, p.stderr
    r = [records(out / f"bin00{i}.fa") for i in range(3)]
    assert [sum(map(len, x.values())) for x in r] == [100, 100, 90]
    assert [set(x) for x in r] == [{"b"}, {"d", "a"}, {"c", "e"}]
    # within-bin order = original file order
    assert list(r[1]) == ["a", "d"]
    assert not (out / "bin003.fa").exists()


def test_more_bins_than_sequences(tmp_path):
    p, out = run(tmp_path, [("a", "ACGT"), ("b", "AC")], 16)
    assert p.returncode == 0
    assert sorted(f.name for f in out.glob("bin*.fa")) == ["bin000.fa", "bin001.fa"]
    assert all(f.stat().st_size > 0 for f in out.glob("bin*.fa"))


def test_single_sequence(tmp_path):
    p, out = run(tmp_path, [("a", "ACGT")], 4)
    assert [f.name for f in out.glob("bin*.fa")] == ["bin000.fa"]


def test_never_splits_and_keeps_header_text(tmp_path):
    seqs = [("chr1 some text  here", "ACGT" * 5), ("chr2", "GG"), ("chr3 x", "TTT")]
    p, out = run(tmp_path, seqs, 2)
    got = {}
    for f in out.glob("bin*.fa"):
        got.update(records(f))
    assert got == dict(seqs)
    assert ">chr1 some text  here\n" in (out / "bin000.fa").read_text()


def test_zmb_format(tmp_path):
    p, out = run(tmp_path, [("a", "A" * 1_000_000), ("b", "C" * 500_000)], 2)
    assert (out / "zmb.txt").read_text().strip() == "1.5000"
    assert (out / "genome_size.txt").read_text().strip() == "1500000"


def test_empty_fasta_exit2(tmp_path):
    fa = tmp_path / "e.fa"
    fa.write_text("")
    p = subprocess.run([sys.executable, str(SCRIPT), "--fasta", str(fa), "--bins", "4",
                        "--outdir", str(tmp_path / "o")], capture_output=True, text=True)
    assert p.returncode == 2


def test_crlf_input(tmp_path):
    p, out = run(tmp_path, [("a b", "ACGTAC"), ("c", "GG")], 1, nl="\r\n")
    assert p.returncode == 0
    assert (out / "genome_size.txt").read_text().strip() == "8"
    assert records(out / "bin000.fa") == {"a b": "ACGTAC", "c": "GG"}
    assert (out / "bin000.fa").read_bytes() == b">a b\r\nACGTAC\r\n>c\r\nGG\r\n"


def test_wrapped_record_bytes_identical(tmp_path):
    fa = tmp_path / "w.fa"
    data = b">w desc\nACGTAC\nGTACGT\nAC\n>x\nTT\n"
    fa.write_bytes(data)
    out = tmp_path / "o"
    p = subprocess.run([sys.executable, str(SCRIPT), "--fasta", str(fa), "--bins", "1",
                        "--outdir", str(out)], capture_output=True, text=True)
    assert p.returncode == 0
    assert (out / "bin000.fa").read_bytes() == data
    assert (out / "genome_size.txt").read_text().strip() == "16"


def test_large_wrapped_record_is_fast(tmp_path):
    fa = tmp_path / "big.fa"
    line = b"ACGT" * 15 + b"\n"           # 60 bp/line
    nlines = 333_334                          # ~20 Mb
    with open(fa, "wb") as fh:
        fh.write(b">chrBig test\n")
        for _ in range(nlines):
            fh.write(line)
    out = tmp_path / "o"
    t0 = time.time()
    p = subprocess.run([sys.executable, str(SCRIPT), "--fasta", str(fa), "--bins", "2",
                        "--outdir", str(out)], capture_output=True, text=True)
    elapsed = time.time() - t0
    print("elapsed", elapsed)
    assert p.returncode == 0, p.stderr
    assert elapsed < 20
    assert (out / "bin000.fa").read_bytes() == fa.read_bytes()
    assert (out / "genome_size.txt").read_text().strip() == str(60 * nlines)
    assert [f.name for f in out.glob("bin*.fa")] == ["bin000.fa"]
