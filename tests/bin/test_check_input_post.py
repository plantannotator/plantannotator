import json, subprocess, sys, pathlib, importlib.util
F = pathlib.Path(__file__).parents[1] / "fixtures" / "post"
_spec = importlib.util.spec_from_file_location(
    "check_input", pathlib.Path(__file__).parents[2] / "bin" / "check_input.py")
ci = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ci)


def gff_text(genes):
    """genes: list of (gene_id, transcript_id)."""
    s = "##gff-version 3\n"
    for g, t in genes:
        s += "chr1\tAGAT\tgene\t1\t300\t.\t+\t.\tID=%s\n" % g
        s += "chr1\tAGAT\tmRNA\t1\t300\t.\t+\t.\tID=%s;Parent=%s\n" % (t, g)
        s += "chr1\tAGAT\texon\t1\t300\t.\t+\t.\tID=%s.e1;Parent=%s\n" % (t, t)
        s += "chr1\tAGAT\tCDS\t1\t300\t.\t+\t0\tID=%s.c1;Parent=%s\n" % (t, t)
    return s


def faa(d):
    return "".join(">%s\n%s\n" % (k, v) for k, v in d.items())


def run(tmp_path, gff, ext, author=None, min_map="0.90"):
    (tmp_path / "g.gff3").write_text(gff)
    (tmp_path / "e.faa").write_text(ext)
    cmd = [sys.executable, "bin/check_input.py", "post", "--id", "t",
           "--gff", str(tmp_path / "g.gff3"), "--extracted-proteins", str(tmp_path / "e.faa"),
           "--min-protein-map", min_map, "--out", str(tmp_path / "o.json")]
    if author is not None:
        (tmp_path / "a.faa").write_text(author)
        cmd += ["--author-proteins", str(tmp_path / "a.faa")]
    subprocess.run(cmd, check=True)
    return json.loads((tmp_path / "o.json").read_text())


def check(r, name): return next(c for c in r["checks"] if c["name"] == name)


def test_post_pass_without_author(tmp_path):
    r = run(tmp_path, (F / "good.gff3").read_text(), (F / "good.faa").read_text())
    assert r["status"] == "PASS" and r["stage"] == "post"
    assert not any(c["name"].startswith("author_") for c in r["checks"])
    assert check(r, "n_genes")["value"] == 1
    assert check(r, "internal_stop_fraction")["status"] == "PASS"
    assert "feature_inventory" not in r and "gff_model" not in r


def test_zero_genes_fails(tmp_path):
    r = run(tmp_path, "##gff-version 3\n", faa({"t1": "MK"}))
    assert r["status"] == "FAIL" and check(r, "n_genes")["status"] == "FAIL"


def test_zero_extracted_fails(tmp_path):
    r = run(tmp_path, gff_text([("g1", "g1.1")]), "")
    assert check(r, "n_extracted_proteins")["status"] == "FAIL"


def test_internal_stop_fraction_reported(tmp_path):
    r = run(tmp_path, gff_text([("g1", "t1"), ("g2", "t2")]), faa({"t1": "MK*L", "t2": "MKL"}))
    c = check(r, "internal_stop_fraction")
    assert c["value"] == 0.5 and c["status"] == "PASS"


def test_author_suffix_variants_map(tmp_path):
    gff = gff_text([("G1", "g1"), ("G2", "g2-RA"), ("G3", "g3")])
    ext = faa({"g1": "MKL", "g2-RA": "MKL", "g3": "MKL"})
    auth = faa({"g1.p1": "MKL", "g2-PA": "MKL", "g3.1": "MKL"})
    r = run(tmp_path, gff, ext, auth)
    assert check(r, "author_protein_map_rate")["value"] == 1.0
    assert r["status"] == "PASS"


def test_author_trailing_star_ignored_in_seq_compare(tmp_path):
    r = run(tmp_path, gff_text([("g1", "t1")]), faa({"t1": "MKL"}), faa({"t1": "MKL*"}))
    assert check(r, "author_protein_seq_identical")["value"] == 1.0


def test_low_map_rate_fails(tmp_path):
    ids = ["t%d" % i for i in range(10)]
    gff = gff_text([("g%d" % i, t) for i, t in enumerate(ids)])
    ext = faa({t: "MKL" for t in ids})
    auth = faa({**{t: "MKL" for t in ids[:5]}, **{"zz%d" % i: "MKL" for i in range(5)}})
    r = run(tmp_path, gff, ext, auth)
    c = check(r, "author_protein_map_rate")
    assert c["value"] == 0.5 and c["status"] == "FAIL"


def test_seq_mismatch_warns(tmp_path):
    ids = ["t%d" % i for i in range(10)]
    gff = gff_text([("g%d" % i, t) for i, t in enumerate(ids)])
    ext = faa({t: "MKL" for t in ids})
    auth = faa({t: ("MKL" if i < 5 else "MAA") for i, t in enumerate(ids)})
    r = run(tmp_path, gff, ext, auth)
    assert check(r, "author_protein_map_rate")["status"] == "PASS"
    assert check(r, "author_protein_seq_identical")["status"] == "WARN"
    assert r["status"] == "WARN"


def test_author_maps_to_gene_level(tmp_path):
    r = run(tmp_path, gff_text([("geneA", "rna-XYZ")]), faa({"rna-XYZ": "MKL"}), faa({"geneA": "MKL"}))
    assert check(r, "author_protein_map_rate")["value"] == 1.0
    assert check(r, "author_protein_seq_identical")["value"] == 1.0


def test_nothing_comparable_warns_null(tmp_path):
    # maps (gene exists) but its transcript has no extracted protein
    r = run(tmp_path, gff_text([("g1", "t1"), ("g2", "t2")]), faa({"t2": "MKL"}), faa({"g1": "MKL"}))
    c = check(r, "author_protein_seq_identical")
    assert c["value"] is None and c["status"] == "WARN"


def test_normalize_id_units():
    for a, b in [("g1.p1", "g1"), ("g2-PA", "g2"), ("g2-RA", "g2"), ("g3.1", "g3"),
                 ("g1.1.p1", "g1"), ("AT1G01010.1", "AT1G01010"), ("geneX", "geneX")]:
        assert ci.normalize_id(a) == b


def test_multi_isoform_nonextracted_not_compared(tmp_path):
    gff = gff_text([("Vp01g000010", "Vp01g000010.1")]) + \
        "chr1\tAGAT\tmRNA\t1\t300\t.\t+\t.\tID=Vp01g000010.2;Parent=Vp01g000010\n"
    ext = faa({"Vp01g000010.2": "MKLVV"})
    auth = faa({"Vp01g000010.1": "MKL", "Vp01g000010.2": "MKLVV"})
    r = run(tmp_path, gff, ext, auth)
    assert check(r, "author_protein_map_rate")["value"] == 1.0
    c = check(r, "author_protein_seq_identical")
    assert c["value"] == 1.0 and c["status"] == "PASS"
    assert "1 mapped but not compared" in c["message"] and "identical 1/1" in c["message"]
    amb = check(r, "author_protein_ambiguous_ids")
    assert amb["value"] == 0.0 and amb["status"] == "PASS"


def _collapsed_set(tmp_path, n_exact, n_collapsed):
    # gene_i with transcripts gi.1 and gi.2 (normalize to gi); authors use "gi" via gene exact
    # for exact; collapsed authors use "gi.p1" -> normalized key gi shared by gi.1/gi.2
    gff, ext, auth = "##gff-version 3\n", {}, {}
    for i in range(n_exact + n_collapsed):
        g = "G%d" % i
        gff += "chr1\tA\tgene\t1\t9\t.\t+\t.\tID=%s\n" % g
        for s in (1, 2):
            gff += "chr1\tA\tmRNA\t1\t9\t.\t+\t.\tID=t%d.%d;Parent=%s\n" % (i, s, g)
        ext["t%d.1" % i] = "MKL"
        auth["t%d.1" % i if i < n_exact else "t%d.p1" % i] = "MKL"
    return gff, faa(ext), faa(auth)


def test_collapsed_ids_warn_not_fail(tmp_path):
    r = run(tmp_path, *_collapsed_set(tmp_path, 1, 9))
    amb = check(r, "author_protein_ambiguous_ids")
    assert amb["value"] == 0.9 and amb["status"] == "WARN"
    assert check(r, "author_protein_map_rate")["status"] == "PASS"
    assert r["status"] == "WARN"
    names = [c["name"] for c in r["checks"]]
    assert names.index("author_protein_ambiguous_ids") == names.index("author_protein_map_rate") + 1


def test_exact_ids_not_ambiguous(tmp_path):
    r = run(tmp_path, *_collapsed_set(tmp_path, 10, 0))
    amb = check(r, "author_protein_ambiguous_ids")
    assert amb["value"] == 0.0 and amb["status"] == "PASS" and r["status"] == "PASS"


def test_gene_level_author_uses_longest_isoform(tmp_path):
    gff = gff_text([("Vp01g000010", "Vp01g000010.1")]) + \
        "chr1\tAGAT\tmRNA\t1\t300\t.\t+\t.\tID=Vp01g000010.2;Parent=Vp01g000010\n"
    r = run(tmp_path, gff, faa({"Vp01g000010.2": "MKLVV"}), faa({"Vp01g000010": "MKLVV"}))
    c = check(r, "author_protein_seq_identical")
    assert c["value"] == 1.0 and "identical 1/1" in c["message"] and "0 mapped but not" in c["message"]


S = F / "id_styles"


def run_style(tmp_path, style, author_style=None):
    return run(tmp_path, (S / ("%s.agat.gff3" % style)).read_text(),
               (S / ("%s.extracted.faa" % style)).read_text(),
               (S / ("%s.author.faa" % (author_style or style))).read_text())


def test_ensembl_ids_map(tmp_path):
    # GFF: ID=transcript:AT1G01010.1 (transcript_id=AT1G01010.1); peptide: >AT1G01010.1 pep ...
    r = run_style(tmp_path, "ensembl")
    assert check(r, "author_protein_map_rate")["value"] == 1.0
    assert check(r, "author_protein_ambiguous_ids")["value"] == 0.0
    assert check(r, "author_protein_seq_identical")["value"] == 1.0
    assert r["status"] == "PASS"


def test_refseq_ids_map_through_cds_protein_id(tmp_path):
    # GFF: mRNA ID=rna-XM_000001.1, CDS protein_id=XP_000001.1 (on every CDS segment); peptide: >XP_000001.1
    r = run_style(tmp_path, "refseq")
    assert check(r, "author_protein_map_rate")["value"] == 1.0
    assert check(r, "author_protein_ambiguous_ids")["value"] == 0.0
    assert check(r, "author_protein_seq_identical")["value"] == 1.0
    assert r["status"] == "PASS"


def test_phytozome_ids_map_through_name_and_p_suffix(tmp_path):
    # GFF: mRNA ID=Glyma.01G000100.1.Wm82.a4.v1;Name=Glyma.01G000100.1; peptide: >Glyma.01G000100.1.p
    r = run_style(tmp_path, "phytozome")
    assert check(r, "author_protein_map_rate")["value"] == 1.0
    # each isoform maps to its own transcript, not collapsed onto the gene
    assert check(r, "author_protein_ambiguous_ids")["value"] == 0.0
    assert check(r, "author_protein_seq_identical")["value"] == 1.0
    assert r["status"] == "PASS"


def test_ensembl_gene_level_author_ids_map(tmp_path):
    # gene-level ids (gene_id / ID=gene:<id>) resolve to the gene's longest extracted isoform
    gff = (S / "ensembl.agat.gff3").read_text()
    ext = (S / "ensembl.extracted.faa").read_text()
    r = run(tmp_path, gff, ext, faa({"AT1G01010": "MKLVAAGT", "AT1G01020": "MSTPQRRW"}))
    assert check(r, "author_protein_map_rate")["value"] == 1.0
    assert check(r, "author_protein_seq_identical")["value"] == 1.0


def test_unrelated_ids_still_fail(tmp_path):
    for style in ("ensembl", "refseq", "phytozome"):
        r = run_style(tmp_path, style, author_style="unrelated")
        c = check(r, "author_protein_map_rate")
        assert c["value"] == 0.0 and c["status"] == "FAIL" and r["status"] == "FAIL", style
        assert "Zm00001eb000010_P001" in c["message"]  # unmapped examples are shown


def test_alias_shared_by_two_transcripts_is_ambiguous(tmp_path):
    # the same Name on two transcripts: an author id hitting it maps, but counts as ambiguous
    gff = ("##gff-version 3\n"
           "chr1\tA\tgene\t1\t9\t.\t+\t.\tID=gA\n"
           "chr1\tA\tmRNA\t1\t9\t.\t+\t.\tID=tA1;Parent=gA;Name=shared\n"
           "chr1\tA\tmRNA\t1\t9\t.\t+\t.\tID=tA2;Parent=gA;Name=shared\n")
    r = run(tmp_path, gff, faa({"tA1": "MKL", "tA2": "MKL"}), faa({"shared": "MKL"}))
    assert check(r, "author_protein_map_rate")["value"] == 1.0
    amb = check(r, "author_protein_ambiguous_ids")
    assert amb["value"] == 1.0 and amb["status"] == "WARN" and "shared" in amb["message"]


def test_exact_id_beats_alias_of_another_transcript(tmp_path):
    # t2's Name equals t1's ID: author "t1" must resolve to t1 (exact), not ambiguously
    gff = ("##gff-version 3\n"
           "chr1\tA\tgene\t1\t9\t.\t+\t.\tID=g1\n"
           "chr1\tA\tmRNA\t1\t9\t.\t+\t.\tID=t1;Parent=g1\n"
           "chr1\tA\tmRNA\t1\t9\t.\t+\t.\tID=t2;Parent=g1;Name=t1\n")
    r = run(tmp_path, gff, faa({"t1": "MKL", "t2": "MAA"}), faa({"t1": "MKL"}))
    assert check(r, "author_protein_ambiguous_ids")["value"] == 0.0
    assert check(r, "author_protein_seq_identical")["value"] == 1.0


def raw_report(tmp_path, inventory, model="gene_mrna"):
    p = tmp_path / "raw.json"
    p.write_text(json.dumps({"id": "t", "stage": "raw", "status": "PASS", "checks": [],
                             "feature_inventory": inventory, "gff_model": model}))
    return p


def run_with_raw(tmp_path, gff, ext, raw):
    (tmp_path / "g.gff3").write_text(gff)
    (tmp_path / "e.faa").write_text(ext)
    subprocess.run([sys.executable, "bin/check_input.py", "post", "--id", "t",
                    "--gff", str(tmp_path / "g.gff3"), "--extracted-proteins", str(tmp_path / "e.faa"),
                    "--raw-report", str(raw), "--out", str(tmp_path / "o.json")], check=True)
    return json.loads((tmp_path / "o.json").read_text())


def _n_genes(n):
    return gff_text([("g%d" % i, "t%d" % i) for i in range(n)]), faa({"t%d" % i: "MKL" for i in range(n)})


def test_transcript_count_preserved_passes(tmp_path):
    gff, ext = _n_genes(20)
    r = run_with_raw(tmp_path, gff, ext, raw_report(tmp_path, {"gene": 20, "mRNA": 20, "CDS": 20}))
    c = check(r, "transcript_count_preserved")
    assert c["status"] == "PASS" and c["value"] == 1.0 and r["status"] == "PASS"
    assert "20" in c["message"]


def test_truncated_normalization_fails(tmp_path):
    # the smoke scenario: normalisation kept 62 of 1000 transcripts (no author protein column)
    gff, ext = _n_genes(62)
    r = run_with_raw(tmp_path, gff, ext, raw_report(tmp_path, {"gene": 1000, "mRNA": 1000, "CDS": 4000}))
    c = check(r, "transcript_count_preserved")
    assert c["status"] == "FAIL" and r["status"] == "FAIL"
    assert c["value"] == 0.062
    assert "62" in c["message"] and "1000" in c["message"]


def test_small_transcript_loss_warns(tmp_path):
    gff, ext = _n_genes(98)
    r = run_with_raw(tmp_path, gff, ext, raw_report(tmp_path, {"gene": 100, "mRNA": 99, "transcript": 1, "CDS": 100}))
    c = check(r, "transcript_count_preserved")
    assert c["status"] == "WARN" and c["value"] == 0.98 and r["status"] == "WARN"


def test_more_transcripts_after_normalization_passes(tmp_path):
    # mrna features added by normalisation (e.g. gene + exon/CDS without mRNA) are not a loss
    gff, ext = _n_genes(10)
    r = run_with_raw(tmp_path, gff, ext, raw_report(tmp_path, {"gene": 10, "mRNA": 8, "CDS": 10}))
    assert check(r, "transcript_count_preserved")["status"] == "PASS"


def test_cds_only_raw_skips_transcript_count(tmp_path):
    gff, ext = _n_genes(3)
    r = run_with_raw(tmp_path, gff, ext, raw_report(tmp_path, {"gene": 0, "mRNA": 0, "CDS": 3}, model="cds_only"))
    c = check(r, "transcript_count_preserved")
    assert c["status"] == "PASS" and c["value"] is None and "cds_only" in c["message"]


def test_raw_report_without_inventory_is_script_error(tmp_path):
    gff, ext = _n_genes(3)
    raw = tmp_path / "raw.json"
    raw.write_text(json.dumps({"id": "t", "stage": "raw", "status": "PASS", "checks": []}))
    (tmp_path / "g.gff3").write_text(gff)
    (tmp_path / "e.faa").write_text(ext)
    p = subprocess.run([sys.executable, "bin/check_input.py", "post", "--id", "t",
                        "--gff", str(tmp_path / "g.gff3"), "--extracted-proteins", str(tmp_path / "e.faa"),
                        "--raw-report", str(raw), "--out", str(tmp_path / "o.json")], capture_output=True, text=True)
    assert p.returncode != 0 and "feature_inventory" in p.stderr


def test_unreadable_author_protein_is_sample_fail(tmp_path):
    import gzip as _gz
    gff, ext = _n_genes(3)
    (tmp_path / "g.gff3").write_text(gff)
    (tmp_path / "e.faa").write_text(ext)
    bad = tmp_path / "a.faa.gz"
    bad.write_bytes(_gz.compress(ext.encode() * 50, mtime=0)[:40])
    p = subprocess.run([sys.executable, "bin/check_input.py", "post", "--id", "t",
                        "--gff", str(tmp_path / "g.gff3"), "--extracted-proteins", str(tmp_path / "e.faa"),
                        "--author-proteins", str(bad), "--out", str(tmp_path / "o.json")],
                       capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    r = json.loads((tmp_path / "o.json").read_text())
    c = check(r, "author_protein_readable")
    assert r["status"] == "FAIL" and c["status"] == "FAIL" and "a.faa.gz" in c["message"]
    assert not any(x["name"] == "author_protein_map_rate" for x in r["checks"])
