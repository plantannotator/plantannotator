#!/usr/bin/env python3
"""Build the offline BUSCO/compleasm lineage `testchr4_odb12` used by `-profile test`.

    python3 assets/test_data/make_test_lineage.py --lineage-src <dir>/liliopsida_odb12

`--lineage-src` is the extracted BUSCO `liliopsida_odb12.2026-05-22.tar.gz` dataset
(busco-data.ezlab.org/v5/data/lineages/). Writes `busco_lineages/` next to this script, in the
`--busco_lineages_path` layout both tools read, via `make_lineage()` from
tests/fixtures/metrics/make_metrics_fixtures.py. Re-running gives byte-identical files.

`testchr4_odb12` holds 10 of the 2,821 liliopsida_odb12 BUSCOs (selection in README.md):
  PRESENT  8 BUSCOs found Complete (single copy) in the test data by BOTH full-lineage runs,
           BUSCO 6.1.0 protein mode on proteins.faa.gz and compleasm 0.2.9 on genome.fa.gz;
           the 8 with the smallest hmm + prfl files.
  ABSENT   2 BUSCOs Missing in both runs; the 2 with the smallest hmm + prfl files.
So the test run reports completeness 8/10 (80 %) instead of 0 %. It is a test fixture, not a
lineage to assess genomes with.
"""
import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tests", "fixtures", "metrics"))
from make_metrics_fixtures import make_lineage  # noqa: E402

NAME = "testchr4_odb12"
PRESENT = ["186298at4447", "160957at4447", "39648at4447", "179215at4447",
           "110322at4447", "143793at4447", "200698at4447", "157904at4447"]
ABSENT = ["182422at4447", "197999at4447"]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--lineage-src", required=True, help="extracted liliopsida_odb12 dataset directory")
    a = ap.parse_args(argv)
    proteins = make_lineage(a.lineage_src, os.path.join(HERE, "busco_lineages"),
                            name=NAME, buscos=sorted(PRESENT + ABSENT))
    missing = [b for b in PRESENT + ABSENT if b not in proteins]
    if missing:
        sys.exit("ancestral sequence missing for %s" % ", ".join(missing))
    return 0


if __name__ == "__main__":
    sys.exit(main())
