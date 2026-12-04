#!/usr/bin/env python3
"""Select a subset of Rfam model names (mirna / plant / all / custom).

Names come from --names (one per line) or --cm (an Rfam.cm; NAME taken from
each INFERNAL1/a block only, not from the HMMER3/f filter block). Output keeps
input order, one name per line. Exit 2 if the result is empty or a custom name
is missing. Standard library only.
"""
import argparse
import sys

PLANT_EXACT = {"U1", "U2", "U4", "U5", "U6", "U11", "U12", "U4atac", "U6atac",
               "U3", "U54", "RNase_MRP"}
PLANT_SUBSTR = ("plant_srp", "plant_u", "plastid", "rnase_mrp", "acea_u3",
                "telomerase")


def is_mirna(name):
    return name.startswith("MIR")


def is_plant(name):
    low = name.lower()
    return (is_mirna(name) or low.startswith(("snor", "snod"))
            or name in PLANT_EXACT or any(s in low for s in PLANT_SUBSTR))


def read_names(path):
    with open(path) as fh:
        return [ln.strip() for ln in fh if ln.strip()]


def read_cm_names(path):
    names, want = [], False
    with open(path) as fh:
        for line in fh:
            if line.startswith("INFERNAL1"):
                want = True
            elif want and line.startswith("NAME"):
                names.append(line.split()[1])
                want = False
    return names


def read_custom(path):
    with open(path) as fh:
        return [ln.strip() for ln in fh
                if ln.strip() and not ln.strip().startswith("#")]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--names")
    src.add_argument("--cm")
    ap.add_argument("--set", dest="subset", required=True,
                    choices=["mirna", "plant", "all", "custom"])
    ap.add_argument("--custom-list")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)

    names = read_names(a.names) if a.names else read_cm_names(a.cm)
    if a.subset == "custom":
        if not a.custom_list:
            ap.error("--set custom requires --custom-list")
        wanted = read_custom(a.custom_list)
        have = set(names)
        missing = [n for n in wanted if n not in have]
        if missing:
            sys.stderr.write("ERROR: names not in Rfam model set: %s\n"
                             % ", ".join(missing))
            return 2
        ws = set(wanted)
        sel = [n for n in names if n in ws]
    elif a.subset == "mirna":
        sel = [n for n in names if is_mirna(n)]
    elif a.subset == "plant":
        sel = [n for n in names if is_plant(n)]
    else:
        sel = list(names)
    if not sel:
        sys.stderr.write("ERROR: subset '%s' selected 0 models\n" % a.subset)
        return 2
    with open(a.out, "w") as fh:
        fh.write("".join(n + "\n" for n in sel))
    return 0


if __name__ == "__main__":
    sys.exit(main())
