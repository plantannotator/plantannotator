#!/usr/bin/env python3
"""Build the 6-model Rfam 15.1 test CM and its clanin from a full Rfam 15.1 download.

    python3 assets/test_data/make_test_rfam.py --cm Rfam.cm --clanin Rfam.clanin \
        [--outdir assets/test_data/rfam]

Needs Python 3 (standard library) and `cmfetch` from Infernal 1.1.5. A `cmfetch` on PATH is used;
otherwise it runs in the pipeline's infernal container (IMAGE below) through docker.
The full Rfam.cm is copied to a temporary directory and indexed there (`cmfetch --index`);
the input files are only read. Output is deterministic (model order fixed by MODELS below):
re-running gives byte-identical files.

Writes <outdir>/Rfam.test.cm (not cmpress-ed: the pipeline does that) and Rfam.test.clanin
(the Rfam clanin restricted to the 6 models; a clan with no member left is dropped).
"""
import argparse
import os
import shutil
import subprocess
import sys
import tempfile

IMAGE = "community.wave.seqera.io/library/infernal:1.1.5--8877beae3740ff72"
HERE = os.path.dirname(os.path.abspath(__file__))
# MIR166, MIR5635: hit in the test genome; MIR159, MIR390: no hit; U2, snoR138: non-miRNA, hit.
MODELS = ["MIR166", "MIR5635", "MIR159", "MIR390", "U2", "snoR138"]


def cmfetch_prefix(workdir):
    if shutil.which("cmfetch"):
        return ["cmfetch"]
    return ["docker", "run", "--rm", "--network", "none", "-u", "%d:%d" % (os.getuid(), os.getgid()),
            "-v", workdir + ":/w", "-w", "/w", IMAGE, "cmfetch"]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--cm", required=True, help="full Rfam 15.1 Rfam.cm")
    ap.add_argument("--clanin", required=True, help="full Rfam 15.1 Rfam.clanin")
    ap.add_argument("--outdir", default=os.path.join(HERE, "rfam"))
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        shutil.copyfile(a.cm, os.path.join(tmp, "Rfam.cm"))
        with open(os.path.join(tmp, "names.txt"), "w") as fh:
            fh.write("\n".join(MODELS) + "\n")
        pre = cmfetch_prefix(tmp)
        subprocess.run(pre + ["--index", "Rfam.cm"] if pre[0] != "cmfetch" else pre + ["--index", os.path.join(tmp, "Rfam.cm")],
                       check=True, cwd=tmp, stdout=subprocess.DEVNULL)
        cm = os.path.join(tmp, "Rfam.cm") if pre[0] == "cmfetch" else "Rfam.cm"
        nm = os.path.join(tmp, "names.txt") if pre[0] == "cmfetch" else "names.txt"
        r = subprocess.run(pre + ["-f", cm, nm], check=True, cwd=tmp, stdout=subprocess.PIPE)
    with open(os.path.join(a.outdir, "Rfam.test.cm"), "wb") as fh:
        fh.write(r.stdout)
    keep = set(MODELS)
    out = []
    with open(a.clanin) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            members = [m for m in f[1:] if m in keep]
            if members:
                out.append("\t".join([f[0]] + members) + "\n")
    with open(os.path.join(a.outdir, "Rfam.test.clanin"), "w") as fh:
        fh.writelines(out)
    print("wrote %s (%d models) and Rfam.test.clanin (%d clans)" % (a.outdir, len(MODELS), len(out)), file=sys.stderr)


if __name__ == "__main__":
    main()
