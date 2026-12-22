"""Turn one vcfeval output (query side) into per-call labels: tp -> 0 (stable), fp -> 1 (flipped)."""

import argparse
import gzip
import sys

ap = argparse.ArgumentParser()
for a in ("--tp", "--fp", "--tag", "--kind"):
    ap.add_argument(a, required=True)
a = ap.parse_args()
sample, flowcell, model = a.tag.split(".")
for path, flip in ((a.tp, 0), (a.fp, 1)):
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 5)
            sys.stdout.write(f"{sample}\t{flowcell}\t{model}\t{f[0]}\t{f[1]}\t{f[3]}\t{a.kind}\t{flip}\n")
