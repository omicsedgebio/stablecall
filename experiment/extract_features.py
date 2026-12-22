"""Per-call features for the PASS variant calls of one run."""

import argparse
import csv

import pysam

from stablecall.features import FEATURES, call_features, neighbour_distances, pileup_features
from stablecall.vcf import read_calls, site_key

ap = argparse.ArgumentParser()
for a in ("--vcf", "--bam", "--ref", "--out", "--sample", "--flowcell", "--model"):
    ap.add_argument(a, required=True)
a = ap.parse_args()
fa = pysam.FastaFile(a.ref)
bam = pysam.AlignmentFile(a.bam)
calls = [c for c in read_calls(a.vcf) if c.is_variant]
calls.sort(key=lambda c: (c.chrom, c.pos))
dists = {}
for chrom in {c.chrom for c in calls}:
    cc = [c for c in calls if c.chrom == chrom]
    for c, d in zip(cc, neighbour_distances([c.pos for c in cc]), strict=True):
        dists[(c.chrom, c.pos)] = d
with open(a.out, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["sample", "flowcell", "model", "chrom", "pos", "ref", "gt_alleles", *FEATURES])
    for c in calls:
        lo = max(0, c.pos - 1 - 60)
        ref_seq = fa.fetch(c.chrom, lo, c.pos - 1 + 60)
        f = call_features(c, ref_seq, offset=lo)
        f.update(pileup_features(bam, c))
        f["dist_prev"], f["dist_next"] = dists[(c.chrom, c.pos)]
        _, _, _, gt = site_key(c)
        w.writerow(
            [
                a.sample,
                a.flowcell,
                a.model,
                c.chrom,
                c.pos,
                c.ref,
                gt,
                *("" if f[k] is None else f[k] for k in FEATURES),
            ]
        )
print(f"{a.out}: {len(calls)} calls")
