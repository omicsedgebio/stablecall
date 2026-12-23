"""Pilot analysis (HG002, chr20:30-35 Mb): the numbers behind the README's negative result.

Exploratory, not pre-registered. With one genome there is no leave-one-genome-out test, so the
model is trained on one flowcell and tested on the other. Both flowcells share the same loci,
which favours the model; the comparison with QUAL is therefore an upper bound for the model.

Usage: python experiment/pilot_analysis.py experiment/pilot/data > experiment/pilot/RESULTS.md
"""

from __future__ import annotations

import csv
import gzip
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import average_precision_score, roc_auc_score

from stablecall.features import FEATURES

KEY = ("sample", "flowcell", "model", "chrom", "pos", "ref")
SEED = 20261222


def rows_of(path: Path) -> list[dict]:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def num(v: str | None) -> float:
    return float(v) if v not in ("", None) else np.nan


def load(d: Path) -> list[dict]:
    feats = {}
    for p in sorted(d.glob("*.features.tsv*")):
        for r in rows_of(p):
            feats[tuple(r[k] for k in KEY)] = r
    labels: dict = defaultdict(dict)
    for p in sorted(d.glob("*.labels.tsv*")):
        for r in rows_of(p):
            labels[tuple(r[k] for k in KEY)][r["kind"]] = int(r["flip"])
    out = []
    for k, r in feats.items():
        lab = labels.get(k, {})
        if "repeat" in lab:
            out.append({**r, "lab": lab})
    return out


def rate(xs: list) -> str:
    xs = [x for x in xs if x is not None]
    return f"{np.mean(xs):.1%}" if xs else "n/a"


def strata(rows: list[dict]) -> None:
    def group(name: str, keyf) -> None:
        g: dict = defaultdict(list)
        for r in rows:
            g[keyf(r)].append(r["lab"])
        print(f"| {name} | calls | repeat flip | reproduce flip | wrong vs GIAB |\n|---|---|---|---|---|")
        for k in sorted(g, key=str):
            v = g[k]
            print(f"| {k} | {len(v):,} | {rate([x['repeat'] for x in v])} | "
                  f"{rate([x.get('reproduce') for x in v])} | {rate([x.get('truth') for x in v])} |")
        print()

    group("All callable positions", lambda r: "all")
    group("Megabase", lambda r: f"chr20:{int(r['pos']) // 1_000_000} Mb")
    group("Inside GIAB benchmark regions", lambda r: "yes" if "truth" in r["lab"] else "no")
    group("Inside GIAB, by type", lambda r: ("inside" if "truth" in r["lab"] else "outside")
          + (", SNV" if r["is_snv"] == "1.0" else ", indel"))

    print("| Comparison | wrong vs GIAB among flipped | among stable |\n|---|---|---|")
    for kind in ("repeat", "reproduce"):
        t = [(r["lab"][kind], r["lab"]["truth"]) for r in rows if kind in r["lab"] and "truth" in r["lab"]]
        print(f"| {kind} | {rate([e for f, e in t if f == 1])} (n={sum(f for f, _ in t):,}) | "
              f"{rate([e for f, e in t if f == 0])} (n={sum(1 - f for f, _ in t):,}) |")
    print()


def cross_flowcell(rows: list[dict]) -> None:
    x = np.array([[num(r[c]) for c in FEATURES] for r in rows])
    fc = np.array([r["flowcell"] for r in rows])
    qual = np.array([num(r["qual"]) for r in rows])
    giab = np.array(["truth" in r["lab"] for r in rows])
    correct = np.array([r["lab"].get("truth") == 0 for r in rows])
    snv = np.array([r["is_snv"] == "1.0" for r in rows])
    fcs = sorted(set(fc))
    print("| Label | Subset | calls | flips | model AUROC | -QUAL AUROC | model AUPRC | -QUAL AUPRC |")
    print("|---|---|---|---|---|---|---|---|")
    for kind in ("repeat", "reproduce"):
        y = np.array([r["lab"].get(kind, -1) for r in rows])
        ok = y >= 0
        subsets = [
            ("all callable", ok),
            ("inside GIAB", ok & giab),
            ("inside GIAB, indels", ok & giab & ~snv),
            ("correct calls only", ok & correct),
            ("correct indels only", ok & correct & ~snv),
        ]
        for name, sub in subsets:
            ys, sm, sq = [], [], []
            for tr in fcs:
                te = next(f for f in fcs if f != tr)
                a, b = sub & (fc == tr), sub & (fc == te)
                m = HistGradientBoostingClassifier(random_state=SEED).fit(x[a], y[a])
                ys.append(y[b])
                sm.append(m.predict_proba(x[b])[:, 1])
                sq.append(-qual[b])
            yy, s1, s2 = np.concatenate(ys), np.concatenate(sm), np.concatenate(sq)
            print(f"| {kind} | {name} | {len(yy):,} | {int(yy.sum()):,} ({yy.mean():.1%}) | "
                  f"{roc_auc_score(yy, s1):.3f} | {roc_auc_score(yy, s2):.3f} | "
                  f"{average_precision_score(yy, s1):.3f} | {average_precision_score(yy, s2):.3f} |")
    print()


def main() -> None:
    rows = load(Path(sys.argv[1]))
    print("# StableCall pilot results (HG002, chr20:30-35 Mb)\n")
    print("Generated by `experiment/pilot_analysis.py` from `experiment/pilot/data/` "
          "(outputs of Actions run 51197462832). Exploratory, not pre-registered.\n")
    print("## Flip rates and correctness\n")
    strata(rows)
    print("## Model vs QUAL (train on one flowcell, test on the other)\n")
    print("Both flowcells share the same loci, which favours the model: read these as an upper bound.\n")
    cross_flowcell(rows)


if __name__ == "__main__":
    main()
