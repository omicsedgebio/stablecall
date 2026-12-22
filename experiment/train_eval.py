"""Train and evaluate the flip model, leave-one-genome-out, against pre-registered baselines.

Inputs: *.features.tsv and *.labels.tsv from the call and compare jobs.
Outputs: <out>/results.json, and <out>/stablecall_model.joblib (refit on all genomes) for the CLI.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from collections import defaultdict
from pathlib import Path

import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from stablecall.features import FEATURES

CONTEXT = ["is_snv", "is_ins", "is_del", "indel_length", "hp_length", "str_period", "str_span", "gc"]
SEED = 20261222


def load(directory: Path, suffix: str) -> list[dict]:
    rows = []
    for p in sorted(directory.glob(f"*{suffix}")):
        with p.open() as fh:
            rows += list(csv.DictReader(fh, delimiter="\t"))
    return rows


def matrix(rows: list[dict], cols: list[str]) -> np.ndarray:
    return np.array([[float(r[c]) if r.get(c) not in ("", None) else np.nan for c in cols] for r in rows])


def metrics(y: np.ndarray, s: np.ndarray) -> dict:
    if len(set(y)) < 2:
        return {"n": len(y), "pos": int(y.sum()), "auroc": None, "auprc": None}
    return {
        "n": len(y),
        "pos": int(y.sum()),
        "auroc": round(float(roc_auc_score(y, s)), 4),
        "auprc": round(float(average_precision_score(y, s)), 4),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--features", type=Path, required=True)
    ap.add_argument("--labels", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--kind", default="repeat", help="primary label: repeat | reproduce")
    a = ap.parse_args()
    feats = {
        (r["sample"], r["flowcell"], r["model"], r["chrom"], r["pos"], r["ref"]): r
        for r in load(a.features, ".features.tsv")
    }
    labels = defaultdict(dict)
    for r in load(a.labels, ".labels.tsv"):
        labels[(r["sample"], r["flowcell"], r["model"], r["chrom"], r["pos"], r["ref"])][r["kind"]] = int(r["flip"])
    rows = []
    for k, f in feats.items():
        lab = labels.get(k, {})
        if a.kind in lab:
            rows.append({**f, "y": lab[a.kind], "truth_error": lab.get("truth")})
    a.out.mkdir(parents=True, exist_ok=True)
    res: dict = {"primary_label": a.kind, "n_calls": len(rows), "flip_rate": None, "per_genome": {}, "pooled": {}}
    if not rows:
        (a.out / "results.json").write_text(json.dumps(res, indent=2))
        raise SystemExit("no labelled calls: check the call and compare jobs")
    y = np.array([r["y"] for r in rows])
    res["flip_rate"] = round(float(y.mean()), 4)
    # Descriptive: are flips enriched among calls that are wrong against GIAB?
    te = [(r["y"], r["truth_error"]) for r in rows if r["truth_error"] is not None]
    if te:
        fl = [t for f, t in te if f == 1]
        st = [t for f, t in te if f == 0]
        res["truth_error_rate"] = {
            "flipped": round(sum(fl) / len(fl), 4) if fl else None,
            "stable": round(sum(st) / len(st), 4) if st else None,
            "n_flipped": len(fl),
            "n_stable": len(st),
        }
    X = matrix(rows, FEATURES)
    Xc = matrix(rows, CONTEXT)
    qual = np.array([-(float(r["qual"]) if r["qual"] else 0.0) for r in rows])
    gq = np.array([-(float(r["gq"]) if r["gq"] else 0.0) for r in rows])
    genomes = np.array([r["sample"] for r in rows])
    scores = defaultdict(lambda: np.full(len(rows), np.nan))
    uniq = sorted(set(genomes))
    for g in uniq if len(uniq) > 1 else []:
        tr, te_ = genomes != g, genomes == g
        if len(set(y[tr])) < 2:
            continue
        m = HistGradientBoostingClassifier(max_iter=300, learning_rate=0.05, random_state=SEED).fit(X[tr], y[tr])
        scores["stablecall"][te_] = m.predict_proba(X[te_])[:, 1]
        ctx = make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000))
        ctx.fit(np.nan_to_num(Xc[tr]), y[tr])
        scores["context_only"][te_] = ctx.predict_proba(np.nan_to_num(Xc[te_]))[:, 1]
    scores["qual"] = qual
    scores["gq"] = gq
    for name, s in scores.items():
        ok = ~np.isnan(s)
        res["pooled"][name] = metrics(y[ok], s[ok])
        for g in uniq:
            sel = ok & (genomes == g)
            res["per_genome"].setdefault(g, {})[name] = metrics(y[sel], s[sel])
    if len(uniq) == 1:
        res["note"] = "single genome: no held-out evaluation; baselines only"
    (a.out / "results.json").write_text(json.dumps(res, indent=2, sort_keys=True) + "\n")
    print(json.dumps({k: res[k] for k in ("n_calls", "flip_rate", "pooled")}, indent=1))
    if not math.isnan(float(res["flip_rate"])):
        final = HistGradientBoostingClassifier(max_iter=300, learning_rate=0.05, random_state=SEED).fit(X, y)
        import joblib

        joblib.dump({"model": final, "features": FEATURES, "label": a.kind}, a.out / "stablecall_model.joblib")


if __name__ == "__main__":
    main()
