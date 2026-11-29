import argparse
import json
import os
import time

import numpy as np
import pandas as pd
from hazardous import SurvivalBoost
from lifelines.utils import concordance_index

PREDICTORS = ["age", "sex_numeric", "glycated_haemoglobin", "glucose", "hdl_cholesterol",
              "triglycerides", "wbc", "BMI", "waist"]


def cif5(model, X):
    return model.predict_cumulative_incidence(X, times=[5.0])[:, 1, 0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bench-dir", default=os.path.join((os.environ.get("T2D9_OUTPUT_DIR") or os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")), "model_benchmark"))
    ap.add_argument("--tune-n", type=int, default=80000)
    args = ap.parse_args()
    d = pd.read_csv(os.path.join(args.bench_dir, "ukb_benchmark_data.csv"), dtype={"id": str})
    A, B, BT = d[d.split == "A"], d[d.split == "B"], d[d.split != "A"]
    yA = pd.DataFrame({"event": A.event.astype(int).values, "duration": A.time.values})
    rng = np.random.default_rng(2026)
    sub = rng.choice(len(A), size=min(args.tune_n, len(A)), replace=False)

    configs = [
        dict(n_iter=100, learning_rate=0.05, max_leaf_nodes=15, min_samples_leaf=200),
        dict(n_iter=200, learning_rate=0.05, max_leaf_nodes=31, min_samples_leaf=100),
        dict(n_iter=300, learning_rate=0.03, max_leaf_nodes=7, min_samples_leaf=500),
    ]
    rows = []
    for k, cfg in enumerate(configs):
        t0 = time.time()
        m = SurvivalBoost(**cfg, time_horizon=None, show_progressbar=False, random_state=2026)
        m.fit(A[PREDICTORS].iloc[sub], yA.iloc[sub])
        c = concordance_index(B.time, -cif5(m, B[PREDICTORS]), B.event)
        rows.append(dict(cfg, config=k, B_cindex=c, seconds=round(time.time() - t0)))
        print(f"[survivalboost] config {k}: B C={c:.4f} {time.time() - t0:.0f}s {cfg}", flush=True)
    best = max(rows, key=lambda r: r["B_cindex"])
    cfg = {k: best[k] for k in configs[0]}
    print(f"[survivalboost] best config: {cfg}  B C(tune subset)={best['B_cindex']:.4f}", flush=True)

    t0 = time.time()
    m = SurvivalBoost(**cfg, show_progressbar=False, random_state=2026).fit(A[PREDICTORS], yA)
    score = cif5(m, BT[PREDICTORS])
    isB = (BT.split == "B").values
    c = concordance_index(BT.time.values[isB], -score[isB], BT.event.values[isB])
    print(f"[survivalboost] full-A refit {time.time() - t0:.0f}s  B C={c:.4f}", flush=True)
    out_dir = os.path.join(args.bench_dir, "neural_models", "survivalboost")
    os.makedirs(out_dir, exist_ok=True)
    pd.DataFrame(rows).to_csv(os.path.join(out_dir, "hyperparameter_search.csv"), index=False)
    with open(os.path.join(out_dir, "best_config.json"), "w") as f:
        json.dump(cfg, f, indent=2)
    pd.DataFrame({"id": BT.id, "split": BT.split, "score": score}).to_csv(
        os.path.join(args.bench_dir, "scores", "survivalboost.csv"), index=False)


if __name__ == "__main__":
    main()
