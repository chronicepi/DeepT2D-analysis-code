import json
import os

import numpy as np
import pandas as pd
import torch
from lifelines.utils import concordance_index

from bench_02_neural import MODELS, PREDICTORS, apply_preprocess, predict

here = os.path.dirname(os.path.abspath(__file__))
res = os.path.join((os.environ.get("T2D9_OUTPUT_DIR") or os.path.join(here, "..", "results")))
zoo = os.path.join(res, "06_model_zoo", os.environ.get("T2D9_ZOO_MODEL", "deepsurv"))   # 修订版：deepsurv_england
out = os.path.join(res, "20_interpretation")
os.makedirs(out, exist_ok=True)
torch.set_num_threads(8)

cfg_all = json.load(open(os.path.join(zoo, "final_config.json")))
cfg, pp = cfg_all["config"], cfg_all["preprocess"]
models = []
for f in sorted(os.listdir(zoo)):
    if f.startswith("state_seed"):
        m = MODELS[cfg["model"]](len(PREDICTORS), **cfg)
        m.load_state_dict(torch.load(os.path.join(zoo, f)))
        m.eval()
        models.append(m)


def score(df):
    X = apply_preprocess(df, pp)
    return np.mean([predict(m, X) for m in models], axis=0)


ukb = pd.read_csv(os.path.join(res, "06_model_zoo", "predictor_csv", "UKB.csv"), dtype={"id": str})
rng = np.random.default_rng(2026)
sub = ukb.iloc[rng.choice(len(ukb), 50000, replace=False)].reset_index(drop=True)
base_c = concordance_index(sub.time, -score(sub), sub.event)

rows = []
for v in PREDICTORS:
    for r in range(5):
        d = sub.copy()
        d[v] = rng.permutation(d[v].values)
        rows.append(dict(Variable=v, Repeat=r, C_drop=base_c - concordance_index(d.time, -score(d), d.event)))
pi = pd.DataFrame(rows).groupby("Variable").C_drop.agg(["mean", "std"]).reset_index().sort_values("mean", ascending=False)
pi["Baseline_C"] = base_c
pi.to_csv(os.path.join(out, "permutation_importance_UKB.csv"), index=False)
print(pi)


def ale_1d(df, v, bins=20):
    edges = np.unique(np.quantile(df[v], np.linspace(0, 1, bins + 1)))
    idx = np.clip(np.searchsorted(edges, df[v], side="right") - 1, 0, len(edges) - 2)
    eff = []
    for k in range(len(edges) - 1):
        d = df[idx == k]
        if len(d) == 0:
            eff.append(0.0)
            continue
        lo, hi = d.copy(), d.copy()
        lo[v], hi[v] = edges[k], edges[k + 1]
        eff.append(float(np.mean(score(hi) - score(lo))))
    acc = np.concatenate([[0], np.cumsum(eff)])
    counts = np.bincount(idx, minlength=len(edges) - 1)
    centre = np.sum((acc[:-1] + acc[1:]) / 2 * counts) / counts.sum()
    return pd.DataFrame({"Variable": v, "Value": edges, "ALE_log_hazard": acc - centre})


cont = [v for v in PREDICTORS if v != "sex_numeric"]
ale = pd.concat([ale_1d(sub, v) for v in cont])
ale.to_csv(os.path.join(out, "ALE_1d_UKB.csv"), index=False)


def ale_2d(df, v1, v2, bins=10):
    e1 = np.unique(np.quantile(df[v1], np.linspace(0, 1, bins + 1)))
    e2 = np.unique(np.quantile(df[v2], np.linspace(0, 1, bins + 1)))
    i1 = np.clip(np.searchsorted(e1, df[v1], side="right") - 1, 0, len(e1) - 2)
    i2 = np.clip(np.searchsorted(e2, df[v2], side="right") - 1, 0, len(e2) - 2)
    rows = []
    for a in range(len(e1) - 1):
        for b in range(len(e2) - 1):
            d = df[(i1 == a) & (i2 == b)]
            if len(d) < 20:
                continue
            f = {}
            for x, y in [(0, 0), (1, 0), (0, 1), (1, 1)]:
                dd = d.copy()
                dd[v1], dd[v2] = e1[a + x], e2[b + y]
                f[(x, y)] = score(dd)
            inter = np.mean(f[(1, 1)] - f[(1, 0)] - f[(0, 1)] + f[(0, 0)])
            rows.append(dict(Var1=v1, Var2=v2, Bin1=a, Bin2=b, Lo1=e1[a], Hi1=e1[a + 1], Lo2=e2[b], Hi2=e2[b + 1],
                             N=len(d), Second_order_effect=inter))
    return pd.DataFrame(rows)


ale2 = pd.concat([ale_2d(sub, "glycated_haemoglobin", "BMI"), ale_2d(sub, "glycated_haemoglobin", "glucose")])
ale2.to_csv(os.path.join(out, "ALE_2d_UKB.csv"), index=False)
print("done")
