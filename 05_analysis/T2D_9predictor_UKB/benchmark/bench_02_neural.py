import argparse
import json
import os
import time

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
from lifelines.utils import concordance_index

PREDICTORS = ["age", "sex_numeric", "glycated_haemoglobin", "glucose", "hdl_cholesterol",
              "triglycerides", "wbc", "BMI", "waist"]
CONTINUOUS = [p for p in PREDICTORS if p != "sex_numeric"]


def load(bench_dir):
    d = pd.read_csv(os.path.join(bench_dir, "ukb_benchmark_data.csv"), dtype={"id": str})
    return d[d.split == "A"].reset_index(drop=True), d[d.split == "B"].reset_index(drop=True), d[d.split != "A"].reset_index(drop=True)


def fit_preprocess(A):
    p = {}
    for v in CONTINUOUS:
        lo, hi = np.quantile(A[v], [0.005, 0.995])
        x = A[v].clip(lo, hi)
        p[v] = dict(lo=float(lo), hi=float(hi), mean=float(x.mean()), sd=float(x.std()))
    return p


def apply_preprocess(d, p):
    X = np.zeros((len(d), len(PREDICTORS)), dtype=np.float32)
    for j, v in enumerate(PREDICTORS):
        if v in p:
            X[:, j] = ((d[v].clip(p[v]["lo"], p[v]["hi"]) - p[v]["mean"]) / p[v]["sd"]).values
        else:
            X[:, j] = d[v].values - 0.5
    return torch.tensor(X)


def cox_loss(eta, time_, event):
    order = torch.argsort(time_, descending=True)
    eta, event = eta[order], event[order]
    log_risk = torch.logcumsumexp(eta, dim=0)
    n_ev = event.sum()
    if n_ev == 0:
        return eta.sum() * 0.0
    return -((eta - log_risk) * event).sum() / n_ev


def mlp(n_in, n_out, hidden, layers, dropout, act):
    Act = {"relu": nn.ReLU, "selu": nn.SELU, "elu": nn.ELU}[act]
    mods, d = [], n_in
    for _ in range(layers):
        mods += [nn.Linear(d, hidden), nn.BatchNorm1d(hidden), Act(), nn.Dropout(dropout)]
        d = hidden
    mods.append(nn.Linear(d, n_out))
    return nn.Sequential(*mods)


class DeepSurv(nn.Module):
    def __init__(self, n_in, hidden, layers, dropout, act, **_):
        super().__init__()
        self.net = mlp(n_in, 1, hidden, layers, dropout, act)

    def forward(self, x):
        return self.net(x).squeeze(1), None

    def penalty(self, x, eta, extra):
        return eta.sum() * 0.0


class CoxSE(nn.Module):
    def __init__(self, n_in, hidden, layers, dropout, act, lam_stab=0.1, lam_l1=1e-3, **_):
        super().__init__()
        self.theta = mlp(n_in, n_in, hidden, layers, dropout, act)
        self.lam_stab, self.lam_l1 = lam_stab, lam_l1

    def forward(self, x):
        th = self.theta(x)
        return (th * x).sum(1), th

    def penalty(self, x, eta, th):
        pen = self.lam_l1 * th.abs().mean()
        if self.lam_stab > 0:
            g = torch.autograd.grad(eta.sum(), x, create_graph=True)[0]
            pen = pen + self.lam_stab * ((g - th) ** 2).sum(1).mean()
        return pen


MODELS = {"deepsurv": DeepSurv, "coxse": CoxSE}


def c_index(time_, event, score):
    return concordance_index(time_, -score, event)


@torch.no_grad()
def predict(model, X, bs=65536):
    model.eval()
    return np.concatenate([model(X[i:i + bs])[0].numpy() for i in range(0, len(X), bs)])


def train_one(cfg, XA, tA, eA, XB, tB, eB, seed, max_epochs=200, patience=15, log=None):
    torch.manual_seed(seed)
    np.random.seed(seed)
    model = MODELS[cfg["model"]](XA.shape[1], **cfg)
    opt = torch.optim.AdamW(model.parameters(), lr=cfg["lr"], weight_decay=cfg["weight_decay"])
    n = len(XA)
    best_c, best_state, best_ep, bad = -1.0, None, 0, 0
    for ep in range(max_epochs):
        model.train()
        perm = torch.randperm(n)
        for i in range(0, n, cfg["batch_size"]):
            idx = perm[i:i + cfg["batch_size"]]
            x = XA[idx].clone().requires_grad_(cfg["model"] == "coxse")
            eta, extra = model(x)
            loss = cox_loss(eta, tA[idx], eA[idx]) + model.penalty(x, eta, extra)
            opt.zero_grad()
            loss.backward()
            opt.step()
        c = c_index(tB.numpy(), eB.numpy(), predict(model, XB))
        if c > best_c + 1e-5:
            best_c, best_ep, bad = c, ep + 1, 0
            best_state = {k: v.detach().clone() for k, v in model.state_dict().items()}
        else:
            bad += 1
            if bad >= patience:
                break
    model.load_state_dict(best_state)
    return model, best_c, best_ep


def sample_configs(model, n, rng):
    cfgs = []
    for _ in range(n):
        cfg = dict(
            model=model,
            hidden=int(rng.choice([32, 64, 128, 256])),
            layers=int(rng.choice([1, 2, 3])),
            dropout=float(rng.choice([0.0, 0.1, 0.2, 0.3])),
            act=str(rng.choice(["relu", "selu", "elu"])),
            lr=float(rng.choice([3e-4, 1e-3, 3e-3])),
            weight_decay=float(rng.choice([1e-5, 1e-4, 1e-3])),
            batch_size=int(rng.choice([2048, 4096, 8192])),
        )
        if model == "coxse":
            cfg["lam_stab"] = float(rng.choice([0.0, 0.01, 0.1, 1.0]))
            cfg["lam_l1"] = float(rng.choice([0.0, 1e-4, 1e-3, 1e-2]))
        cfgs.append(cfg)
    return cfgs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", required=True, choices=list(MODELS))
    ap.add_argument("--bench-dir", default=os.path.join((os.environ.get("T2D9_OUTPUT_DIR") or os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")), "model_benchmark"))
    ap.add_argument("--n-configs", type=int, default=12)
    ap.add_argument("--seeds", type=int, default=5)
    ap.add_argument("--threads", type=int, default=8)
    args = ap.parse_args()
    torch.set_num_threads(args.threads)
    out_dir = os.path.join(args.bench_dir, "scores")
    model_dir = os.path.join(args.bench_dir, "neural_models", args.model)
    os.makedirs(model_dir, exist_ok=True)

    A, B, BT = load(args.bench_dir)
    pp = fit_preprocess(A)
    XA, XB, XBT = apply_preprocess(A, pp), apply_preprocess(B, pp), apply_preprocess(BT, pp)
    tA, eA = torch.tensor(A.time.values, dtype=torch.float32), torch.tensor(A.event.values, dtype=torch.float32)
    tB, eB = torch.tensor(B.time.values, dtype=torch.float32), torch.tensor(B.event.values, dtype=torch.float32)

    rng = np.random.default_rng(2026)
    search = []
    for k, cfg in enumerate(sample_configs(args.model, args.n_configs, rng)):
        t0 = time.time()
        _, c, ep = train_one(cfg, XA, tA, eA, XB, tB, eB, seed=1000 + k)
        search.append(dict(cfg, config=k, B_cindex=c, best_epoch=ep, seconds=round(time.time() - t0, 1)))
        print(f"[{args.model}] config {k}: B C={c:.4f} epoch={ep} {time.time() - t0:.0f}s  {cfg}", flush=True)
    pd.DataFrame(search).to_csv(os.path.join(model_dir, "hyperparameter_search.csv"), index=False)

    best = max(search, key=lambda r: r["B_cindex"])
    cfg = {k: best[k] for k in sample_configs(args.model, 1, rng)[0].keys()}
    print(f"[{args.model}] best config: {cfg}  B C={best['B_cindex']:.4f}", flush=True)

    preds, seed_rows = [], []
    for s in range(args.seeds):
        m, c, ep = train_one(cfg, XA, tA, eA, XB, tB, eB, seed=5000 + s)
        preds.append(predict(m, XBT))
        seed_rows.append(dict(seed=5000 + s, B_cindex=c, best_epoch=ep))
        torch.save(m.state_dict(), os.path.join(model_dir, f"state_seed{5000 + s}.pt"))
        print(f"[{args.model}] seed {s}: B C={c:.4f} epoch={ep}", flush=True)
    score = np.mean(preds, axis=0)
    pd.DataFrame({"id": BT.id, "split": BT.split, "score": score}).to_csv(os.path.join(out_dir, f"{args.model}.csv"), index=False)
    pd.DataFrame(seed_rows).to_csv(os.path.join(model_dir, "seed_runs.csv"), index=False)
    with open(os.path.join(model_dir, "config_and_preprocess.json"), "w") as f:
        json.dump(dict(config=cfg, preprocess=pp, predictors=PREDICTORS), f, indent=2)
    isB = (BT.split == "B").values
    print(f"[{args.model}] seed-averaged B C={c_index(BT.time.values[isB], BT.event.values[isB], score[isB]):.4f}", flush=True)


if __name__ == "__main__":
    main()
