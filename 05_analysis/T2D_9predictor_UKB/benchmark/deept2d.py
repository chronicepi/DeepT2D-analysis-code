import argparse
import glob
import json
import os
import time

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F
from lifelines.utils import concordance_index

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join((os.environ.get("T2D9_OUTPUT_DIR") or os.path.join(HERE, "..", "results")))
OUT = os.path.join(RES, "32_DeepT2D")
PREDICTORS = ["age", "sex_numeric", "glycated_haemoglobin", "glucose", "hdl_cholesterol",
              "triglycerides", "wbc", "BMI", "waist"]
CONTINUOUS = [p for p in PREDICTORS if p != "sex_numeric"]
DIRECTION = {"age": 1, "glycated_haemoglobin": 1, "glucose": 1, "triglycerides": 1, "BMI": 1, "waist": 1,
             "hdl_cholesterol": -1, "wbc": 0}
# 增强强度 1 单位对应的标准化尺度噪声 / 偏移（强度 a 时乘以 a）
AUG_NOISE = {"glucose": 0.15, "glycated_haemoglobin": 0.08, "BMI": 0.03, "waist": 0.03, "triglycerides": 0.05}
AUG_SHIFT = {"glucose": 0.10, "glycated_haemoglobin": 0.05}
IDX = {v: i for i, v in enumerate(PREDICTORS)}


# ---------------- 数据 ----------------
def fit_preprocess(d):
    p = {}
    for v in CONTINUOUS:
        lo, hi = np.quantile(d[v], [0.005, 0.995])
        x = d[v].clip(lo, hi)
        p[v] = dict(lo=float(lo), hi=float(hi), mean=float(x.mean()), sd=float(x.std()))
    return p


def apply_preprocess(d, p):
    X = np.zeros((len(d), len(PREDICTORS)), dtype=np.float32)
    for j, v in enumerate(PREDICTORS):
        X[:, j] = ((d[v].clip(p[v]["lo"], p[v]["hi"]) - p[v]["mean"]) / p[v]["sd"]).values if v in p else d[v].values - 0.5
    return torch.tensor(X)


def tt(d):
    return torch.tensor(d.time.values, dtype=torch.float32), torch.tensor(d.event.values, dtype=torch.float32)


def cox_loss(eta, time_, event):
    order = torch.argsort(time_, descending=True)
    eta, event = eta[order], event[order]
    n_ev = event.sum()
    if n_ev == 0:
        return eta.sum() * 0.0
    return -((eta - torch.logcumsumexp(eta, 0)) * event).sum() / n_ev


def c_index(t, e, s):
    return concordance_index(t, -s, e)


# ---------------- 网络 ----------------
class Mono1D(nn.Module):
    def __init__(self, k, sign):
        super().__init__()
        self.sign = sign
        self.a = nn.Parameter(torch.randn(k) * 0.1 - 1.0)
        self.w = nn.Parameter(torch.randn(k) * 0.1)
        self.b = nn.Parameter(torch.linspace(-2.5, 2.5, k))
        self.c = nn.Parameter(torch.tensor(-1.0))

    def forward(self, x):
        h = (F.softplus(self.a) * torch.tanh(F.softplus(self.w) * x[:, None] + self.b)).sum(1) + F.softplus(self.c) * x
        return self.sign * h


class Free1D(nn.Module):
    def __init__(self, k):
        super().__init__()
        self.net = nn.Sequential(nn.Linear(1, k), nn.ELU(), nn.Linear(k, k), nn.ELU(), nn.Linear(k, 1))

    def forward(self, x):
        return self.net(x[:, None]).squeeze(1)


class DeepT2D(nn.Module):
    def __init__(self, k=16, inter_hidden=32, inter_dropout=0.1, lam_g=1e-2, lam_m=1.0, monotone=True, interaction=True, **_):
        super().__init__()
        self.shape = nn.ModuleDict({v: (Mono1D(k, DIRECTION[v]) if monotone and DIRECTION[v] != 0 else Free1D(k)) for v in CONTINUOUS})
        self.beta_sex = nn.Parameter(torch.zeros(1))
        self.interaction = interaction
        self.lam_g, self.lam_m, self.monotone = lam_g, lam_m, monotone
        if interaction:
            self.g = nn.Sequential(nn.Linear(len(PREDICTORS), inter_hidden), nn.ELU(), nn.Dropout(inter_dropout),
                                   nn.Linear(inter_hidden, inter_hidden), nn.ELU(), nn.Linear(inter_hidden, 1))

    def components(self, x):
        comps = [self.shape[v](x[:, IDX[v]]) for v in CONTINUOUS]
        comps.append(self.beta_sex * x[:, IDX["sex_numeric"]])
        g = self.g(x).squeeze(1) if self.interaction else torch.zeros(len(x))
        return torch.stack(comps, 1), g

    def forward(self, x):
        c, g = self.components(x)
        return c.sum(1) + g, g

    def penalty(self, x, eta, g):
        pen = self.lam_g * g.var() if self.interaction else eta.sum() * 0.0
        if self.interaction and self.monotone and self.lam_m > 0:
            for v, s in DIRECTION.items():
                if s == 0:
                    continue
                x2 = x.clone(); x2[:, IDX[v]] += 0.1
                d = self(x2)[0] - eta
                pen = pen + self.lam_m * F.relu(-s * d).mean()
        return pen


def augment(x, level, gen):
    if level <= 0:
        return x
    x = x.clone()
    n = len(x)
    for v, sd in AUG_NOISE.items():
        x[:, IDX[v]] += torch.randn(n, generator=gen) * sd * level
    for v, sd in AUG_SHIFT.items():
        x[:, IDX[v]] += torch.randn(1, generator=gen) * sd * level
    return x


@torch.no_grad()
def predict(model, X, bs=65536, comps=False):
    model.eval()
    if not comps:
        return np.concatenate([model(X[i:i + bs])[0].numpy() for i in range(0, len(X), bs)])
    cs, gs = [], []
    for i in range(0, len(X), bs):
        c, g = model.components(X[i:i + bs]); cs.append(c.numpy()); gs.append(g.numpy())
    return np.concatenate(cs), np.concatenate(gs)


def train(cfg, X, t, e, Xv=None, tv=None, ev=None, seed=0, epochs=None, max_epochs=150, patience=12):
    """有验证集时按验证 C-index 早停；否则训练固定轮数"""
    torch.manual_seed(seed); np.random.seed(seed)
    gen = torch.Generator().manual_seed(seed)
    model = DeepT2D(**cfg)
    opt = torch.optim.AdamW(model.parameters(), lr=cfg["lr"], weight_decay=cfg["weight_decay"])
    n, best, best_state, best_ep, bad = len(X), -1.0, None, 0, 0
    for ep in range(epochs or max_epochs):
        model.train()
        perm = torch.randperm(n, generator=gen)
        for i in range(0, n, cfg["batch_size"]):
            idx = perm[i:i + cfg["batch_size"]]
            x = augment(X[idx], cfg.get("aug", 0.0), gen)
            eta, g = model(x)
            loss = cox_loss(eta, t[idx], e[idx]) + model.penalty(x, eta, g)
            opt.zero_grad(); loss.backward(); opt.step()
        if Xv is not None and epochs is None:
            c = c_index(tv.numpy(), ev.numpy(), predict(model, Xv))
            if c > best + 1e-5:
                best, best_ep, bad = c, ep + 1, 0
                best_state = {k: v.detach().clone() for k, v in model.state_dict().items()}
            else:
                bad += 1
                if bad >= patience:
                    break
    if best_state is not None:
        model.load_state_dict(best_state)
    return model, best, best_ep


def inner_split(d, frac, seed):
    rng = np.random.default_rng(seed)
    val = np.zeros(len(d), bool)
    for ev in (0, 1):
        idx = np.where(d.event.values == ev)[0]
        val[rng.choice(idx, int(round(frac * len(idx))), replace=False)] = True
    return d[~val].reset_index(drop=True), d[val].reset_index(drop=True)


def load_dev():
    return pd.read_csv(os.path.join(OUT, "ukb_dev_data.csv"), dtype={"id": str})


# ---------------- 子命令 ----------------
def cmd_tune(args):
    d = load_dev(); tr = d[d.tier1 == "train"].reset_index(drop=True)
    a, v = inner_split(tr, 0.2, 11)
    pp = fit_preprocess(a); Xa, Xv = apply_preprocess(a, pp), apply_preprocess(v, pp)
    (ta, ea), (tv, ev) = tt(a), tt(v)
    rng = np.random.default_rng(2026)
    rows = []
    for k in range(args.n_configs):
        cfg = dict(k=int(rng.choice([8, 16, 32])), inter_hidden=int(rng.choice([16, 32, 64])),
                   inter_dropout=float(rng.choice([0.0, 0.1, 0.2])), lam_g=float(rng.choice([1e-3, 1e-2, 1e-1])),
                   lam_m=float(rng.choice([0.3, 1.0, 3.0])), lr=float(rng.choice([1e-3, 3e-3, 1e-2])),
                   weight_decay=float(rng.choice([1e-5, 1e-4, 1e-3])), batch_size=int(rng.choice([4096, 8192])), aug=0.0)
        t0 = time.time()
        _, c, ep = train(cfg, Xa, ta, ea, Xv, tv, ev, seed=100 + k)
        rows.append(dict(cfg, config=k, val_C=c, best_epoch=ep, seconds=round(time.time() - t0)))
        print(f"[tune] config {k}: C={c:.4f} ep={ep} {time.time() - t0:.0f}s {cfg}", flush=True)
        pd.DataFrame(rows).to_csv(os.path.join(OUT, "tune_structure.csv"), index=False)
    best = max(rows, key=lambda r: r["val_C"])
    cfg = {kk: best[kk] for kk in ["k", "inter_hidden", "inter_dropout", "lam_g", "lam_m", "lr", "weight_decay", "batch_size"]}
    # 增强强度：预设规则——取验证 C 不低于无增强 0.002 以内的最大强度（3 个种子平均）
    aug_rows = []
    for lvl in [0.0, 1.0, 2.0, 3.0]:
        cs = [train(dict(cfg, aug=lvl), Xa, ta, ea, Xv, tv, ev, seed=300 + s)[1] for s in range(3)]
        aug_rows.append(dict(aug=lvl, val_C=float(np.mean(cs)), sd=float(np.std(cs))))
        print(f"[tune] aug {lvl}: C={np.mean(cs):.4f}", flush=True)
    ag = pd.DataFrame(aug_rows); ag.to_csv(os.path.join(OUT, "tune_augmentation.csv"), index=False)
    c0 = ag.val_C[ag.aug == 0].iloc[0]
    cfg["aug"] = float(ag[ag.val_C >= c0 - 0.002].aug.max())
    json.dump(cfg, open(os.path.join(OUT, "deept2d_config.json"), "w"), indent=2)
    print("[tune] selected", cfg, flush=True)


def fit_seeds(cfg, tr, n_seeds, seed0, val_frac=0.1):
    """训练集内再留 10% 早停；返回模型列表、预处理与最佳轮数"""
    a, v = inner_split(tr, val_frac, seed0)
    pp = fit_preprocess(a)
    Xa, Xv = apply_preprocess(a, pp), apply_preprocess(v, pp)
    (ta, ea), (tv, ev) = tt(a), tt(v)
    ms, eps = [], []
    for s in range(n_seeds):
        m, c, ep = train(cfg, Xa, ta, ea, Xv, tv, ev, seed=seed0 + s)
        ms.append(m); eps.append(ep)
    return ms, pp, eps


def fit_deepsurv_seeds(tr, n_seeds, seed0):
    import sys
    sys.path.insert(0, HERE)
    from bench_02_neural import MODELS, train_one
    cfg = json.load(open(os.path.join(RES, "model_benchmark", "neural_models", "deepsurv", "config_and_preprocess.json")))["config"]
    a, v = inner_split(tr, 0.1, seed0)
    pp = fit_preprocess(a)
    Xa, Xv = apply_preprocess(a, pp), apply_preprocess(v, pp)
    (ta, ea), (tv, ev) = tt(a), tt(v)
    return [train_one(cfg, Xa, ta, ea, Xv, tv, ev, seed=seed0 + s)[0] for s in range(n_seeds)], pp


def ens_predict(models, X):
    return np.mean([predict(m, X) for m in models], 0)


def cmd_tier1(args):
    d = load_dev(); tr = d[d.tier1 == "train"].reset_index(drop=True); te = d[d.tier1 == "test"].reset_index(drop=True)
    cfg = json.load(open(os.path.join(OUT, "deept2d_config.json")))
    rows, scores = [], {"id": te.id}
    variants = {"DeepT2D": cfg, "No monotone constraints": dict(cfg, monotone=False),
                "No measurement-shift augmentation": dict(cfg, aug=0.0), "No interaction subnetwork": dict(cfg, interaction=False)}
    for name, c in variants.items():
        ns = args.seeds if name == "DeepT2D" else 3
        t0 = time.time()
        ms, pp, eps = fit_seeds(c, tr, ns, 500)
        s = ens_predict(ms, apply_preprocess(te, pp)); scores[name] = s
        rows.append(dict(variant=name, seeds=ns, test_C=c_index(te.time.values, te.event.values, s), median_epoch=float(np.median(eps)),
                         seconds=round(time.time() - t0)))
        print(f"[tier1] {name}: C={rows[-1]['test_C']:.4f} ({time.time() - t0:.0f}s)", flush=True)
        if name == "DeepT2D":
            json.dump(dict(cfg=cfg, epochs=[int(x) for x in eps]), open(os.path.join(OUT, "tier1_epochs.json"), "w"))
    ms, pp = fit_deepsurv_seeds(tr, args.seeds, 500)
    s = ens_predict(ms, apply_preprocess(te, pp)); scores["DeepSurv (reference)"] = s
    rows.append(dict(variant="DeepSurv (reference)", seeds=args.seeds, test_C=c_index(te.time.values, te.event.values, s)))
    print(f"[tier1] DeepSurv: C={rows[-1]['test_C']:.4f}", flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "tier1_ablation.csv"), index=False)
    pd.DataFrame(scores).to_csv(os.path.join(OUT, "tier1_test_scores.csv"), index=False)


def cmd_splits(args):
    d = load_dev()
    cfg = json.load(open(os.path.join(OUT, "deept2d_config.json"))) if args.arch == "deept2d" else None
    sp_cols = ["tier1"] + [c for c in d.columns if c.startswith("rand")] + [f"centre{g}" for g in range(1, 6)]
    os.makedirs(os.path.join(OUT, "split_scores"), exist_ok=True)
    for k, sp in enumerate(sp_cols):
        f = os.path.join(OUT, "split_scores", f"{sp}.csv")
        if os.path.exists(f):
            continue
        tr = d[d[sp] == "train"].reset_index(drop=True); te = d[d[sp] == "test"].reset_index(drop=True)
        t0 = time.time()
        if args.arch == "deepsurv":
            ms, pp = fit_deepsurv_seeds(tr, args.seeds, 1000 + 10 * k)
            Xtr, Xte = apply_preprocess(tr, pp), apply_preprocess(te, pp)
            out = [pd.DataFrame({"id": dd.id.values, "part": part, "score": ens_predict(ms, X)})
                   for part, dd, X in [("train", tr, Xtr), ("test", te, Xte)]]
            pd.concat(out).to_csv(f, index=False)
            print(f"[splits] {sp}: test C={c_index(te.time.values, te.event.values, out[1].score.values):.4f} ({time.time() - t0:.0f}s)", flush=True)
            continue
        ms, pp, _ = fit_seeds(cfg, tr, args.seeds, 1000 + 10 * k)
        Xtr, Xte = apply_preprocess(tr, pp), apply_preprocess(te, pp)
        out = []
        for part, dd, X in [("train", tr, Xtr), ("test", te, Xte)]:
            cs = [predict(m, X, comps=True) for m in ms]
            comp = np.mean([c[0] for c in cs], 0); g = np.mean([c[1] for c in cs], 0)
            o = pd.DataFrame(comp, columns=[f"f_{v}" for v in CONTINUOUS] + ["f_sex"]); o["g"] = g
            o["score"] = comp.sum(1) + g; o.insert(0, "id", dd.id.values); o.insert(1, "part", part)
            out.append(o)
        pd.concat(out).to_csv(f, index=False)
        print(f"[splits] {sp}: test C={c_index(te.time.values, te.event.values, out[1].score.values):.4f} ({time.time() - t0:.0f}s)", flush=True)


def cmd_final(args):
    d = load_dev()
    cfg = json.load(open(os.path.join(OUT, "deept2d_config.json")))
    epochs = int(np.median(json.load(open(os.path.join(OUT, "tier1_epochs.json")))["epochs"]))
    fdir = os.path.join(OUT, "final"); os.makedirs(fdir, exist_ok=True)
    pp = fit_preprocess(d); X = apply_preprocess(d, pp); t, e = tt(d)
    for s in range(args.seeds):
        m, _, _ = train(cfg, X, t, e, seed=9000 + s, epochs=epochs)
        torch.save(m.state_dict(), os.path.join(fdir, f"state_seed{9000 + s}.pt"))
        print(f"[final] seed {s} done ({epochs} epochs)", flush=True)
    json.dump(dict(config=cfg, epochs=epochs, seeds=args.seeds, preprocess=pp, predictors=PREDICTORS),
              open(os.path.join(fdir, "final_config.json"), "w"), indent=2)


def load_final():
    fdir = os.path.join(OUT, "final")
    meta = json.load(open(os.path.join(fdir, "final_config.json")))
    ms = []
    for f in sorted(glob.glob(os.path.join(fdir, "state_seed*.pt"))):
        m = DeepT2D(**meta["config"]); m.load_state_dict(torch.load(f)); m.eval(); ms.append(m)
    return ms, meta["preprocess"]


def cmd_score(args):
    ms, pp = load_final()
    os.makedirs(args.out_dir, exist_ok=True)
    for f in sorted(glob.glob(os.path.join(args.in_dir, "*.csv"))):
        dd = pd.read_csv(f, dtype={"id": str})
        cs = [predict(m, apply_preprocess(dd, pp), comps=True) for m in ms]
        comp = np.mean([c[0] for c in cs], 0); g = np.mean([c[1] for c in cs], 0)
        o = pd.DataFrame(comp, columns=[f"f_{v}" for v in CONTINUOUS] + ["f_sex"]); o["g"] = g
        o["score"] = comp.sum(1) + g; o.insert(0, "id", dd.id.values)
        name = os.path.basename(f)[:-4]
        o.to_csv(os.path.join(args.out_dir, f"{name}_scores.csv"), index=False)
        print(f"[score] {name}: n={len(dd)}", flush=True)


def cmd_shapes(args):
    ms, pp = load_final()
    rows = []
    for v in CONTINUOUS:
        grid = np.linspace(pp[v]["lo"], pp[v]["hi"], 200)
        z = torch.tensor((grid - pp[v]["mean"]) / pp[v]["sd"], dtype=torch.float32)
        with torch.no_grad():
            f = np.mean([m.shape[v](z).numpy() for m in ms], 0)
        f = f - np.interp(np.median(grid), grid, f)
        rows += [dict(variable=v, value=float(a), effect=float(b)) for a, b in zip(grid, f)]
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "deept2d_shape_functions.csv"), index=False)
    d = load_dev(); X = apply_preprocess(d, pp)
    cs = [predict(m, X, comps=True) for m in ms]
    comp = np.mean([c[0] for c in cs], 0); g = np.mean([c[1] for c in cs], 0)
    eta = comp.sum(1) + g
    share = pd.DataFrame({"component": [f"f_{v}" for v in CONTINUOUS] + ["f_sex", "g (interaction)"],
                          "variance": list(comp.var(0)) + [g.var()]})
    share["share_of_total_variance"] = share.variance / eta.var()
    share.to_csv(os.path.join(OUT, "deept2d_component_variance.csv"), index=False)
    print(share, flush=True)


def cmd_england(args):
    d = load_dev(); tr = d[d.tier1 == "train"].reset_index(drop=True); te = d[d.tier1 == "test"].reset_index(drop=True)
    mdir = os.path.join(OUT, "england_model"); os.makedirs(mdir, exist_ok=True)
    t0 = time.time()
    ms, pp = fit_deepsurv_seeds(tr, args.seeds, 1000)
    for s, m in enumerate(ms):
        torch.save(m.state_dict(), os.path.join(mdir, f"state_seed{1000 + s}.pt"))
    cfg = json.load(open(os.path.join(RES, "model_benchmark", "neural_models", "deepsurv", "config_and_preprocess.json")))["config"]
    json.dump(dict(config=cfg, seeds=[1000 + s for s in range(args.seeds)], preprocess=pp, predictors=PREDICTORS,
                   training="UK Biobank participants from English assessment centres (tier1 train)"),
              open(os.path.join(mdir, "final_config.json"), "w"), indent=2)
    c = c_index(te.time.values, te.event.values, ens_predict(ms, apply_preprocess(te, pp)))
    print(f"[england] trained on {len(tr)}; Scotland/Wales C={c:.4f} ({time.time() - t0:.0f}s)", flush=True)
    sdir = os.path.join(mdir, "scores"); os.makedirs(sdir, exist_ok=True)
    for f in sorted(glob.glob(os.path.join(args.in_dir, "*.csv"))):
        dd = pd.read_csv(f, dtype={"id": str})
        pd.DataFrame({"id": dd.id, "score": ens_predict(ms, apply_preprocess(dd, pp))}).to_csv(
            os.path.join(sdir, os.path.basename(f)[:-4] + "_scores.csv"), index=False)
        print(f"[england] scored {os.path.basename(f)}: n={len(dd)}", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["tune", "tier1", "splits", "final", "score", "shapes", "england"])
    ap.add_argument("--n-configs", type=int, default=24)
    ap.add_argument("--seeds", type=int, default=5)
    ap.add_argument("--threads", type=int, default=12)
    ap.add_argument("--in-dir"); ap.add_argument("--out-dir")
    ap.add_argument("--arch", default="deepsurv", choices=["deepsurv", "deept2d"])
    args = ap.parse_args()
    torch.set_num_threads(args.threads)
    {"tune": cmd_tune, "tier1": cmd_tier1, "splits": cmd_splits, "final": cmd_final, "score": cmd_score, "shapes": cmd_shapes, "england": cmd_england}[args.cmd](args)


if __name__ == "__main__":
    main()
