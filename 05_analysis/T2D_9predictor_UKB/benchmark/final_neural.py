import argparse
import glob
import json
import os

import numpy as np
import pandas as pd
import torch

from bench_02_neural import (MODELS, PREDICTORS, apply_preprocess, cox_loss,
                             fit_preprocess, predict)


def train_fixed(cfg, X, t, e, epochs, seed):
    torch.manual_seed(seed)
    np.random.seed(seed)
    model = MODELS[cfg["model"]](X.shape[1], **cfg)
    opt = torch.optim.AdamW(model.parameters(), lr=cfg["lr"], weight_decay=cfg["weight_decay"])
    n = len(X)
    for _ in range(epochs):
        model.train()
        perm = torch.randperm(n)
        for i in range(0, n, cfg["batch_size"]):
            idx = perm[i:i + cfg["batch_size"]]
            x = X[idx].clone().requires_grad_(cfg["model"] == "coxse")
            eta, extra = model(x)
            loss = cox_loss(eta, t[idx], e[idx]) + model.penalty(x, eta, extra)
            opt.zero_grad()
            loss.backward()
            opt.step()
    return model


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", required=True, choices=list(MODELS))
    here = os.path.dirname(os.path.abspath(__file__))
    ap.add_argument("--results", default=os.path.join((os.environ.get("T2D9_OUTPUT_DIR") or os.path.join(here, "..", "results"))))
    ap.add_argument("--seeds", type=int, default=5)
    ap.add_argument("--threads", type=int, default=8)
    args = ap.parse_args()
    torch.set_num_threads(args.threads)
    bench = os.path.join(args.results, "model_benchmark", "neural_models", args.model)
    cfg = json.load(open(os.path.join(bench, "config_and_preprocess.json")))["config"]
    epochs = int(np.median(pd.read_csv(os.path.join(bench, "seed_runs.csv")).best_epoch))
    csv_dir = os.path.join(args.results, "06_model_zoo", "predictor_csv")
    out_dir = os.path.join(args.results, "06_model_zoo", args.model)
    os.makedirs(out_dir, exist_ok=True)

    ukb = pd.read_csv(os.path.join(csv_dir, "UKB.csv"), dtype={"id": str})
    pp = fit_preprocess(ukb)
    X = apply_preprocess(ukb, pp)
    t = torch.tensor(ukb.time.values, dtype=torch.float32)
    e = torch.tensor(ukb.event.values, dtype=torch.float32)
    models = []
    for s in range(args.seeds):
        m = train_fixed(cfg, X, t, e, epochs, seed=7000 + s)
        torch.save(m.state_dict(), os.path.join(out_dir, f"state_seed{7000 + s}.pt"))
        models.append(m)
        print(f"[{args.model}] final seed {s} trained ({epochs} epochs)", flush=True)
    for f in sorted(glob.glob(os.path.join(csv_dir, "*.csv"))):
        name = os.path.basename(f)[:-4]
        d = pd.read_csv(f, dtype={"id": str})
        Xd = apply_preprocess(d, pp)
        score = np.mean([predict(m, Xd) for m in models], axis=0)
        pd.DataFrame({"id": d.id, "score": score}).to_csv(os.path.join(out_dir, f"{name}_scores.csv"), index=False)
        print(f"[{args.model}] scored {name}: n={len(d)}", flush=True)
    with open(os.path.join(out_dir, "final_config.json"), "w") as fh:
        json.dump(dict(config=cfg, epochs=epochs, seeds=args.seeds, preprocess=pp, predictors=PREDICTORS), fh, indent=2)


if __name__ == "__main__":
    main()
