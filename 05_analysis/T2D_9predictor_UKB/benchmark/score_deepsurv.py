import argparse
import glob
import json
import os

import numpy as np
import pandas as pd
import torch

from bench_02_neural import MODELS, PREDICTORS, apply_preprocess, predict

ap = argparse.ArgumentParser()
ap.add_argument("--in-dir", required=True)
ap.add_argument("--out-dir", required=True)
ap.add_argument("--model", default="deepsurv")
args = ap.parse_args()
here = os.path.dirname(os.path.abspath(__file__))
zoo = os.path.join((os.environ.get("T2D9_OUTPUT_DIR") or os.path.join(here, "..", "results")), "06_model_zoo", args.model)
cfg_all = json.load(open(os.path.join(zoo, "final_config.json")))
cfg, pp = cfg_all["config"], cfg_all["preprocess"]
models = []
for f in sorted(glob.glob(os.path.join(zoo, "state_seed*.pt"))):
    m = MODELS[cfg["model"]](len(PREDICTORS), **cfg)
    m.load_state_dict(torch.load(f))
    m.eval()
    models.append(m)
os.makedirs(args.out_dir, exist_ok=True)
for f in sorted(glob.glob(os.path.join(args.in_dir, "*.csv"))):
    d = pd.read_csv(f, dtype={"id": str})
    s = np.mean([predict(m, apply_preprocess(d, pp)) for m in models], axis=0)
    name = os.path.basename(f)[:-4]
    pd.DataFrame({"id": d.id, "score": s}).to_csv(os.path.join(args.out_dir, f"{name}_scores.csv"), index=False)
    print(f"scored {name}: n={len(d)} (models={len(models)})", flush=True)
