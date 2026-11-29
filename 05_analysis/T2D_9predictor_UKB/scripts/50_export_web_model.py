# Export the fixed England model, preprocessing constants, risk mapping,
# and reference-population summaries. An HTML template is optional.
import argparse
import glob, json, os, sys
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..")
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--results', type=Path,
                    default=Path(os.environ.get('T2D9_OUTPUT_DIR') or os.path.join(ROOT, 'results')),
                    help='Directory containing completed analysis results')
parser.add_argument('--output', type=Path, required=True, help='New output directory outside the repository')
parser.add_argument('--template', type=Path, help='Optional HTML template containing __DATA__')
args = parser.parse_args()
args.results = args.results.resolve(); args.output = args.output.resolve()
if not args.results.is_dir(): parser.error('Results directory does not exist')
repo = Path(ROOT).resolve().parents[1]
if args.output == repo or repo in args.output.parents:
    parser.error('Output must be outside the code repository')
if args.output == args.results or args.results in args.output.parents or args.output in args.results.parents:
    parser.error('Inputs and outputs must be separate, non-nested directories')
if args.output.exists(): parser.error('Output already exists; choose a new directory')
template_text = None
if args.template:
    if not args.template.is_file(): parser.error('HTML template does not exist')
    template_text = args.template.read_text(encoding='utf-8')
    if '__DATA__' not in template_text: parser.error('HTML template must contain __DATA__')
RESULTS = str(args.results); OUT = str(args.output)

import numpy as np, pandas as pd, torch
sys.path.insert(0, os.path.join(ROOT, "benchmark"))
from bench_02_neural import MODELS, PREDICTORS, apply_preprocess, predict

MDIR = os.path.join(RESULTS, "06_model_zoo", "deepsurv_england")
cfg_all = json.load(open(os.path.join(MDIR, "final_config.json"))); cfg, pp = cfg_all["config"], cfg_all["preprocess"]
MAP = dict(beta=1.0253409143, H0_5=0.0076033142243, H0_10=0.02800711919)   # 英格兰开发集 Cox(score) 映射（scripts/35）

seeds = []
for f in sorted(glob.glob(os.path.join(MDIR, "state_seed*.pt"))):
    m = MODELS[cfg["model"]](len(PREDICTORS), **cfg); m.load_state_dict(torch.load(f)); m.eval()
    mods = list(m.net); layers = []; i = 0
    while i < len(mods):
        lin = mods[i]; W = lin.weight.detach().numpy().astype(np.float64); b = lin.bias.detach().numpy().astype(np.float64)
        if i + 1 < len(mods) and isinstance(mods[i + 1], torch.nn.BatchNorm1d):
            bn = mods[i + 1]; s = bn.weight.detach().numpy() / np.sqrt(bn.running_var.numpy() + bn.eps)
            W = W * s[:, None]; b = (b - bn.running_mean.numpy()) * s + bn.bias.detach().numpy()
            layers.append(dict(W=np.round(W, 7).tolist(), b=np.round(b, 7).tolist(), act="elu")); i += 4   # Linear, BN, ELU, Dropout
        else:
            layers.append(dict(W=np.round(W, 7).tolist(), b=np.round(b, 7).tolist(), act=None)); i += 1
    seeds.append(layers)


def np_score(X):
    """numpy 前向（与网页 JS 相同的计算），X 为预处理后的矩阵"""
    out = []
    for layers in seeds:
        h = X
        for L in layers:
            h = h @ np.array(L["W"]).T + np.array(L["b"])
            if L["act"] == "elu": h = np.where(h > 0, h, np.expm1(h))
        out.append(h[:, 0])
    return np.mean(out, 0)


# 校验：折叠后的 numpy 前向 = 原 PyTorch 模型分数
pc = pd.read_csv(os.path.join(RESULTS, "06_model_zoo", "predictor_csv", "UKB.csv"), dtype={"id": str}).head(2000)
ref = pd.read_csv(os.path.join(RESULTS, "32_DeepT2D", "england_model", "scores", "UKB_scores.csv"), dtype={"id": str}).set_index("id").loc[pc.id, "score"].values
mine = np_score(apply_preprocess(pc, pp).numpy().astype(np.float64))
print("max |差|（折叠 v 原模型）:", float(np.max(np.abs(mine - ref))))

# 参考人群
dev = pd.read_csv(os.path.join(RESULTS, "32_DeepT2D", "ukb_dev_data.csv"), dtype={"id": str}, usecols=["id", "tier1"])
def load(nm):
    d = pd.read_csv(os.path.join(RESULTS, "06_model_zoo", "predictor_csv", f"{nm}.csv"), dtype={"id": str})
    s = pd.read_csv(os.path.join(RESULTS, "32_DeepT2D", "england_model", "scores", f"{nm}_scores.csv"), dtype={"id": str}).set_index("id")
    d["score"] = s.loc[d.id, "score"].values; return d
ukb = load("UKB"); eng = ukb[ukb.id.isin(dev.id[dev.tier1 == "train"])]
sw = ukb[ukb.id.isin(dev.id[dev.tier1 == "test"])]
POPS = {"England": ("UK Biobank, England (development data)", eng),
        "ScotlandWales": ("UK Biobank, Scotland and Wales (geographic validation)", sw),
        "ELSA": ("English Longitudinal Study of Ageing, England", load("ELSA_2008")),
        "HRS": ("Health and Retirement Study, USA", load("HRS_2016")),
        "DFTJ": ("Dongfeng-Tongji cohort, China", load("DFTJ_2013")),
        "CHNS": ("China Health and Nutrition Survey", load("CHNS_2009")),
        "CHARLS": ("China Health and Retirement Longitudinal Study", load("CHARLS_2011"))}
BANDS = [(0, 50, "<50"), (50, 60, "50-59"), (60, 70, "60-69"), (70, 200, "≥70")]
Q = np.linspace(0, 1, 201)
refs = {}
for key, (label, d) in POPS.items():
    groups = {"all": dict(n=len(d), q=np.round(np.quantile(d.score, Q), 5).tolist(), med={v: float(np.median(d[v])) for v in PREDICTORS if v != "sex_numeric"})}
    for sex in (0, 1):
        g = d[d.sex_numeric == sex]
        groups[f"{sex}|all"] = dict(n=len(g), q=np.round(np.quantile(g.score, Q), 5).tolist(), med={v: float(np.median(g[v])) for v in PREDICTORS if v != "sex_numeric"})
        for lo, hi, lab in BANDS:
            g = d[(d.sex_numeric == sex) & (d.age >= lo) & (d.age < hi)]
            if len(g) < 200: continue
            groups[f"{sex}|{lab}"] = dict(n=len(g), q=np.round(np.quantile(g.score, Q), 5).tolist(),
                                          med={v: float(np.median(g[v])) for v in PREDICTORS if v != "sex_numeric"})
    refs[key] = dict(label=label, groups=groups)

# ---- 队列特征（表 1 + 原始模型表现 + 评分分布）----
T1 = pd.read_csv(os.path.join(RESULTS, "41_revision", "Table1_revision.csv")).set_index("Characteristic")
MET = pd.read_csv(os.path.join(RESULTS, "41_revision", "revision_metrics_with_95CI.csv"))
COL = {"England": "UKB_England", "ScotlandWales": "UKB_Scotland_Wales", "ELSA": "ELSA_2008", "HRS": "HRS_2016", "DFTJ": "DFTJ_2013", "CHNS": "CHNS_2009", "CHARLS": "CHARLS_2011"}
META = {
 "England": dict(short="UK Biobank, England", country="UK (England)", role="Development", baseline="2006-10", setting="Volunteers aged 37-73 years attending 22 assessment centres; 16 centres in England were used to develop the model.",
                 outcome="First occurrence of ICD-10 code E11 from linked primary care, hospital and death records or self-report, to 31 October 2022; exact date."),
 "ScotlandWales": dict(short="UK Biobank, Scotland and Wales", country="UK (Scotland, Wales)", role="Geographic validation", baseline="2006-10", setting="Participants from the assessment centres in Glasgow, Edinburgh, Cardiff, Swansea and Wrexham; not used at any stage of development.",
                 outcome="As in England. Primary care records were linked for more participants (81% v 41% in England), so more cases were recorded, which is why observed risk was higher than predicted."),
 "ELSA": dict(short="ELSA", country="UK (England)", role="External validation", baseline="2008 nurse visit", setting="Nationally representative sample of adults aged 50 years or older living in private households in England.",
                 outcome="Later self-report of physician diagnosed diabetes at biennial interviews; onset at the midpoint between assessments."),
 "HRS": dict(short="HRS", country="USA", role="External validation", baseline="2016 venous blood study", setting="Nationally representative sample of adults aged 50 years or older in the USA; ethnically diverse (White, Black and other groups).",
                 outcome="Later self-report of physician diagnosed diabetes at biennial interviews; four year horizon because too few people remained at risk at five years."),
 "DFTJ": dict(short="DFTJ", country="China", role="External validation", baseline="2013 examination", setting="Retired employees of a motor company in Shiyan, Hubei province, examined in 2013 and again in 2018.",
                 outcome="Screen detected at the 2018 examination (fasting glucose or HbA1c above diagnostic thresholds), glucose lowering treatment, hospital records or self-report."),
 "CHNS": dict(short="CHNS", country="China", role="External validation", baseline="2009 wave", setting="Household survey of adults in several provinces of China with a mix of urban and rural communities; youngest cohort in this study.",
                 outcome="Later self-report of physician diagnosed diabetes; onset at the midpoint between surveys."),
 "CHARLS": dict(short="CHARLS", country="China", role="External validation", baseline="2011 wave", setting="Nationally representative sample of adults aged 45 years or older in China.",
                 outcome="Later self-report of physician diagnosed diabetes; onset at the midpoint between surveys.")}
def met(cohort, method, strategy, metric):
    z = MET[(MET.Cohort == cohort) & (MET.Method == method) & (MET.Strategy == strategy) & (MET.Metric == metric)]
    return None if z.empty else [round(float(z.Estimate.iloc[0]), 3), round(float(z.Lower_95.iloc[0]), 3), round(float(z.Upper_95.iloc[0]), 3)]
lo_s, hi_s = np.quantile(eng.score, [0.001, 0.999]); EDGES = np.linspace(lo_s - 0.5, hi_s + 0.5, 41)
cohorts = {}
for key, (label, d) in POPS.items():
    c = COL[key]; row = lambda r: None if pd.isna(T1.loc[r, c]) else str(T1.loc[r, c])
    perf = None
    if key != "England":
        pubs = {m: met(c, m, "published", "C_index") for m in ["QDiabetes", "ARIC", "FOS", "CDRS", "NCDRS"]}
        best = max((m for m in pubs if pubs[m]), key=lambda m: pubs[m][0])
        perf = dict(C=met(c, "DeepT2D", "UK", "C_index"), OE=met(c, "DeepT2D", "UK", "OE_ratio"), slope=met(c, "DeepT2D", "UK", "Calibration_slope"),
                    best_pub=[best, pubs[best][0]], hba1c_glucose=(met(c, "HbA1cGlucose", "glycaemic", "C_index") or [None])[0])
    h = np.histogram(np.clip(d.score, EDGES[0], EDGES[-1]), EDGES)[0]
    cohorts[key] = dict(label=label, **META[key], n_ref=len(d), perf=perf, hist=np.round(h / h.sum(), 5).tolist(),
                        table1={r: row(r) for r in T1.index})
model = dict(version="DeepT2D v1.0 (England development model, 2026-09)", predictors=PREDICTORS, preprocess=pp, seeds=seeds, england_map=MAP,
             note="Score = mean over 5 networks of the log relative hazard; 5 year risk (England) = 1 - exp(-H0_5 * exp(beta * score))")
tests = pc.head(5).copy(); tests["expected_score"] = mine[:5]
args.output.mkdir(parents=True, exist_ok=False)
json.dump(dict(model=model, references=refs, cohorts=cohorts, hist_edges=np.round(EDGES, 3).tolist(), bands=[b[2] for b in BANDS],
               tests=tests[PREDICTORS + ["expected_score"]].to_dict(orient="records")), open(os.path.join(OUT, "deept2d_web.json"), "w"))
print("写出", os.path.join(OUT, "deept2d_web.json"), f"{os.path.getsize(os.path.join(OUT, 'deept2d_web.json')) / 1e6:.2f} MB")
if template_text is not None:
    html = template_text.replace("__DATA__", Path(OUT, "deept2d_web.json").read_text(encoding='utf-8'))
    Path(OUT, "DeepT2D_calculator.html").write_text(html, encoding='utf-8')
    print("写出 DeepT2D_calculator.html")
else:
    print("Model JSON exported. Pass --template to also generate calculator HTML.")
for k, v in refs.items(): print(k, v["label"], {g: x["n"] for g, x in v["groups"].items()})
