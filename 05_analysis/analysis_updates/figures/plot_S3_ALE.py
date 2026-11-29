from pathlib import Path
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter
import numpy as np
import pandas as pd
from _paths import arguments

plt.rcParams.update({
    "font.family": "Arial", "font.size": 8.5, "axes.titlesize": 9.5, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.titlepad": 6, "axes.labelsize": 8.8, "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#5f6368", "axes.linewidth": 0.8,
    "xtick.color": "#3c4043", "ytick.color": "#3c4043", "pdf.fonttype": 42, "legend.frameon": False,
    "figure.constrained_layout.use": True, "figure.constrained_layout.h_pad": 0.06, "figure.constrained_layout.w_pad": 0.06,
    "figure.constrained_layout.hspace": 0.035, "figure.constrained_layout.wspace": 0.035})
GRID = dict(color="#e9e9e9", lw=0.6)

COH = {"DFTJ_2013": "DFTJ (China)", "CHNS_2009": "CHNS (China)", "CHARLS_2011": "CHARLS (China)", "HRS_2016": "HRS (USA)", "ELSA_2008": "ELSA (England)"}

M = {"DeepT2D": ("DeepT2D", "#2a78d6", "o"), "ARIC": ("ARIC", "#eb6834", "s"), "QDiabetes": ("QDiabetes-2018", "#e87ba4", "v"),
     "FOS": ("Framingham Offspring", "#eda100", "D"), "CDRS": ("Cambridge", "#008300", "X"), "NCDRS": ("NCDRS", "#4a3aa7", "h")}

ORDER = ["DeepT2D", "ARIC", "QDiabetes", "FOS", "CDRS", "NCDRS"]

FW = "DeepT2D + 3R"

def save(fig, name):
    if name.startswith("_unused_") or name == "Figure2_fixed_model_discrimination":
        plt.close(fig)
        return
    fig.savefig(os.path.join(OUT, name + ".tif"), dpi=300, bbox_inches="tight")
    fig.savefig(os.path.join(OUT, name + ".png"), dpi=300, bbox_inches="tight")
    fig.savefig(os.path.join(OUT, name + ".pdf"), bbox_inches="tight"); plt.close(fig)

def km_risk(t, e, t0):
    s = 1.0
    for u in np.unique(t[(e == 1) & (t <= t0)]):
        s *= 1 - np.sum((t == u) & (e == 1)) / np.sum(t >= u)
    return 1 - s

def deciles(risk, t, e, t0):
    g = pd.qcut(pd.Series(risk).rank(method="first"), 10, labels=False).values
    return zip(*[(risk[g == k].mean() * 100, km_risk(t[g == k], e[g == k], t0) * 100) for k in range(10)])

def logx(ax, xmax):
    ax.set_xscale("log")
    tk = [v for v in [10, 20, 50, 100, 200, 500] if v <= xmax * 1.01]
    ax.set_xticks(tk); ax.set_xticklabels([str(v) for v in tk]); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xlim(8, xmax * 1.25)


if __name__ == "__main__":
    args=arguments()
    ROOT=str(args.results)
    OUT=str(args.output)
    ale = pd.read_csv(os.path.join(ROOT, "20_interpretation", "ALE_1d_UKB.csv"))
    VL = {"glycated_haemoglobin": "HbA1c (%)", "glucose": "Glucose (mmol/L)", "hdl_cholesterol": "HDL cholesterol (mmol/L)", "triglycerides": "Triglycerides (mmol/L)",
          "wbc": "White cell count (10⁹/L)", "BMI": "BMI (kg/m²)", "waist": "Waist circumference (cm)", "age": "Age (years)"}
    fig, axes = plt.subplots(2, 4, figsize=(12, 5.6))
    for ax, (v, lab) in zip(axes.ravel(), VL.items()):
        a = ale[ale.Variable == v].sort_values("Value")
        lo, hi = a.Value.quantile([0.01, 0.99]); a = a[(a.Value >= lo) & (a.Value <= hi)]
        ax.plot(a.Value, a.ALE_log_hazard - a.ALE_log_hazard.mean(), color="#2a78d6", lw=2)
        ax.set_title(lab, loc="left", weight="bold"); ax.grid(**GRID)
    for ax in axes[:, 0]: ax.set_ylabel("Effect on log hazard (centred)")
    save(fig, "FigureS3_ALE_DeepT2D")
