from _model_order import MODEL_ORDER, legend_rowwise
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
    "font.family": "Arial", "font.size": 7, "axes.titlesize": 7.5, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.titlepad": 4, "axes.labelsize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.5,
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#5f6368", "axes.linewidth": 0.6,
    "xtick.color": "#3c4043", "ytick.color": "#3c4043", "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5, "pdf.fonttype": 42, "legend.frameon": False,
    "legend.handletextpad": 0.3, "legend.columnspacing": 1.0, "legend.handlelength": 1.6})
W = 7.09

PAD = dict(h_pad=0.04, w_pad=0.04, hspace=0.03, wspace=0.03)

GRIDY = dict(axis="y", color="#e9e9e9", lw=0.45)

GRIDX = dict(axis="x", color="#e9e9e9", lw=0.45)

POP = {"UKB_Scotland_Wales": "Scotland\nand Wales", "ELSA_2008": "ELSA\n(England)", "HRS_2016": "HRS\n(USA)",
       "DFTJ_2013": "DFTJ\n(China)", "CHNS_2009": "CHNS\n(China)", "CHARLS_2011": "CHARLS\n(China)"}

POP1 = {k: v.replace("\n", " ") for k, v in POP.items()}

EXT = ["ELSA_2008", "HRS_2016", "DFTJ_2013", "CHNS_2009", "CHARLS_2011"]

SH = {"ELSA_2008": "ELSA", "HRS_2016": "HRS", "DFTJ_2013": "DFTJ", "CHNS_2009": "CHNS", "CHARLS_2011": "CHARLS", "UKB_Scotland_Wales": "Scotland and Wales"}

M = {"DeepT2D": ("DeepT2D", "#2a78d6", "o"), "ARIC": ("ARIC", "#eb6834", "s"), "QDiabetes": ("QDiabetes-2018 A", "#e87ba4", "v"),
     "FOS": ("Framingham Offspring", "#eda100", "D"), "CDRS": ("Cambridge", "#008300", "X"), "NCDRS": ("NCDRS", "#4a3aa7", "h"), "QDiabetesC": ("QDiabetes-2018 C", "#b2182b", "P"), "TOPICS6": ("TOPICS 6", "#a45f2d", "*")}

M = {key: M[key] for key in MODEL_ORDER}

ORDER = list(M)

ORDER = list(M)

def new_fig(w, h):
    fig = plt.figure(figsize=(w, h), layout="constrained"); fig.get_layout_engine().set(**PAD); return fig

def save(fig, name):
    if name.startswith("_unused_") or name == "Figure2_fixed_model_discrimination":
        plt.close(fig)
        return
    fig.savefig(os.path.join(OUT, name + ".tif"), dpi=300, bbox_inches="tight")
    fig.savefig(os.path.join(OUT, name + ".png"), dpi=300, bbox_inches="tight", pad_inches=0.05)
    fig.savefig(os.path.join(OUT, name + ".pdf"), bbox_inches="tight", pad_inches=0.05); plt.close(fig)

def st(m):
    lab, col, mk = M[m]; return dict(color=col, marker=mk, mfc=col if m == "DeepT2D" else "white", mew=0.83)

def handles(first="DeepT2D", order=None):
    return [Line2D([], [], ls="", ms=3.7, label=(first if m == "DeepT2D" else M[m][0]), **st(m)) for m in (order or ORDER)]

def dodge(i, n=len(ORDER), w=0.11):
    return (i - (n - 1) / 2) * w

def km_risk(t, e, t0):
    s = 1.0
    for u in np.unique(t[(e == 1) & (t <= t0)]):
        s *= 1 - np.sum((t == u) & (e == 1)) / np.sum(t >= u)
    return 1 - s

def tenths(risk, t, e, t0):
    g = pd.qcut(pd.Series(risk).rank(method="first"), 10, labels=False).values
    return [risk[g == k].mean() * 100 for k in range(10)], [km_risk(t[g == k], e[g == k], t0) * 100 for k in range(10)]

BLUE, INK = "#2a78d6", "#202124"


if __name__ == "__main__":
    args=arguments()
    ROOT=str(args.results)
    OUT=str(args.output)
    mc = pd.read_csv(os.path.join(ROOT, "13_main_comparison", "ALL_comparison_metrics_with_95CI.csv"))
    meta = pd.read_csv(os.path.join(ROOT, "14_meta_analysis", "meta_analysis_pooled.csv"))
    fig = new_fig(W, 3.5)
    top = fig
    ax = top.subplot_mosaic([["A", "B"]], width_ratios=[1.6, 1])
    a = ax["A"]; cols = EXT + ["Pooled"]
    a.axvspan(len(cols) - 1.5, len(cols) - 0.5, color="#eef3fb", zorder=0, lw=0)
    for j, c in enumerate(cols):
        for i, m in enumerate(ORDER):
            s = "S7" if m == "DeepT2D" else "S2"; x = j + dodge(i, w=0.085)
            if c == "Pooled":
                r = meta[(meta.Metric == "C_index") & (meta.Method == m) & (meta.Strategy == s)].iloc[0]; e, lo, hi = r.Pooled, r.CI_low, r.CI_high
                a.plot([x, x], [r.PI_low, r.PI_high], color=M[m][1], lw=0.45, alpha=0.55)
            else:
                r = mc[(mc.Cohort == c) & (mc.Method == m) & (mc.Strategy == s) & (mc.Metric == "C_index")].iloc[0]; e, lo, hi = r.Estimate, r.Lower_95, r.Upper_95
            s_ = st(m); a.plot([x, x], [lo, hi], color=s_["color"], lw=0.85); a.plot(x, e, ms=4.3 if m == "DeepT2D" else 3.0, ls="", **s_)
    for x in np.arange(0.5, len(cols) - 1.5, 1): a.axvline(x, color="#dadce0", lw=0.52)
    a.set_xticks(range(len(cols))); a.set_xticklabels([SH.get(c, "Pooled") for c in cols]); a.set_xlim(-0.5, len(cols) - 0.5)
    a.set_ylabel("C statistic after local recalibration (95% CI)"); a.grid(**GRIDY)
    a.set_title("A  Discrimination after local recalibration")
    b = ax["B"]; comps = ORDER[1:]
    for i, m in enumerate(comps):
        r = meta[(meta.Metric == "Diff_vs_reference_C_index") & (meta.Method == m) & (meta.Strategy == "S2")].iloc[0]; y = len(comps) - i; s_ = st(m)
        b.plot([-r.CI_high, -r.CI_low], [y, y], color=s_["color"], lw=1.35, solid_capstyle="round"); b.plot(-r.Pooled, y, ms=4.0, ls="", **s_)
        b.text(-r.CI_low + 0.005, y, f"+{-r.Pooled:.3f}", va="center", fontsize=6.2, color=INK)
    b.axvline(0, ls="--", color="#80868b", lw=0.6)
    b.set_yticks(range(len(comps), 0, -1)); b.set_yticklabels([M[m][0] for m in comps]); b.set_ylim(0.4, len(comps) + 0.6)
    b.set_xlim(-0.01, 0.25); b.set_xlabel("Pooled difference in C statistic,\nDeepT2D + 3R minus recalibrated score (95% CI)"); b.grid(**GRIDX)
    b.set_title("B  Advantage over each score")
    top.legend(handles=legend_rowwise([Line2D([], [], ls="", ms=3.7, label=("DeepT2D + 3R" if m == "DeepT2D" else M[m][0] + ", recalibrated"), **st(m)) for m in ORDER], 3),
               loc="outside lower center", ncol=3)

    save(fig,"supplementary_updated_discrimination")
