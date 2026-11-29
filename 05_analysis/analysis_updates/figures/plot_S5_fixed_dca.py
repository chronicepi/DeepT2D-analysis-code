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

POP = {"UKB_Scotland_Wales": "UKB-SW", "ELSA_2008": "ELSA\n(England)", "HRS_2016": "HRS\n(USA)",
       "DFTJ_2013": "DFTJ\n(China)", "CHNS_2009": "CHNS\n(China)", "CHARLS_2011": "CHARLS\n(China)"}

POP1 = {k: v.replace("\n", " ") for k, v in POP.items()}

EXT = ["ELSA_2008", "HRS_2016", "DFTJ_2013", "CHNS_2009", "CHARLS_2011"]

SH = {"ELSA_2008": "ELSA", "HRS_2016": "HRS", "DFTJ_2013": "DFTJ", "CHNS_2009": "CHNS", "CHARLS_2011": "CHARLS", "UKB_Scotland_Wales": "UKB-SW"}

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
    OUT=str(args.output)
    RV=str(args.results / "41_revision")
    dca = pd.read_csv(os.path.join(RV, "decision_curves.csv"))
    fig = new_fig(W, 3.7)
    axs = fig.subplots(2, 3).ravel()
    keys = ["DeepT2D|UK"] + [f"{m}|published" for m in ORDER[1:]] + ["Treat all"]
    for p, c in zip(axs, POP):
        d = dca[(dca.Cohort == c) & dca.Model.isin(keys)]; mx = d.Net_benefit.max()
        for k in keys:
            x = d[d.Model == k]
            if x.empty: continue
            if k == "Treat all": kw = dict(color="#bdc1c6", ls=(0, (1, 2)), lw=1.2, label="Screen everyone")
            else:
                m = k.split("|")[0]; kw = dict(color=M[m][1], lw=2.0 if m == "DeepT2D" else 0.9, label=M[m][0])
            y = x.Net_benefit.values.copy(); y[y < -0.25 * mx] = np.nan
            p.plot(x.Threshold * 100, y, **kw)
        p.axhline(0, color="#202020", lw=0.8, label="Screen no one", zorder=5); p.set_ylim(-0.3 * mx, mx * 1.08); p.grid(**GRIDY)
        p.set_title(POP1[c], fontsize=7.0); p.set_xlabel("Risk threshold (%)")
    for k in (0, 3): axs[k].set_ylabel("Net benefit")
    hh, ll = axs[0].get_legend_handles_labels(); fig.legend(legend_rowwise(hh, 4), legend_rowwise(ll, 4), loc="outside lower center", ncol=4)
    save(fig, "FigureS5_decision_curves_fixed")
    print("done")

