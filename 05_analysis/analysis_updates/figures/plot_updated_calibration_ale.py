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
    "font.family": "Arial", "font.size": 8.5, "axes.titlesize": 9.5, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.titlepad": 6, "axes.labelsize": 8.8, "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#5f6368", "axes.linewidth": 0.8,
    "xtick.color": "#3c4043", "ytick.color": "#3c4043", "pdf.fonttype": 42, "legend.frameon": False,
    "figure.constrained_layout.use": True, "figure.constrained_layout.h_pad": 0.06, "figure.constrained_layout.w_pad": 0.06,
    "figure.constrained_layout.hspace": 0.035, "figure.constrained_layout.wspace": 0.035})
GRID = dict(color="#e9e9e9", lw=0.6)

COH = {"DFTJ_2013": "DFTJ (China)", "CHNS_2009": "CHNS (China)", "CHARLS_2011": "CHARLS (China)", "HRS_2016": "HRS (USA)", "ELSA_2008": "ELSA (England)"}

M = {"DeepT2D": ("DeepT2D", "#2a78d6", "o"), "ARIC": ("ARIC", "#eb6834", "s"), "QDiabetes": ("QDiabetes-2018 A", "#e87ba4", "v"),
     "FOS": ("Framingham Offspring", "#eda100", "D"), "CDRS": ("Cambridge", "#008300", "X"), "NCDRS": ("NCDRS", "#4a3aa7", "h"), "QDiabetesC": ("QDiabetes-2018 C", "#b2182b", "P"), "TOPICS6": ("TOPICS 6", "#a45f2d", "*")}

M = {key: M[key] for key in MODEL_ORDER}

ORDER = list(M)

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
    mc = pd.read_csv(os.path.join(ROOT, "13_main_comparison", "ALL_comparison_metrics_with_95CI.csv"))
    fig, axes = plt.subplots(1, 5, figsize=(14, 3.4))
    series = [("DeepT2D", "S7", FW, "#2a78d6", "o", "#2a78d6")] + [(m, "S2", f"{M[m][0]}, recalibrated", M[m][1], M[m][2], "white") for m in ORDER[1:]]
    for ax, (c, lab) in zip(axes, COH.items()):
        p = pd.read_csv(os.path.join(ROOT, "13_main_comparison", c, "crossfitted_predictions.csv"))
        t0 = 4.0 if c == "HRS_2016" else 5.0; mx = 0
        for m, s, name, col, mk, fc in series:
            d = p[(p.Method == m) & (p.Strategy == s)]
            x, y = deciles(d.risk.values, d.time.values, d.event.values, t0); mx = max(mx, max(x), max(y))
            ax.plot(x, y, color=col, lw=1.8 if m == "DeepT2D" else 0.8, marker=mk, ms=4.5 if m == "DeepT2D" else 3.2, mfc=fc, mec=col,
                    label=name, zorder=3 if m == "DeepT2D" else 2)
        ax.plot([0, mx * 1.05], [0, mx * 1.05], ls="--", color="#999", lw=0.8)
        ax.set_xlim(0, mx * 1.05); ax.set_ylim(0, mx * 1.05); ax.set_title(lab, loc="left", weight="bold")
        g = mc[(mc.Cohort == c) & (mc.Method == "DeepT2D") & (mc.Strategy == "S7")].set_index("Metric")
        ax.text(0.96, 0.04, f"DeepT2D + 3R\nO/E {g.loc['OE_ratio', 'Estimate']:.2f}; slope {g.loc['Calibration_slope', 'Estimate']:.2f}",
                transform=ax.transAxes, ha="right", va="bottom", fontsize=7.5, color="#202124", bbox=dict(fc="white", ec="none", pad=0.8, alpha=0.85))
        ax.set_xlabel("Predicted risk (%)"); ax.grid(**GRID)
    axes[0].set_ylabel("Observed risk, Kaplan-Meier (%)")
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(legend_rowwise(h, 4), legend_rowwise(l, 4), loc="outside lower center", ncol=4, frameon=False)
    save(fig, "FigureS2_calibration_deciles")

