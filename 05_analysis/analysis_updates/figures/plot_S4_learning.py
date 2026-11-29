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
     "FOS": ("Framingham Offspring", "#eda100", "D"), "CDRS": ("Cambridge", "#008300", "X"), "NCDRS": ("NCDRS", "#4a3aa7", "h"), "QDiabetesC": ("QDiabetes-2018 C", "#b2182b", "P")}

M["TOPICS6"] = ("TOPICS 6", "#a45f2d", "d")
ORDER = ["DeepT2D", "QDiabetes", "QDiabetesC", "ARIC", "FOS", "CDRS", "NCDRS", "TOPICS6"]

FW = "DeepT2D + 3R"

def save(fig, name):
    if name != "FigS4_learning_full_calibration_with_TOPICS6":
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
    lc = pd.read_csv(os.path.join(ROOT, "16_learning_curve", "ALL_learning_curve_summary.csv"))
    lc = lc[~lc.Full_pool.astype(bool)]
    LC_OK = "C_frozen_DeepT2D" in lc.columns and (lc.Strategy == "DeepT2D|S7").any()
    if LC_OK:
        fig = plt.figure(figsize=(14, 7.0))
        sfA, sfB = fig.subfigures(2, 1, hspace=0.03)
        axes = np.array([sfA.subplots(1, 5), sfB.subplots(1, 5)])
        MAIN_LC = {"DeepT2D|S7": (FW, "#2a78d6", "-"), "DeepT2D|Adaptive": ("DeepT2D + 3R-adaptive rule", "#2a78d6", "-."),
                   "QDiabetesC|S2": ("QDiabetes-2018 C recalibrated", "#b2182b", "-"), "Local-only 9-var Cox": ("New model from local data only", "#5f6368", "-")}
        for j, (c, lab) in enumerate(COH.items()):
            d = lc[lc.Cohort == c]
            for k, (nm, col, ls) in MAIN_LC.items():
                x = d[d.Strategy == k].sort_values("Events")
                axes[0, j].fill_between(x.Events, x.C_q10, x.C_q90, color=col, alpha=0.10, lw=0)
                axes[0, j].plot(x.Events, x.C_median, color=col, ls=ls, marker="o", ms=3.5, lw=1.5, label=nm)
                axes[1, j].plot(x.Events, x.Prop_OE_usable * 100, color=col, ls=ls, marker="o", ms=3.5, lw=1.5)
            axes[0, j].axhline(d.C_frozen_DeepT2D.iloc[0], ls="--", color="#999", lw=0.9)
            axes[1, j].axhline(90, ls="--", color="#999", lw=0.9); axes[1, j].set_ylim(-3, 103)
            for i in range(2):
                logx(axes[i, j], d.Events.max()); axes[i, j].grid(**GRID)
            axes[0, j].set_title(lab); axes[1, j].set_title(lab)
        axes[0, 0].set_ylabel("C statistic in held-out local test set\n(median; band 10th-90th centile)")
        axes[1, 0].set_ylabel("Replicates with O/E 0.8-1.25 (%)")
        axes[1, 2].set_xlabel("Number of local cases used for recalibration (log scale)")
        sfA.suptitle("A  Discrimination (dashed line: original DeepT2D without local data)", x=0.0, ha="left", fontsize=9.5, weight="bold")
        sfB.suptitle("B  Calibration-in-the-large", x=0.0, ha="left", fontsize=9.5, weight="bold")
        h, l = axes[0, 0].get_legend_handles_labels()
        fig.legend(h, l, loc="outside lower center", ncol=4, frameon=False)
        save(fig, "FigureS6_learning_curve_summary")

        LS = {"DeepT2D|S7": (FW, "#2a78d6", "-", "o"), "DeepT2D|Adaptive": ("DeepT2D + 3R-adaptive rule", "#2a78d6", "-.", "P"),
              "DeepT2D|S2": ("DeepT2D recalibrated (S2)", "#2a78d6", (0, (4, 2)), "o"), "DeepT2D|S1": ("DeepT2D baseline only (1R)", "#2a78d6", ":", "v")}
        for m in ORDER[1:]:
            LS[f"{m}|S2"] = (f"{M[m][0]} recalibrated", M[m][1], "-", M[m][2])
        LS["Local-only 9-var Cox"] = ("New 9-variable Cox from local data only", "#5f6368", "-", "o")


        def lc_fig(col_y, ylab, name, band=None, pct=False, refline=None):
            fig, axes = plt.subplots(1, 5, figsize=(15, 4.1))
            for ax, (c, lab) in zip(axes, COH.items()):
                d = lc[lc.Cohort == c]
                for k, (nm, col, ls, mk) in LS.items():
                    x = d[d.Strategy == k].sort_values("Events")
                    if x.empty: continue
                    if band and k in ("DeepT2D|S7", "Local-only 9-var Cox", "QDiabetesC|S2"):
                        ax.fill_between(x.Events, x[band[0]], x[band[1]], color=col, alpha=0.10, lw=0)
                    ax.plot(x.Events, x[col_y] * (100 if pct else 1), color=col, ls=ls, marker=mk, ms=3.3,
                            lw=1.5 if k.startswith("DeepT2D|S7") or k.endswith("Adaptive") else 0.9, label=nm, mfc="white" if not k.startswith("DeepT2D") else col)
                if refline == "frozen": ax.axhline(d.C_frozen_DeepT2D.iloc[0], ls="--", color="#999", lw=0.9)
                elif refline is not None: ax.axhline(refline, ls="--", color="#999", lw=0.9)
                logx(ax, d.Events.max()); ax.grid(**GRID); ax.set_title(lab, loc="left", weight="bold")
                if pct: ax.set_ylim(-3, 103)
            axes[0].set_ylabel(ylab); axes[2].set_xlabel("Number of local cases used for recalibration (log scale)")
            h, l = axes[0].get_legend_handles_labels()
            fig.legend(h, l, loc="outside lower center", ncol=4, frameon=False, fontsize=8.3)
            save(fig, name)


        lc_fig("C_median", "C statistic in held-out local test set\n(median; band 10th-90th centile)", "FigureS7_learning_curve_discrimination", band=("C_q10", "C_q90"), refline="frozen")
        lc_fig("Prop_calibration_usable", "Replicates with O/E 0.8-1.25\nand slope 0.8-1.2 (%)", "FigS4_learning_full_calibration_with_TOPICS6", pct=True, refline=90)

