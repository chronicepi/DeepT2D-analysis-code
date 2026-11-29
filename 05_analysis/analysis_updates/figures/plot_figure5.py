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

EXT = {"ELSA_2008": "ELSA", "HRS_2016": "HRS", "DFTJ_2013": "DFTJ",
       "CHNS_2009": "CHNS", "CHARLS_2011": "CHARLS"}

MODELS = {
    "DeepT2D": ("DeepT2D + 3R", "#2a78d6"), "ARIC": ("ARIC", "#eb6834"),
    "QDiabetes": ("QDiabetes-2018 A", "#e87ba4"), "FOS": ("Framingham Offspring", "#eda100"),
    "CDRS": ("Cambridge", "#008300"), "NCDRS": ("NCDRS", "#4a3aa7"),
    "QDiabetesC": ("QDiabetes-2018 C", "#b2182b"),
    "TOPICS6": ("TOPICS 6", "#a45f2d"),
}

MODELS = {key: MODELS[key] for key in MODEL_ORDER}



def export(fig, out, stem):
    fig.savefig(out / (stem + ".png"), dpi=300)
    fig.savefig(out / (stem + ".pdf"))
    fig.savefig(out / (stem + ".tif"), dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)

def style():
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 8, "axes.titlesize": 9,
        "axes.titleweight": "bold", "axes.titlelocation": "center", "axes.titlepad": 6,
        "axes.labelsize": 8.5, "xtick.labelsize": 7, "ytick.labelsize": 7,
        "text.color": "#202020", "axes.labelcolor": "#202020",
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": "#5f6368", "axes.linewidth": .6,
        "xtick.color": "#3c4043", "ytick.color": "#3c4043",
        "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "legend.fontsize": 7.5, "legend.frameon": False, "pdf.fonttype": 42,
        "savefig.facecolor": "white",
    })

def decision_curves(dca, out):
    style()
    fig, axs = plt.subplots(1, 5, figsize=(180/25.4, 95/25.4))
    fig.subplots_adjust(left=.10, right=.987, top=.79, bottom=.32, wspace=.48)
    fig.suptitle("Decision curves after local recalibration", x=.10, y=.96,
                 ha="left", fontsize=10.5, weight="bold")
    keys = ["DeepT2D|S7"] + [f"{m}|S2" for m in list(MODELS)[1:]] + ["Treat all"]
    exported = []
    for ax, (cohort, title) in zip(axs, EXT.items()):
        d = dca[(dca.Cohort == cohort) & dca.Model.isin(keys)]
        # Axis limits and tail clipping use only the displayed model curves.
        mx = d.Net_benefit.max()
        for key in keys:
            x = d[d.Model == key].sort_values("Threshold")
            if len(x) != 40 or x.Threshold.duplicated().any():
                raise ValueError(f"Unexpected DCA threshold grid: {cohort}, {key}")
            if not np.isfinite(x[["Threshold", "Net_benefit"]].to_numpy()).all():
                raise ValueError("Nonfinite DCA value")
            if key == "Treat all":
                kw = dict(color="#bdc1c6", ls=(0,(1,2)), lw=1.2, label="Screen everyone")
            else:
                model = key.split("|")[0]
                label, color = MODELS[model]
                kw = dict(color=color, lw=2.0 if model == "DeepT2D" else .9,
                          label=label, zorder=3 if model == "DeepT2D" else 2)
            y = x.Net_benefit.to_numpy().copy()
            y[y < -.25 * mx] = np.nan
            ax.plot(x.Threshold * 100, y, **kw)
            exported.append(x)
        ax.axhline(0, color="#9aa0a6", lw=.6, label="Screen no one")
        ax.set_ylim(-.3 * mx, mx * 1.08)
        ax.set_xlim(-.5,20.5)
        ax.set_xticks([0,5,10,15,20])
        ax.grid(axis="y", color="#e9e9e9", lw=.45)
        ax.set_title(title)
        assert not any("HbA1c" in line.get_label() for line in ax.lines)
    fig.text(.022,.555,"Net benefit",ha="center",va="center",rotation=90,fontsize=8.5)
    fig.text(.535,.235,"Risk threshold (%)",ha="center",fontsize=9)
    handles, labels = axs[0].get_legend_handles_labels()
    # Five columns, read by row: eight models and two reference strategies.
    handles = legend_rowwise(handles, 5)
    fig.legend(handles=handles,loc="center",bbox_to_anchor=(.52,.10),ncol=5,
               handlelength=1.7,handletextpad=.55,columnspacing=1.0,labelspacing=.7)
    export(fig,out,"Figure5")
    plotted = pd.concat(exported,ignore_index=True)
    assert len(plotted) == 40*len(EXT)*(len(MODELS)+1) and not plotted.Model.str.contains("HbA1c").any()
    plotted.to_csv(out / "Figure5_plotted_data.csv",index=False)
    return len(plotted)

if __name__ == "__main__":
    args=arguments()
    # Shared decision-curve panel and legend styling.
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 7, "axes.titlesize": 7.5, "axes.titleweight": "bold", "axes.titlelocation": "left",
        "axes.titlepad": 4, "axes.labelsize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.5,
        "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#5f6368", "axes.linewidth": 0.6,
        "xtick.color": "#3c4043", "ytick.color": "#3c4043", "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5, "pdf.fonttype": 42, "legend.frameon": False,
        "legend.handletextpad": 0.3, "legend.columnspacing": 1.0, "legend.handlelength": 1.6})
    style()
    decision_curves(pd.read_csv(args.results / "15_clinical_utility/DCA_all_cohorts.csv"),args.output)


