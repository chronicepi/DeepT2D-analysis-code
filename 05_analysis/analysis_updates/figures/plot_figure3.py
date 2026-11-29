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

LEARNING = [
    ("DeepT2D|S7", "DeepT2D + 3R", "#2a78d6", 1.8, "o"),
    ("QDiabetesC|S2", "QDiabetes-2018 C, recalibrated", "#b2182b", 1.0, "s"),
    ("Local-only 9-var Cox", "New Cox model from local data only", "#5f6368", 1.0, "^"),
]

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

def learning_curves(lc, out):
    style()
    fig, axs = plt.subplots(1, 5, figsize=(180/25.4, 88/25.4))
    fig.subplots_adjust(left=.095,right=.987,top=.78,bottom=.28,wspace=.55)
    fig.suptitle("Discrimination by number of local cases used for updating",x=.095,y=.96,
                 ha="left",fontsize=10.2,weight="bold")
    non_full = lc.Full_pool.astype(str).str.lower().eq("false")
    selected = lc[non_full & lc.Strategy.isin([k for k,*_ in LEARNING])].copy()
    for ax, (cohort, title) in zip(axs, EXT.items()):
        d = selected[selected.Cohort==cohort]
        event_grids = []
        for key,label,color,lw,marker in LEARNING:
            x = d[d.Strategy==key].sort_values("Events")
            if x.empty or x.Events.duplicated().any():
                raise ValueError(f"Unexpected learning-curve rows: {cohort}, {key}")
            if not np.isfinite(x[["C_median","C_q10","C_q90"]].to_numpy()).all():
                raise ValueError("Nonfinite learning curve")
            if not ((x.C_q10<=x.C_median)&(x.C_median<=x.C_q90)).all():
                raise ValueError("Invalid learning-curve quantiles")
            event_grids.append(tuple(x.Events))
            if key=="DeepT2D|S7":
                ax.fill_between(x.Events,x.C_q10,x.C_q90,color=color,alpha=.12,lw=0)
            ax.plot(x.Events,x.C_median,color=color,lw=lw,marker=marker,ms=3,
                    mfc=color if key=="DeepT2D|S7" else "white",mew=.7,label=label)
        assert len(set(event_grids))==1
        ax.set_xscale("log")
        ticks = [v for v in [10,30,100,300] if v<=d.Events.max()*1.01]
        ax.set_xticks(ticks); ax.set_xticklabels([str(v) for v in ticks])
        ax.minorticks_off(); ax.set_xlim(8,d.Events.max()*1.25)
        ax.grid(axis="y",color="#e9e9e9",lw=.45)
        ax.set_title(title)
    axs[0].set_ylabel("Median C statistic\nin held-out local data",labelpad=5)
    fig.text(.54,.19,"Local cases used",ha="center",fontsize=9)
    handles, labels = axs[0].get_legend_handles_labels()
    fig.legend(handles,labels,loc="center",bbox_to_anchor=(.54,.07),ncol=3,
               handlelength=1.9,handletextpad=.45,columnspacing=1.1)
    export(fig,out,"Figure3")
    selected.to_csv(out / "Figure3_plotted_data.csv",index=False)
    return len(selected)


if __name__ == "__main__":
    args=arguments()
    learning_curves(pd.read_csv(args.results / "16_learning_curve/ALL_learning_curve_summary.csv"),args.output)
