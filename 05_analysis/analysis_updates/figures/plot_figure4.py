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

MODELS = {
    "DeepT2D": ("DeepT2D", "#2a78d6"), "ARIC": ("ARIC", "#eb6834"),
    "QDiabetes": ("QDiabetes-2018 A", "#e87ba4"), "FOS": ("Framingham Offspring", "#eda100"),
    "CDRS": ("Cambridge", "#008300"), "NCDRS": ("NCDRS", "#4a3aa7"),
    "QDiabetesC": ("QDiabetes-2018 C", "#b2182b"),
    "TOPICS6": ("TOPICS 6", "#a45f2d"),
}

MODELS = {key: MODELS[key] for key in MODEL_ORDER}

COHORTS = {
    "UKB_Scotland_Wales": "UKB-SW", "ELSA_2008": "ELSA",
    "HRS_2016": "HRS", "DFTJ_2013": "DFTJ",
    "CHNS_2009": "CHNS", "CHARLS_2011": "CHARLS",
}

def save(fig, out, name):
    fig.savefig(out / f"{name}.png", dpi=300)
    fig.savefig(out / f"{name}.pdf")
    fig.savefig(out / f"{name}.tif", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)

def gains_figure(curves, tenths, out):
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 8, "text.color": "#202020",
        "axes.labelcolor": "#202020", "axes.edgecolor": "#777777", "axes.linewidth": .6,
        "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": True,
        "axes.titlelocation": "center", "axes.titleweight": "bold", "axes.titlepad": 5,
        "xtick.labelsize": 7, "ytick.labelsize": 7,
        "xtick.color": "#303030", "ytick.color": "#303030", "legend.fontsize": 8,
        "legend.frameon": False, "pdf.fonttype": 42, "ps.fonttype": 42,
        "savefig.facecolor": "white", "xtick.major.width": .6, "ytick.major.width": .6,
    })
    fig = plt.figure(figsize=(180/25.4, 160/25.4))
    fig.text(.095, .963, "Cumulative capture of future diabetes cases",
             fontsize=11, weight="bold", va="top")
    for index, (cohort, title) in enumerate(COHORTS.items()):
        row, col = divmod(index, 3)
        ax = fig.add_axes([(18 + 56*col)/180, (91 - 57*row)/160, 45/180, 45/160])
        ax.set_aspect("equal", adjustable="box")
        ax.set_xlim(0, 100); ax.set_ylim(0, 100)
        ax.set_xticks([0,20,40,60,80,100]); ax.set_yticks([0,20,40,60,80,100])
        if row == 0:
            ax.tick_params(labelbottom=False)
        if col != 0:
            ax.tick_params(labelleft=False)
        ax.tick_params(length=2.5, pad=3)
        ax.set_title(title, fontsize=9)
        ax.set_axisbelow(True)
        ax.grid(color="#eeeeee", lw=.4)
        ax.plot([0,100],[0,100], color="#737373", ls=(0,(3,2)), lw=.8, zorder=1)
        ax.axvline(20, color="#9b9b9b", ls=(0,(1.5,2.5)), lw=.8, zorder=1)
        for model in [m for m in MODELS if m != "DeepT2D"] + ["DeepT2D"]:
            d = curves[(curves.Cohort==cohort) & (curves.Model==model)]
            ax.plot(d.Selected_pct, d.Captured_pct, color=MODELS[model][1],
                    lw=1.6 if model=="DeepT2D" else .95, zorder=4 if model=="DeepT2D" else 2)
            v = tenths[(tenths.Cohort==cohort) & (tenths.Model==model) &
                       (tenths.Selected_population_pct==20)].Cumulative_cases_captured_pct.item()
            ax.plot(20,v,"o",color=MODELS[model][1],mec=tuple(c * .45 for c in matplotlib.colors.to_rgb(MODELS[model][1])),ms=3.3,mew=.8,zorder=5)
    fig.text(.525, 23/160, "Population selected from highest to lowest predicted risk (%)",
             ha="center",va="center",fontsize=9)
    fig.text(.025, .56, "Cumulative future diabetes cases captured (%)",
             ha="center",va="center",rotation=90,fontsize=9)
    handles = [Line2D([],[],color=c,lw=1.6 if m=="DeepT2D" else 1.1,label=label)
               for m,(label,c) in MODELS.items()]
    handles += [Line2D([],[],color="#737373",lw=.8,ls="--",label="Random selection")]
    handles = legend_rowwise(handles, 3)
    fig.legend(handles=handles,loc="center",bbox_to_anchor=(.52,10/160),ncol=3,
               columnspacing=1.15,handlelength=1.7,handletextpad=.5,labelspacing=.7)
    save(fig,out,"Figure4")


if __name__ == "__main__":
    args=arguments(extra=True)
    curves=pd.read_csv(args.analysis / "cumulative_gains_curves.csv")
    tenths=pd.read_csv(args.analysis / "capture_by_fraction.csv")
    gains_figure(curves,tenths,args.output)
