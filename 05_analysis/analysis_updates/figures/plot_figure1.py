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
    "DeepT2D": ("DeepT2D", "#2a78d6"),
    "ARIC": ("ARIC", "#eb6834"),
    "QDiabetes": ("QDiabetes-2018 A", "#e87ba4"),
    "FOS": ("Framingham Offspring", "#eda100"),
    "CDRS": ("Cambridge", "#008300"),
    "NCDRS": ("NCDRS", "#4a3aa7"),
    "QDiabetesC": ("QDiabetes-2018 C", "#b2182b"),
    "TOPICS6": ("TOPICS 6", "#a45f2d"),
}

MODELS = {key: MODELS[key] for key in MODEL_ORDER}

POPULATIONS = {
    "UKB_Scotland_Wales": "UKB-SW",
    "ELSA_2008": "ELSA",
    "HRS_2016": "HRS",
    "DFTJ_2013": "DFTJ",
    "CHNS_2009": "CHNS",
    "CHARLS_2011": "CHARLS",
}

GREY = "#4d4d4d"

def one(frame, **criteria):
    subset = frame
    for key, value in criteria.items():
        subset = subset[subset[key] == value]
    if len(subset) != 1:
        raise ValueError(f"Expected one row for {criteria}; found {len(subset)}")
    return subset.iloc[0]

def load_data():
    metrics = pd.read_csv(RESULTS / "41_revision/revision_metrics_with_95CI.csv")
    pooled = pd.read_csv(RESULTS / "41_revision/frozen_meta_pooled.csv")
    panel_a = [one(metrics, Cohort=cohort, Method=model, Metric="C_index",
                   Strategy="UK" if model == "DeepT2D" else "published").to_dict()
               for cohort in POPULATIONS for model in MODELS]
    panel_b = []
    for model in list(MODELS)[1:]:
        row = one(pooled, Method=model, Metric="Diff_vs_reference_C_index")
        # Source is comparator minus DeepT2D. Reverse estimate AND CI endpoints.
        panel_b.append(dict(Method=model, Estimate=-row.Pooled,
                            Lower_95=-row.CI_high, Upper_95=-row.CI_low))
    da, db = pd.DataFrame(panel_a), pd.DataFrame(panel_b)
    for frame in (da, db):
        if not np.isfinite(frame[["Estimate", "Lower_95", "Upper_95"]].to_numpy()).all():
            raise ValueError("Missing/invalid estimate or confidence interval")
        if not ((frame.Lower_95 <= frame.Estimate) & (frame.Estimate <= frame.Upper_95)).all():
            raise ValueError("Invalid confidence interval order")
    if da.Lower_95.min() < 0.50 or da.Upper_95.max() > 0.95:
        raise ValueError("Panel A axis limits would clip a confidence interval")
    if db.Lower_95.min() < -0.015 or db.Upper_95.max() > 0.21:
        raise ValueError("Panel B axis limits would clip a confidence interval")
    return da, db

def draw(da, db, out):
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 9, "text.color": "#202020",
        "axes.labelcolor": "#202020", "axes.edgecolor": "#777777",
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": 0.65, "xtick.labelsize": 8.5, "ytick.labelsize": 8.5,
        "xtick.color": "#303030", "ytick.color": "#303030",
        "legend.fontsize": 8.5, "legend.frameon": False,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "savefig.facecolor": "white",
    })
    # Fixed portrait canvas, 180 x 200 mm. Explicit positions keep the number
    # column separate from the forest plot; cohort labels use a single line.
    fig = plt.figure(figsize=(180 / 25.4, 200 / 25.4))
    fig.text(0.045, 0.962, "A", fontsize=12, weight="bold", va="top")
    fig.text(0.085, 0.961, "Discrimination in each validation population",
             fontsize=10.5, weight="bold", va="top")
    a = fig.add_axes([0.105, 0.575, 0.855, 0.325])
    a.set_axisbelow(True)
    a.grid(axis="y", color="#e4e4e4", lw=0.5)
    for j, cohort in enumerate(POPULATIONS):
        for i, model in enumerate(MODELS):
            row = one(da, Cohort=cohort, Method=model)
            label, color = MODELS[model]
            x = j + (i - (len(MODELS)-1)/2) * 0.085
            a.errorbar(x, row.Estimate,
                       yerr=[[row.Estimate - row.Lower_95], [row.Upper_95 - row.Estimate]],
                       fmt="o", color=color, ecolor=color, ls="none",
                       ms=4.5, mfc=color, mew=0.9, elinewidth=0.9,
                       capsize=1.6, capthick=0.7, zorder=3)
    a.axvline(0.5, color="#9a9a9a", lw=0.8, ls=(0, (4, 3)))
    # Validation settings are explained in the caption, without panel A labels.
    a.set_xticks(range(len(POPULATIONS)), list(POPULATIONS.values()))
    a.tick_params(axis="x", length=0, pad=8)
    a.tick_params(axis="y", length=3)
    a.set_xlim(-0.5, 5.5)
    a.set_ylim(0.50, 0.95)
    a.set_yticks(np.arange(0.50, 0.951, 0.05))
    a.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    a.set_ylabel("C statistic (95% CI)", labelpad=8)
    handles = [Line2D([], [], ls="", marker="o", color=color, mfc=color,
                      mew=0.9, ms=4.5, label=label)
               for label, color in MODELS.values()]
    # Matplotlib fills columns first; arrange the visual reading order by row.
    handles = legend_rowwise(handles, 4)
    fig.legend(handles=handles, loc="center", bbox_to_anchor=(0.53, 0.035),
               ncol=4, handletextpad=0.55, columnspacing=1.2, labelspacing=0.9)

    fig.text(0.045, 0.502, "B", fontsize=12, weight="bold", va="top")
    fig.text(0.085, 0.501, "Pooled differences across five external cohorts",
             fontsize=10.5, weight="bold", va="top")
    # Panel B row spacing and legend gaps are specified in physical millimetres.
    forest = fig.add_axes([0.315, 0.142, 0.385, 0.295])
    labels = fig.add_axes([0.060, 0.142, 0.245, 0.295], sharey=forest)
    values = fig.add_axes([0.735, 0.142, 0.245, 0.295], sharey=forest)
    labels.set_axis_off()
    values.set_axis_off()
    labels.text(0, 1.075, "Comparator", transform=labels.transAxes, weight="bold",
                va="bottom", fontsize=8.5)
    values.text(0, 1.075, "Difference (95% CI)", transform=values.transAxes,
                weight="bold", va="bottom", fontsize=8.5)
    for i, model in enumerate(list(MODELS)[1:]):
        row = one(db, Method=model)
        color = MODELS[model][1]
        y = len(MODELS) - 1 - i
        labels.text(0, y, MODELS[model][0], va="center", fontsize=8.3)
        values.text(0, y, f"{row.Estimate:+.3f} ({row.Lower_95:+.3f} to {row.Upper_95:+.3f})",
                    va="center", fontsize=8.2)
        forest.errorbar(row.Estimate, y,
                        xerr=[[row.Estimate - row.Lower_95], [row.Upper_95 - row.Estimate]],
                        fmt="o", color=color, ecolor=color, mfc=color, ms=4.5,
                        elinewidth=1.0, capsize=2, capthick=0.8)
    forest.axvline(0, color="#858585", ls=(0, (4, 3)), lw=0.8)
    forest.set_xlim(-0.015, 0.21)
    forest.set_ylim(0.45, len(MODELS)-0.45)
    forest.set_yticks([])
    forest.set_xticks([0, 0.05, 0.10, 0.15, 0.20])
    forest.xaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    forest.spines["left"].set_visible(False)
    forest.tick_params(axis="x", length=3)
    forest.set_xlabel("Difference in C statistic\n(DeepT2D minus comparator)",
                      fontsize=8.5, labelpad=6)
    stem = "Figure1"
    # Do not crop: the intended physical size remains identical in all formats.
    fig.savefig(out / f"{stem}.png", dpi=300)
    fig.savefig(out / f"{stem}.pdf")
    fig.savefig(out / f"{stem}.tif", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)


if __name__ == "__main__":
    args=arguments()
    RESULTS=args.results
    da,db=load_data()
    draw(da,db,args.output)
