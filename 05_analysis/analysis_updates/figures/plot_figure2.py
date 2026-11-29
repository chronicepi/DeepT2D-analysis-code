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

LEVELS = [
    ("sex", "Women"), ("sex", "Men"),
    ("age", "<50"), ("age", "50-59"), ("age", ">=60"),
    ("bmi", "<25"), ("bmi", "25-29.9"), ("bmi", ">=30"),
    ("eth", "White"), ("eth", "Non-White"),
]

POPULATIONS = {
    "UKB_Scotland_Wales_10y": "UKB-SW",
    "ELSA_2008_10y": "ELSA",
}

def one(frame, **criteria):
    subset = frame
    for key, val in criteria.items():
        subset = subset[subset[key] == val]
    if len(subset) != 1:
        raise ValueError(f"Expected one result for {criteria}; found {len(subset)}")
    return subset.iloc[0]

def load_data():
    subgroups = pd.read_csv(RESULTS / "41_revision/scotland_wales_subgroups.csv")
    ten_year = pd.read_csv(RESULTS / "41_revision/ten_year_metrics.csv")
    # Subgroup and ten-year discrimination estimates from completed analysis outputs.
    da = pd.DataFrame([one(subgroups, Subgroup=g, Level=level, Model=model).to_dict()
                       for g, level in LEVELS for model in MODELS])
    db = pd.DataFrame([one(ten_year, Cohort=cohort, Method=model, Metric="C_index",
                          Strategy="UK" if model == "DeepT2D" else "published").to_dict()
                       for cohort in POPULATIONS for model in MODELS])
    if len(da) != len(LEVELS)*len(MODELS) or len(db) != len(POPULATIONS)*len(MODELS):
        raise ValueError("Unexpected number of plotted results")
    if not np.isfinite(da.C).all() or not da.C.between(0.55, 0.95).all():
        raise ValueError("Invalid subgroup estimate or clipped point")
    if not np.isfinite(db[["Estimate", "Lower_95", "Upper_95"]].to_numpy()).all():
        raise ValueError("Missing ten-year estimate or confidence interval")
    if not ((db.Lower_95 <= db.Estimate) & (db.Estimate <= db.Upper_95)).all():
        raise ValueError("Invalid confidence interval")
    if db.Lower_95.min() < 0.55 or db.Upper_95.max() > 0.95:
        raise ValueError("Panel A axis would clip a confidence interval")
    for group, level in LEVELS:
        sample = da[(da.Subgroup == group) & (da.Level == level)]
        if sample.N.nunique() != 1:
            raise ValueError("Model-specific subgroup sample sizes differ")
    return da, db

def style_axis(ax):
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#e4e4e4", lw=0.5)
    ax.set_ylim(0.55, 0.95)
    ax.set_yticks(np.arange(0.55, 0.951, 0.05))
    ax.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    ax.tick_params(axis="x", length=0, pad=8)
    ax.tick_params(axis="y", length=3)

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
    fig = plt.figure(figsize=(180 / 25.4, 190 / 25.4))
    # Place panels in millimetres: keep panel A at its original physical size.
    fig.text(0.045, 1 - 85.6 / 190, "B", fontsize=12, weight="bold", va="top")
    fig.text(0.085, 1 - 85.8 / 190, "Discrimination by subgroup in UKB-SW",
             fontsize=10.5, weight="bold", va="top")
    a = fig.add_axes([0.105, 29 / 190, 0.855, 62 / 190])
    style_axis(a)
    ticks = []
    for j, (group, level) in enumerate(LEVELS):
        for i, model in enumerate(MODELS):
            row = one(da, Subgroup=group, Level=level, Model=model)
            color = MODELS[model][1]
            a.plot(j + (i - (len(MODELS)-1)/2) * 0.115, row.C, marker="o", ls="none",
                   color=color, mfc=color, ms=3.4, mew=0.5, zorder=3)
        n = int(one(da, Subgroup=group, Level=level, Model="DeepT2D").N)
        text = level.replace(">=", "≥").replace("50-59", "50–59").replace("25-29.9", "25–29.9")
        ticks.append(f"{text}\n{n:,}".replace(",", " "))
    for x in (1.5, 4.5, 7.5):
        a.axvline(x, color="#d6d6d6", lw=0.65)
    for x, name in [(0.5, "Sex"), (3, "Age, years"), (6, "BMI, kg/m²"), (8.5, "Ethnicity")]:
        a.text(x, 1.025, name, transform=a.get_xaxis_transform(),
               ha="center", va="bottom", fontsize=8.5, weight="bold", color="#202020")
    a.set_xlim(-0.55, 9.45)
    a.set_xticks(range(len(LEVELS)), ticks, fontsize=7.3)
    a.set_ylabel("C statistic", labelpad=8)
    a.set_xlabel("Subgroup (participants)", fontsize=8.5, labelpad=7)

    handles = [Line2D([], [], marker="o", ls="none", color=color, mfc=color,
                      ms=4.5, mew=0.7, label=label) for label, color in MODELS.values()]
    handles = legend_rowwise(handles, 4)
    fig.legend(handles=handles, loc="center", bbox_to_anchor=(0.53, 1 - 182 / 190),
               ncol=4, handletextpad=0.55, columnspacing=1.2, labelspacing=0.9)

    fig.text(0.045, 1 - 7.6 / 190, "A", fontsize=12, weight="bold", va="top")
    fig.text(0.085, 1 - 7.8 / 190, "Discrimination for ten year risk",
             fontsize=10.5, weight="bold", va="top")
    # One model per row, aligned across cohorts, preserves all 12 estimates and CIs.
    for j, cohort in enumerate(POPULATIONS):
        b = fig.add_axes([(45 + 68 * j) / 180, 123 / 190, 57 / 180, 42 / 190])
        b.set_axisbelow(True)
        b.grid(axis="x", color="#e4e4e4", lw=0.5)
        b.spines["left"].set_visible(False)
        b.set_xlim(0.55, 0.95)
        b.set_xticks([0.60, 0.70, 0.80, 0.90])
        b.xaxis.set_major_formatter(FormatStrFormatter("%.2f"))
        b.set_ylim(len(MODELS)-0.45, -0.55)
        b.set_yticks(range(len(MODELS)),
                     [label for label, color in MODELS.values()] if j == 0 else [""] * len(MODELS))
        b.tick_params(axis="y", length=0, pad=8, labelsize=8.5)
        b.tick_params(axis="x", length=3, pad=4)
        b.set_title(POPULATIONS[cohort].replace("\n", " "),
                    fontsize=9, weight="bold", pad=8)
        b.set_xlabel("C statistic (95% CI)", fontsize=8.5, labelpad=5)
        for i, model in enumerate(MODELS):
            row = one(db, Cohort=cohort, Method=model)
            color = MODELS[model][1]
            b.errorbar(row.Estimate, i,
                       xerr=[[row.Estimate - row.Lower_95], [row.Upper_95 - row.Estimate]],
                       fmt="o", ls="none", color=color, ecolor=color, mfc=color,
                       ms=4.5, mew=0.7, elinewidth=0.9, capsize=1.6, capthick=0.7, zorder=3)
    stem = "Figure2"
    fig.savefig(out / f"{stem}.png", dpi=300)
    fig.savefig(out / f"{stem}.pdf")
    fig.savefig(out / f"{stem}.tif", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)

if __name__ == "__main__":
    args=arguments()
    RESULTS=args.results
    da,db=load_data()
    draw(da,db,args.output)

