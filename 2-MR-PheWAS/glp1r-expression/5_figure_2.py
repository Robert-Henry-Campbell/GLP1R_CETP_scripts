"""Figure 2: test of age-related against other diseases for GLP1R expression and T2D-scaled GLP1R, in both sexes, men and women.

Violins: permutation null distribution of the standardized statistic (all 10,000 draws of each run). Dots: observed values,
with the two-sided permutation P value. The values are read from the run folders (enrichment/global). Writes Figure 2 (PNG and
PDF) with its data and legend to 3-output/glp1r-expression/figures.
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from runs import FIGURES, run_folder

plt.rcParams.update({
    "font.size": 7,
    "axes.titlesize": 8,
    "axes.labelsize": 7,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
    "legend.fontsize": 7,
    "figure.titlesize": 8,
})

DATA, OBSERVED = {}, {}
for exposure, key in (("t2d", "t2d"), ("expression", "expr")):
    for group in ("both", "male", "female"):
        folder = run_folder(group, exposure) / "enrichment" / "global"
        observed = pd.read_csv(folder / "violin_forest__observed.csv").iloc[0]
        DATA[f"{key}_{group}"] = pd.read_csv(folder / "violin_forest__draws.csv")["Tg_ses"].to_numpy()
        OBSERVED[f"{key}_{group}"] = {"ses": observed["SES_signed"], "p": observed["p_signed"],
                                      "n_ard": observed["n_ard"], "n_non": observed["n_non"]}

ROWS = [
    ("t2d_both",   "GLP1R (T2D Path)", "Both"),
    ("t2d_male",   "GLP1R (T2D Path)", "Male"),
    ("t2d_female", "GLP1R (T2D Path)", "Female"),
    ("expr_both",  "GLP1R Expression", "Both"),
    ("expr_male",  "GLP1R Expression", "Male"),
    ("expr_female","GLP1R Expression", "Female"),
]

COLOR_T2D  = "#9aaed1"
COLOR_EXPR = "#c9b89a"

def fmt_p(p):
    if p >= 0.1:
        return f"p = {p:.2f}"
    return f"p = {p:.2g}"

fig, ax = plt.subplots(figsize=(3.6, 5.8))

positions = [1, 2.1, 3.2, 4.9, 6.0, 7.1]

for (key, _, _), pos in zip(ROWS, positions):
    color = COLOR_T2D if key.startswith("t2d") else COLOR_EXPR
    data = np.asarray(DATA[key], dtype=float)
    parts = ax.violinplot(
        data, positions=[pos], vert=False, widths=0.9,
        showmeans=False, showmedians=False, showextrema=False,
    )
    for body in parts["bodies"]:
        body.set_facecolor(color)
        body.set_edgecolor("#555555")
        body.set_alpha(0.75)
        body.set_linewidth(0.5)

for (key, _, _), pos in zip(ROWS, positions):
    ses = OBSERVED[key]["ses"]
    p   = OBSERVED[key]["p"]
    sig = p < 0.05
    edgecol = "#222222"
    facecol = edgecol if sig else "white"
    ax.plot([0, ses], [pos, pos], color="#222222", linewidth=1.2, zorder=4,
            solid_capstyle="round")
    ax.scatter([ses], [pos], s=28, facecolor=facecol, edgecolor=edgecol,
               linewidth=1.0, zorder=5)

ax.axvline(0, color="#666666", linestyle="--", linewidth=0.7, zorder=1)

ax.set_yticks(positions)
ax.set_yticklabels([r[2] for r in ROWS])
ax.invert_yaxis()

fig.text(0.035, 0.66, "GLP1R\n(T2D Path)", rotation=90, ha="center", va="center",
         fontsize=7, fontweight="bold", color="#3a4d78")
fig.text(0.035, 0.30, "GLP1R\nExpression",  rotation=90, ha="center", va="center",
         fontsize=7, fontweight="bold", color="#7a6a48")

sep_y = (positions[2] + positions[3]) / 2
ax.axhline(sep_y, color="#bbbbbb", linewidth=0.6, linestyle="-", zorder=0)

ax.set_xlabel(r"Standardized $T_G$ (SES)")
fig.suptitle("Age-Related Disease Category Enrichment", fontsize=8,
             x=0.20, y=0.975, ha="left", fontweight="bold")
fig.text(0.20, 0.925, "ARD vs non-ARD, two-sided permutation test",
         fontsize=7, color="#555555", ha="left")

P_COL_LEFT = 1.06
P_COL_RIGHT = 1.30
for (key, _, _), pos in zip(ROWS, positions):
    p = OBSERVED[key]["p"]
    ax.text(P_COL_RIGHT, pos, fmt_p(p), transform=ax.get_yaxis_transform(),
            ha="right", va="center", fontsize=7, color="#222222",
            clip_on=False)
ax.text(P_COL_RIGHT, 1.02, "p-value", transform=ax.transAxes,
        ha="right", va="bottom", fontsize=7, color="#222222",
        fontweight="bold", clip_on=False)

for s in ("top", "right"):
    ax.spines[s].set_visible(False)
ax.spines["left"].set_color("#888888")
ax.spines["bottom"].set_color("#888888")
ax.spines["left"].set_linewidth(0.6)
ax.spines["bottom"].set_linewidth(0.6)
ax.tick_params(axis="both", colors="#444444", width=0.6, length=3)
ax.grid(axis="x", linestyle=":", linewidth=0.5, color="#cccccc", zorder=0)
ax.set_axisbelow(True)

all_vals = np.concatenate([np.asarray(DATA[k]) for k, _, _ in ROWS])
xmin = min(all_vals.min(), min(o["ses"] for o in OBSERVED.values())) - 0.5
xmax = max(all_vals.max(), max(o["ses"] for o in OBSERVED.values())) + 0.5
ax.set_xlim(xmin, xmax)

legend_handles = [
    Patch(facecolor=COLOR_T2D,  edgecolor="#555555", label="GLP1R (T2D) null"),
    Patch(facecolor=COLOR_EXPR, edgecolor="#555555", label="GLP1R Expr null"),
    Line2D([0],[0], marker="o", color="#222222", markerfacecolor="#222222",
           markeredgecolor="#222222", markersize=5, linewidth=1.2,
           label="Obs, p < .05"),
    Line2D([0],[0], marker="o", color="#222222", markerfacecolor="white",
           markeredgecolor="#222222", markersize=5, linewidth=1.2,
           label="Obs, p >= .05"),
]
ax.legend(handles=legend_handles, loc="upper center", bbox_to_anchor=(0.5, -0.13),
          ncol=2, frameon=False, handlelength=1.6, columnspacing=1.2,
          handletextpad=0.5, labelspacing=0.4)

plt.subplots_adjust(left=0.20, right=0.78, top=0.86, bottom=0.18)

FIGURES.mkdir(parents=True, exist_ok=True)
fig.savefig(FIGURES / "Figure 2.png", dpi=300)
fig.savefig(FIGURES / "Figure 2.pdf")

quantiles = (0.025, 0.25, 0.5, 0.75, 0.975)
table = pd.DataFrame([
    {"exposure": exposure, "group": group, "age_related_diseases": int(OBSERVED[key]["n_ard"]), "other_diseases": int(OBSERVED[key]["n_non"]),
     "observed_SES": OBSERVED[key]["ses"], "p": OBSERVED[key]["p"], "permutations": len(DATA[key]),
     **{f"null_{100 * q:g}%": np.quantile(DATA[key], q) for q in quantiles}}
    for key, exposure, group in ROWS])
table.to_csv(FIGURES / "Figure 2.data.csv", index=False, lineterminator="\n")
print(table.to_string(index=False))

LEGEND = (
    "Test of age-related diseases against other diseases for GLP1R. Violins show the permutation distribution of the "
    "standardized test statistic for T2D-scaled GLP1R (blue) and for GLP1R expression in blood (beige), in both sexes "
    "(Pan-UKB), men and women (Neale lab) of UK Biobank. Circles show the observed values, open if P \u2265 0.05 and filled if "
    "P < 0.05; the dashed line is the mean of the permutations. The test statistic T_G is the sum over the age-related "
    "diseases of sign(\u03b2) \u00d7 \u2212log\u2081\u2080 P, weighted by 1/SE\u00b2, among the diseases that pass at least six robustness "
    "checks; negative values are effects in the protective direction. It is standardized with the mean and standard "
    "deviation of {n:,} permutations of the age-related label (SES, standardized enrichment score). P values are two-sided "
    "and come from the permutations, without correction for the six tests. Age-related and other diseases tested: {counts}."
)
names = {"GLP1R (T2D Path)": "T2D-scaled", "GLP1R Expression": "expression"}
counts = "; ".join(
    names[exposure] + ", " + ", ".join(f"{r.group.lower()} {r.age_related_diseases} and {r.other_diseases}" for r in rows.itertuples())
    for exposure, rows in table.groupby("exposure", sort=False))
counts = counts.replace("both ", "both sexes ").replace(" male", " men").replace("female", "women")
assert table.permutations.nunique() == 1
(FIGURES / "Figure 2.legend.txt").write_text(LEGEND.format(n=table.permutations.iloc[0], counts=counts) + "\n", encoding="utf-8", newline="\n")
