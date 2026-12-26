"""Figure 5: share of diseases per disease category (GBD level 2) with a nominally significant effect of GLP1R.

Rows are both sexes, women and men; columns are the T2D-scaled, expression and BMI-scaled instruments. Each bar shows the
diseases with P < 0.05 that go in the risk or in the protective direction, among the diseases that pass the robustness checks
of that run. Categories with at least four such diseases are shown, in the order of the T2D-scaled results of the same row;
the number beside a label is the number of diseases in the T2D-scaled results. The values are read from the run folders
(volcano_recolor/BH/all__main.csv). Writes the figure (PNG and PDF) with its data and legend to
3-output/glp1r-expression/figures.
"""

from __future__ import annotations

import textwrap
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from runs import FIGURES, run_folder


# =============================================================
# CONFIG
# =============================================================

CSV_PATHS: Dict[str, Dict[str, str]] = {
    exposure: {group: str(run_folder(group, exposure) / "volcano_recolor" / "BH" / "all__main.csv")
               for group in ("both", "female", "male")}
    for exposure in ("expression", "bmi", "t2d")
}

# Which exposure defines the canonical y-axis order (per sex).
CANONICAL_EXPOSURE: str = "t2d"          # one of: "expression", "bmi", "t2d"

OUT_STEM: Path = FIGURES / "Figure 5 GLP1R_category_megaplot1_canonical_order"

LEGEND = (
    "Nominally significant effects of GLP1R by disease category. Bars show the share of diseases in each category of the "
    "Global Burden of Disease (GBD) study (level 2) with P < 0.05 in the risk direction (red) or in the protective direction "
    "(blue), and with P \u2265 0.05 (grey). Columns are the T2D-scaled, expression and BMI-scaled GLP1R instruments. Rows are "
    "both sexes (Pan-UKB), women and men (Neale lab) of UK Biobank. The diseases are those with a reported estimate: at "
    "least six robustness checks passed for the T2D-scaled and expression instruments; the BMI-scaled set is one variant, to "
    "which the checks do not apply. Categories with at least four such diseases in the T2D-scaled results are shown, in the "
    "order of these results, and n is the number of diseases in them. Rows without a bar have fewer than four diseases for "
    "that instrument. P values are two-sided, from inverse-variance-weighted Mendelian randomization (Wald ratio for the "
    "BMI-scaled variant), without correction for multiple testing."
)

EXPOSURE_LABELS: Dict[str, str] = {
    "expression": "Expression",
    "bmi":        "BMI",
    "t2d":        "T2D",
}
SEX_LABELS: Dict[str, str] = {
    "both":   "Both-Sexes",
    "female": "Female",
    "male":   "Male",
}
SEX_ORDER: List[str] = ["both", "female", "male"]

COLORS = {
    "Significant risk":        "#e31a1a",
    "Significant protective":  "#1f76b2",
    "Null (not significant)":  "#4b4b4b",
}
COL_ORDER = ["Significant risk", "Significant protective", "Null (not significant)"]

P_THRESHOLD = 0.05
LOG_P_THRESHOLD = -np.log10(P_THRESHOLD)
MIN_N = 4

MEGA_WIDTH_MM = 183
MEGA_MAX_HEIGHT_MM = 170
MEGA_FONTSIZE = 6
MEGA_BAR_HEIGHT = 0.80

MM_PER_IN = 25.4


# =============================================================
# DATA HELPERS
# =============================================================

def read_csv_robust(path: str) -> pd.DataFrame:
    last_err: Optional[Exception] = None
    for enc in ("utf-8", "utf-8-sig", "cp1252", "latin1"):
        try:
            return pd.read_csv(path, encoding=enc)
        except Exception as e:
            last_err = e
    assert last_err is not None
    raise last_err


def pick_col(df: pd.DataFrame, stripped_name: str) -> str:
    by_stripped: Dict[str, List[str]] = {}
    for c in df.columns:
        by_stripped.setdefault(c.strip(), []).append(c)
    if stripped_name not in by_stripped:
        raise KeyError(f"Column '{stripped_name}' not found.")
    if stripped_name in by_stripped[stripped_name]:
        return stripped_name
    return by_stripped[stripped_name][0]


def classify_nominal(logp, beta) -> str:
    if pd.isna(logp) or pd.isna(beta):
        return "Other / unmapped"
    if float(logp) > LOG_P_THRESHOLD:
        return "Significant protective" if float(beta) < 0 else "Significant risk"
    return "Null (not significant)"


def compute_summary(csv_path: str) -> pd.DataFrame:
    df = read_csv_robust(csv_path)
    cause_col = pick_col(df, "cause_level_2")
    logp_col  = pick_col(df, "logp")
    beta_col  = pick_col(df, "results_beta_ivw")

    d = df.copy()
    d[cause_col] = d[cause_col].astype("string").fillna("(Missing cause_level_2)")
    d[logp_col]  = pd.to_numeric(d[logp_col], errors="coerce")
    d[beta_col]  = pd.to_numeric(d[beta_col], errors="coerce")
    d["effect_bucket"] = [classify_nominal(lp, b) for lp, b in zip(d[logp_col], d[beta_col])]
    d = d.loc[d["effect_bucket"] != "Other / unmapped"].copy()

    counts = (d.groupby([cause_col, "effect_bucket"]).size()
              .rename("n").reset_index())
    pivot = counts.pivot_table(index=cause_col, columns="effect_bucket",
                               values="n", fill_value=0)
    for c in COL_ORDER:
        if c not in pivot.columns:
            pivot[c] = 0
    pivot = pivot[COL_ORDER]
    totals = pivot.sum(axis=1).astype(int)
    pivot  = pivot.loc[totals >= MIN_N]
    totals = totals.loc[totals >= MIN_N]
    prop = pivot.div(totals.replace(0, np.nan), axis=0) * 100
    return pd.DataFrame({
        "cause_level_2": pivot.index,
        "n_total": totals.values,
        "n_significant_risk":          pivot["Significant risk"].astype(int).values,
        "n_significant_protective":    pivot["Significant protective"].astype(int).values,
        "n_null_not_significant":      pivot["Null (not significant)"].astype(int).values,
        "prop_significant_risk_pct":         prop["Significant risk"].values,
        "prop_significant_protective_pct":   prop["Significant protective"].values,
        "prop_null_not_significant_pct":     prop["Null (not significant)"].values,
    })


def option_c_order(summary: pd.DataFrame) -> List[str]:
    df = summary.copy()
    df["net_risk"]  = df["prop_significant_risk_pct"] - df["prop_significant_protective_pct"]
    df["total_sig"] = df["prop_significant_risk_pct"] + df["prop_significant_protective_pct"]
    df["is_null"]   = (df["total_sig"] == 0).astype(int)
    df_sorted = df.sort_values(["is_null", "net_risk", "cause_level_2"],
                               ascending=[False, True, True]).reset_index(drop=True)
    return df_sorted["cause_level_2"].tolist()[::-1]


def reindex_to_order(summary: pd.DataFrame, order_top_to_bottom: List[str],
                     verbose: bool = False, tag: str = "") -> pd.DataFrame:
    present = set(summary["cause_level_2"].astype(str))
    target  = set(order_top_to_bottom)
    extra = sorted(present - target)
    if verbose and extra:
        print(f"[{tag}] dropped categories not in canonical order ({len(extra)}):")
        for c in extra:
            print(f"  - {c}")

    df_idx = summary.set_index("cause_level_2")
    df_fixed = df_idx.reindex(order_top_to_bottom)
    df_fixed["n_total"] = df_fixed["n_total"].fillna(0).astype(int)
    for c in ("n_significant_risk", "n_significant_protective", "n_null_not_significant"):
        if c in df_fixed.columns:
            df_fixed[c] = df_fixed[c].fillna(0).astype(int)
    for c in ("prop_significant_risk_pct",
              "prop_significant_protective_pct",
              "prop_null_not_significant_pct"):
        df_fixed[c] = df_fixed[c].fillna(0.0)
    return df_fixed.reset_index()


# =============================================================
# PLOTTING HELPERS
# =============================================================


def _plot_panel(
    ax,
    summary_top_to_bottom: pd.DataFrame,
    show_y_labels: bool,
    label_fmt: str,
    fontsize: int,
    show_x_label: bool,
    show_x_ticks: bool,
    label_legend: bool,
    bar_height: float,
    y_label_wrap: Optional[int] = None,
) -> None:
    df = summary_top_to_bottom[::-1].reset_index(drop=True)
    n_rows = len(df)
    y = np.arange(n_rows)
    left = np.zeros(n_rows)

    risk = df["prop_significant_risk_pct"].to_numpy()
    prot = df["prop_significant_protective_pct"].to_numpy()
    null = df["prop_null_not_significant_pct"].to_numpy()

    rl = "Significant risk" if label_legend else None
    pl = "Significant protective" if label_legend else None
    nl = "Null (not significant)" if label_legend else None

    ax.barh(y, risk, left=left, color=COLORS["Significant risk"],
            label=rl, height=bar_height, linewidth=0)
    left = left + risk
    ax.barh(y, prot, left=left, color=COLORS["Significant protective"],
            label=pl, height=bar_height, linewidth=0)
    left = left + prot
    ax.barh(y, null, left=left, color=COLORS["Null (not significant)"],
            label=nl, height=bar_height, linewidth=0)

    ax.set_xlim(0, 100)
    ax.set_ylim(-0.5, n_rows - 0.5)
    ax.tick_params(axis="both", labelsize=fontsize, length=2, pad=1)

    if show_y_labels:
        labels = []
        for cat, n in zip(df["cause_level_2"], df["n_total"].fillna(0).astype(int)):
            txt = label_fmt.format(cat=cat, n=int(n))
            if y_label_wrap is not None:
                txt = textwrap.fill(txt, width=y_label_wrap)
            labels.append(txt)
        ax.set_yticks(y)
        ax.set_yticklabels(labels, fontsize=fontsize)
    else:
        ax.set_yticks(y)
        ax.set_yticklabels([])

    if show_x_ticks:
        ax.set_xticks([0, 25, 50, 75, 100])
        if show_x_label:
            ax.set_xlabel("Proportion of outcomes (%)", fontsize=fontsize, labelpad=2)
    else:
        ax.set_xticks([])

    ax.grid(axis="x", linestyle="-", linewidth=0.3, alpha=0.35)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_linewidth(0.5)


def _add_shared_legend(fig, fontsize: int, y: float = 0.985) -> None:
    handles = [
        plt.Rectangle((0, 0), 1, 1, color=COLORS["Significant risk"]),
        plt.Rectangle((0, 0), 1, 1, color=COLORS["Significant protective"]),
        plt.Rectangle((0, 0), 1, 1, color=COLORS["Null (not significant)"]),
    ]
    labels = ["Significant risk", "Significant protective", "Null (not significant)"]
    fig.legend(handles, labels, loc="upper center",
               bbox_to_anchor=(0.5, y), ncol=3, frameon=False,
               handlelength=1.4, columnspacing=1.2, fontsize=fontsize)


# =============================================================
# MEGAPLOT 1: canonical order, rows=sex, cols=exposure
# =============================================================

def write_megaplot_canonical(
    summaries: Dict[str, Dict[str, pd.DataFrame]],
    canonical_orders: Dict[str, List[str]],
    exposure_col_order: List[str],
    out_stem: Path,
) -> None:
    fontsize  = MEGA_FONTSIZE
    width_in  = MEGA_WIDTH_MM      / MM_PER_IN
    height_in = MEGA_MAX_HEIGHT_MM / MM_PER_IN

    row_n = [len(canonical_orders[sex]) for sex in SEX_ORDER]

    # LEFT enlarged (~4 mm extra) so y-tick labels and rotated sex label do not collide.
    # WSPACE enlarged so adjacent x-tick numbers (100 and 0) do not overlap.
    LEFT, RIGHT = 0.310, 0.972
    TOP, BOTTOM = 0.895, 0.080
    HSPACE = 0.030
    WSPACE = 0.032

    col_w_ratios = [1.0, 1.0, 1.0]
    band_w = (RIGHT - LEFT) - WSPACE * (len(col_w_ratios) - 1)
    col_w = [band_w * w / sum(col_w_ratios) for w in col_w_ratios]

    band_h = (TOP - BOTTOM) - HSPACE * (len(row_n) - 1)
    row_h = [band_h * n / sum(row_n) for n in row_n]

    fig = plt.figure(figsize=(width_in, height_in))

    y = TOP
    axes_grid: List[List] = []
    for r_idx, sex in enumerate(SEX_ORDER):
        h = row_h[r_idx]
        y -= h
        row_axes: List = []
        x = LEFT
        for c_idx, exposure in enumerate(exposure_col_order):
            w = col_w[c_idx]
            ax = fig.add_axes([x, y, w, h])
            row_axes.append(ax)
            x += w + WSPACE
        axes_grid.append(row_axes)
        y -= HSPACE

    for r_idx, sex in enumerate(SEX_ORDER):
        order = canonical_orders[sex]
        for c_idx, exposure in enumerate(exposure_col_order):
            ax = axes_grid[r_idx][c_idx]
            summary = summaries[exposure][sex]
            df_re = reindex_to_order(summary, order, verbose=False,
                                     tag=f"mega1:{exposure}:{sex}")
            _plot_panel(
                ax, df_re,
                show_y_labels=(c_idx == 0),
                label_fmt="{cat} (n={n})",
                fontsize=fontsize,
                show_x_label=(r_idx == 2),
                show_x_ticks=True,
                label_legend=False,
                bar_height=MEGA_BAR_HEIGHT,
                y_label_wrap=48,
            )
            if r_idx == 0:
                ax.set_title(EXPOSURE_LABELS[exposure],
                             fontsize=fontsize + 1, pad=2)
            if c_idx == 0:
                pos = ax.get_position()
                fig.text(0.012, pos.y0 + pos.height / 2,
                         SEX_LABELS[sex],
                         rotation=90, ha="center", va="center",
                         fontsize=fontsize + 1, fontweight="bold")

    fig.suptitle("GLP1R Disease Effects by GBD Category (p < 0.05)",
                 fontsize=fontsize + 1, y=0.985)
    _add_shared_legend(fig, fontsize=fontsize, y=0.945)

    out_stem.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(f"{out_stem}.png", dpi=400)
    fig.savefig(f"{out_stem}.pdf")
    plt.close(fig)
    print(f"Wrote: {out_stem}.png")


# =============================================================
# DRIVER
# =============================================================

def main() -> None:
    summaries: Dict[str, Dict[str, pd.DataFrame]] = {
        exposure: {sex: compute_summary(path) for sex, path in sex_to_path.items()}
        for exposure, sex_to_path in CSV_PATHS.items()
    }
    canonical_orders: Dict[str, List[str]] = {
        sex: option_c_order(summaries[CANONICAL_EXPOSURE][sex]) for sex in SEX_ORDER
    }
    exposures = [CANONICAL_EXPOSURE] + [e for e in CSV_PATHS if e != CANONICAL_EXPOSURE]

    write_megaplot_canonical(
        summaries=summaries,
        canonical_orders=canonical_orders,
        exposure_col_order=exposures,
        out_stem=OUT_STEM,
    )

    shown = [
        reindex_to_order(summaries[exposure][sex], canonical_orders[sex], verbose=True, tag=f"{exposure}, {sex}")
        .assign(group=sex, exposure=exposure)
        for sex in SEX_ORDER for exposure in exposures
    ]
    data = pd.concat(shown, ignore_index=True)
    data = data[["group", "exposure"] + [c for c in data.columns if c not in ("group", "exposure")]]
    data.to_csv(f"{OUT_STEM}.data.csv", index=False, float_format="%.6g", lineterminator="\n")
    Path(f"{OUT_STEM}.legend.txt").write_text(LEGEND + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
