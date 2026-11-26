#!/usr/bin/env python3
"""Generate publication panels for the Flatiron ProtGPS ASD variant project.

Inputs: original condensate_predictions CSV, not old exported figure tables.
Unit of analysis: one INPUT ROW (typically a variant-transcript pair), NOT
necessarily a distinct genetic variant. All main panels use the same
consequence and known-ASD inclusion rule; Figure 2 denominators additionally
require >=1 finite reference/mutant score pair.

Run:
  python Preprint_figures.py --input /path/to/private/predictions.csv
  python Preprint_figures.py --input /path/to/private/predictions.csv --threshold 0.5 --output preprint_figures_final

Dependencies: numpy, pandas, matplotlib, scipy, statsmodels.
"""
from __future__ import annotations

import argparse
import json
import math
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")  # safe for headless Remote SSH sessions
import matplotlib.pyplot as plt
import matplotlib as mpl
import numpy as np
import pandas as pd
from scipy.stats import ttest_ind_from_stats
from statsmodels.stats.multitest import multipletests

# --------------------------- CHANGE THESE HERE ---------------------------- #
INPUT_CSV = Path("condensates_final_WITH_SPID.csv")
OUTPUT_DIR = Path("preprint_figures_v4")
HIGH_IMPACT_ABS_DIFF_THRESHOLD = 0.5  # STRICT: max(abs(mutant - reference)) > threshold
CHUNKSIZE = 2_000
DPI = 300
SCATTER_SEED = 7
# ------------------------------------------------------------------------- #

COMPARTMENT_CLASSES = [
    "nuclear_speckle", "p-body", "pml-body", "post_synaptic_density",
    "stress_granule", "chromosome", "nucleolus", "nuclear_pore_complex",
    "cajal_body", "rna_granule", "cell_junction", "transcriptional",
]
VARIANT_TYPES = [
    "missense_variant", "frameshift_variant", "stop_gained", "inframe_deletion",
    "splice_donor_variant", "inframe_insertion", "start_lost", "stop_lost",
    "protein_altering_variant", "splice_acceptor_variant",
]
FIG2B_TYPES = [
    "missense_variant", "frameshift_variant", "stop_gained", "inframe_deletion",
]
GROUPS = ["Sibling", "Proband"]
# Cohesive print-friendly palette: one blue for pooled distributions,
# blue/red only when comparing siblings and probands.
PRIMARY_BLUE = "#4679A8"
GROUP_COLORS = {"Sibling": PRIMARY_BLUE, "Proband": "#CC6464"}
GRID_COLOR = "#E6E9ED"
INK_COLOR = "#242930"
VARIANT_PALETTE = [
    "#4679A8", "#E58A59", "#54A774", "#B47F9F", "#817DB7",
    "#CEAB4B", "#C76B83", "#72AAB1", "#8C9D54", "#999999",
]

CONSEQUENCE_LABELS = {
    "missense_variant": "Missense", "frameshift_variant": "Frameshift",
    "stop_gained": "Stop gained", "inframe_deletion": "In-frame deletion",
    "splice_donor_variant": "Splice donor", "inframe_insertion": "In-frame insertion",
    "start_lost": "Start lost", "stop_lost": "Stop lost",
    "protein_altering_variant": "Protein altering",
    "splice_acceptor_variant": "Splice acceptor",
}
COMPARTMENT_LABELS = {
    "nuclear_speckle": "Nuclear speckle", "p-body": "P-body",
    "pml-body": "PML body", "post_synaptic_density": "Post-synaptic density",
    "stress_granule": "Stress granule", "chromosome": "Chromosome",
    "nucleolus": "Nucleolus", "nuclear_pore_complex": "Nuclear pore complex",
    "cajal_body": "Cajal body", "rna_granule": "RNA granule",
    "cell_junction": "Cell junction", "transcriptional": "Transcriptional",
}
# Preserve the PML column spelling in the original prediction CSV.
CSV_COLUMN_FIXES = {"pml-body": "pml-bdoy"}


def score_column(condensate: str, which: str) -> str:
    c = CSV_COLUMN_FIXES.get(condensate, condensate).upper()
    return f"{c}_{which}_Score"


REF_COLS = [score_column(c, "Reference") for c in COMPARTMENT_CLASSES]
MUT_COLS = [score_column(c, "Mutated") for c in COMPARTMENT_CLASSES]
USE_COLS = ["Consequence", "asd", *REF_COLS, *MUT_COLS]


def clean_group(raw: pd.Series) -> np.ndarray:
    s = raw.astype("string").str.strip().str.lower()
    g = np.full(len(s), -1, dtype=np.int8)
    g[s.isin(["false", "0", "0.0", "f", "no", "n", "sibling", "control",
                 "healthy sibling", "nonasd", "non-asd"]).to_numpy()] = 0
    g[s.isin(["true", "1", "1.0", "t", "yes", "y", "proband", "patient",
                 "asd"]).to_numpy()] = 1
    return g


def set_style() -> None:
    """Shared journal-style typography, axes, and legend conventions."""
    mpl.rcParams.update({
        "figure.dpi": 120,
        "savefig.dpi": DPI,
        "font.family": "DejaVu Sans",
        "font.size": 8.6,
        "axes.titlesize": 9.6,
        "axes.labelsize": 8.6,
        "xtick.labelsize": 7.6,
        "ytick.labelsize": 7.6,
        "legend.fontsize": 8.0,
        "axes.edgecolor": INK_COLOR,
        "axes.labelcolor": INK_COLOR,
        "text.color": INK_COLOR,
        "xtick.color": INK_COLOR,
        "ytick.color": INK_COLOR,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.7,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.axisbelow": True,
        "legend.frameon": False,
    })


def clean_axes(ax: plt.Axes, grid_axis: str = "x") -> None:
    ax.grid(axis=grid_axis, color=GRID_COLOR, linewidth=0.65)
    ax.set_axisbelow(True)
    ax.tick_params(length=3.0)


def title_panel(ax: plt.Axes, title: str, letter: str) -> None:
    ax.set_title(title, loc="left", weight="semibold", pad=11)
    annotate_panel(ax, letter)


def save_figure(fig: plt.Figure, out: Path, name: str) -> None:
    for ext in ("pdf", "png"):
        target = out / f"{name}.{ext}"
        fig.savefig(target, dpi=DPI, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved {name}.pdf/.png")


def annotate_panel(ax: plt.Axes, label: str) -> None:
    ax.text(-0.085, 1.065, label, transform=ax.transAxes,
            fontsize=11, weight="bold", va="bottom", ha="right")


def read_predictions(path: Path, chunksize: int) -> dict:
    if not path.is_file():
        raise FileNotFoundError(f"Input CSV not found: {path}")
    header = set(pd.read_csv(path, nrows=0).columns)
    missing = [c for c in USE_COLS if c not in header]
    if missing:
        raise ValueError("Missing required columns: " + ", ".join(missing))

    count_seen = 0
    count_known_type = 0
    count_known_group = 0
    count_eligible = 0
    count_missing_all_scores = 0
    parts_type, parts_group, parts_abs, parts_signed = [], [], [], []
    parts_max, parts_argmax, parts_eligible = [], [], []

    type_lookup = {name: i for i, name in enumerate(VARIANT_TYPES)}
    for chunk_i, chunk in enumerate(pd.read_csv(
            path, usecols=USE_COLS, chunksize=chunksize, low_memory=False), 1):
        count_seen += len(chunk)
        variant = chunk["Consequence"].astype("string").str.strip()
        variant_ok = variant.isin(VARIANT_TYPES).to_numpy()
        count_known_type += int(variant_ok.sum())
        group = clean_group(chunk["asd"])
        include = variant_ok & (group >= 0)
        count_known_group += int(include.sum())
        if not include.any():
            continue

        kept = chunk.loc[include]
        consequence_idx = variant.loc[include].map(type_lookup).to_numpy(dtype=np.int8)
        group_idx = group[include]
        # float32 avoids large memory spikes, consistent with original notebook.
        ref = kept[REF_COLS].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=np.float32)
        mut = kept[MUT_COLS].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=np.float32)
        with np.errstate(invalid="ignore", over="ignore"):
            signed = mut - ref
            absdiff = np.abs(signed)
        valid = np.isfinite(absdiff)
        absdiff[~valid] = np.nan
        signed[~valid] = np.nan
        eligible = valid.any(axis=1)
        argmax = np.where(valid, absdiff, -np.inf).argmax(axis=1)
        maxdiff = np.take_along_axis(
            np.where(valid, absdiff, -np.inf), argmax[:, None], axis=1
        )[:, 0]
        maxdiff[~eligible] = np.nan
        argmax = argmax.astype(np.int8)
        argmax[~eligible] = -1
        count_eligible += int(eligible.sum())
        count_missing_all_scores += int((~eligible).sum())

        parts_type.append(consequence_idx)
        parts_group.append(group_idx)
        parts_signed.append(signed)
        parts_abs.append(absdiff)
        parts_max.append(maxdiff)
        parts_argmax.append(argmax)
        parts_eligible.append(eligible)
        if chunk_i % 50 == 0:
            print(f"Read {count_seen:,} input rows; kept {count_known_group:,}", flush=True)

    if count_known_group == 0:
        raise ValueError("No rows have a listed variant consequence and parseable ASD group.")
    data = {
        "type": np.concatenate(parts_type),
        "group": np.concatenate(parts_group),
        "signed": np.concatenate(parts_signed),
        "abs": np.concatenate(parts_abs),
        "max": np.concatenate(parts_max),
        "argmax": np.concatenate(parts_argmax),
        "eligible": np.concatenate(parts_eligible),
        "audit": {
            "Input_rows": count_seen,
            "Rows_with_listed_consequence": count_known_type,
            "Rows_with_listed_consequence_and_known_group": count_known_group,
            "Rows_with_at_least_one_valid_score_pair": count_eligible,
            "Retained_rows_missing_all_valid_score_pairs": count_missing_all_scores,
            "Other_rows_excluded": count_seen - count_known_group,
        },
    }
    return data


def make_tables(d: dict, out: Path, threshold: float) -> dict:
    t, g, eligible, am = d["type"], d["group"], d["eligible"], d["max"]
    high = eligible & (am > threshold)
    d["high"] = high
    audit = d["audit"]
    audit["High_impact_rows_max_abs_diff_strictly_greater_than_threshold"] = int(high.sum())
    audit["Threshold"] = threshold
    audit["High_impact_fraction_of_prediction_eligible_rows"] = (
        float(high.sum() / eligible.sum()) if eligible.sum() else np.nan
    )
    pd.DataFrame([audit]).to_csv(out / "dataset_and_high_impact_summary.csv", index=False)

    pooled_counts = np.bincount(t, minlength=len(VARIANT_TYPES))
    total = len(t)
    rows = []
    dist_rows = []
    by_group_rows = []
    for i, vt in enumerate(VARIANT_TYPES):
        base = t == i
        n = int(base.sum())
        valid_n = int((base & eligible).sum())
        high_n = int((base & high).sum())
        rows.append({"Consequence": vt, "Label": CONSEQUENCE_LABELS[vt],
                     "Total_Analyzable_Rows": n, "Pct_Of_All_Analyzable_Rows": 100 * n / total,
                     "Rows_With_Valid_Scores": valid_n, "HighImpact_N": high_n,
                     "HighImpact_Pct_Of_Valid_Score_Rows":
                         100 * high_n / valid_n if valid_n else np.nan,
                     "Threshold_Strict_Greater_Than": threshold})
        for j, group_name in enumerate(GROUPS):
            group_base = base & (g == j)
            group_n = int(group_base.sum())
            valid_group = int((group_base & eligible).sum())
            high_group = int((group_base & high).sum())
            by_group_rows.append({
                "Consequence": vt, "Group": group_name,
                "N_Rows": group_n, "N_With_Valid_Scores": valid_group,
                "HighImpact_N": high_group,
                "HighImpact_Percent_Of_Valid_Score_Rows":
                    100 * high_group / valid_group if valid_group else np.nan,
            })
        for comp_i, comp in enumerate(COMPARTMENT_CLASSES):
            comp_n = int((base & high & (d["argmax"] == comp_i)).sum())
            dist_rows.append({
                "Consequence": vt, "Condensate": comp,
                "N_HighImpact_In_Condensate": comp_n,
                "N_HighImpact_In_Consequence": high_n,
                "Fraction_Of_HighImpact_In_Consequence":
                    comp_n / high_n if high_n else np.nan,
                "Percent_Of_HighImpact_In_Consequence":
                    100 * comp_n / high_n if high_n else np.nan,
            })
    bytype = pd.DataFrame(rows)
    dist = pd.DataFrame(dist_rows)
    bygroup = pd.DataFrame(by_group_rows)
    bytype.to_csv(out / "figure1A_and_figure2A_counts_rates.csv", index=False)
    bygroup.to_csv(out / "high_impact_counts_by_group_and_consequence.csv", index=False)
    dist.to_csv(out / "figure2B_condensate_distribution_all_consequences.csv", index=False)
    return {"bytype": bytype, "bygroup": bygroup, "dist": dist}


def plot_fig1a(tables: dict, out: Path) -> None:
    """Figure 1A: show composition, not a redundant count for every bar."""
    df = tables["bytype"]
    y = np.arange(len(df))
    values = df["Pct_Of_All_Analyzable_Rows"].to_numpy(float)
    fig, ax = plt.subplots(figsize=(8.2, 4.65))
    bars = ax.barh(y, values, height=.62, color=PRIMARY_BLUE)
    ax.set_yticks(y, df["Label"])
    ax.invert_yaxis()
    ax.set_xlim(0, 100)
    for bar, p in zip(bars, values):
        pct_text = "<0.1%" if 0 < p < .1 else f"{p:.1f}%"
        ax.text(max(p + 1, 1.25), bar.get_y() + bar.get_height()/2,
                pct_text, va="center", fontsize=7.6)
    ax.set_xlabel("Variant–transcript observations (%)")
    clean_axes(ax, "x")
    title_panel(ax, "Overall variant consequence distribution", "A")
    fig.tight_layout(pad=1.2)
    save_figure(fig, out, "Figure1A_overall_variant_consequences")


def plot_fig1b(d: dict, out: Path, compartment: str = "chromosome") -> None:
#def plot_fig1b(d: dict, out: Path) -> None:
    """All chromosome observations; original multi-colored design, refined."""
    rng = np.random.default_rng(SCATTER_SEED)
    fig, ax = plt.subplots(figsize=(9.25, 4.95))
    #comp = COMPARTMENT_CLASSES.index("chromosome")
    comp = COMPARTMENT_CLASSES.index(compartment)
    label = COMPARTMENT_LABELS[compartment]

    vals_by_type = [d["abs"][d["type"] == i, comp] for i in range(len(VARIANT_TYPES))]
    vals_by_type = [a[np.isfinite(a)] for a in vals_by_type]
    bp = ax.boxplot([a if a.size else np.array([np.nan]) for a in vals_by_type],
                    positions=np.arange(len(VARIANT_TYPES)), widths=.59,
                    patch_artist=True, showfliers=False,
                    medianprops={"color": INK_COLOR, "linewidth": 1.0},
                    whiskerprops={"color": INK_COLOR, "linewidth": .72},
                    capprops={"color": INK_COLOR, "linewidth": .72},
                    boxprops={"color": INK_COLOR, "linewidth": .65})
    for i, patch in enumerate(bp["boxes"]):
        patch.set_facecolor(VARIANT_PALETTE[i]); patch.set_alpha(.72)
    for i, vals in enumerate(vals_by_type):
        if not vals.size:
            continue
        x = i + rng.uniform(-.27, .27, size=len(vals))
        ax.scatter(x, vals, s=2.0, alpha=.16, color=VARIANT_PALETTE[i],
                   linewidths=0, rasterized=True, zorder=2)
    ax.set_xticks(np.arange(len(VARIANT_TYPES)),
                  [CONSEQUENCE_LABELS[v] for v in VARIANT_TYPES],
                  rotation=35, ha="right")

    ax.set_ylabel("Absolute change in predicted localization score |Δ|")
    #ax.set_ylabel("Absolute change in chromosome localization score  |Δ|")
    ax.set_xlabel("Variant consequence")
    ax.set_xlim(-.6, len(VARIANT_TYPES)-.4)
    ax.set_ylim(0, 1.02)
    
    clean_axes(ax, "y")
    #title_panel(ax, f"{label} localization changes by variant consequence", "B")
    #title_panel(ax, "Chromosome localization changes by variant consequence", "B")
    ax.set_title(f"{label} localization changes by variant consequence", loc="left", weight="semibold",pad=11,)
    fig.tight_layout(pad=1.2)
    save_figure(fig, out, f"localization_{compartment}_all_types_ALL_points")
    #save_figure(fig, out, "Figure1B_chromosome_all_types_ALL_points")


def plot_fig2a(tables: dict, threshold: float, out: Path) -> None:
    """Counts AND rates are shown here because Natalie requested both."""
    df = tables["bytype"]
    y = np.arange(len(df))
    pct = df["HighImpact_Pct_Of_Valid_Score_Rows"].to_numpy(float)
    n = df["HighImpact_N"].to_numpy(int)
    den = df["Rows_With_Valid_Scores"].to_numpy(int)
    fig, ax = plt.subplots(figsize=(8.2, 4.95))
    ax.barh(y, np.nan_to_num(pct), color=PRIMARY_BLUE, height=.62)
    ax.set_yticks(y, df["Label"])
    ax.invert_yaxis()
    ax.set_xlim(0, 100)
    for yi, (p, count, total) in enumerate(zip(pct, n, den)):
        # The only main figure with numerator and denominator labels.
        label = f"{p:.1f}%  ({count:,}/{total:,})" if np.isfinite(p) else f"n/a ({count:,}/{total:,})"
        if np.isfinite(p) and p >= 65:
            ax.text(p - 1, yi, label, ha="right", va="center",
                    fontsize=7.35, color="white", weight="medium")
        else:
            ax.text((p if np.isfinite(p) else 0) + 1.1, yi, label,
                    ha="left", va="center", fontsize=7.35)
    ax.set_xlabel(f"Observations exceeding max |Δ| > {threshold:g} within each consequence (%)")
    clean_axes(ax, "x")
    title_panel(ax, "High-impact observations by variant consequence", "A")
    fig.tight_layout(pad=1.2)
    save_figure(fig, out, "Figure2A_high_impact_counts_and_percentages")


def plot_fig2b(tables: dict, threshold: float, out: Path) -> None:
    """Pooled groups, four consequence classes in a 2 × 2 grid."""
    df = tables["dist"]
    order = [
        "cell_junction", "p-body", "chromosome", "nucleolus",
        "post_synaptic_density", "stress_granule",
        "nuclear_pore_complex", "nuclear_speckle",
        "pml-body", "rna_granule", "transcriptional", "cajal_body",
    ]

    fig, axes = plt.subplots(
        2, 2,
        figsize=(12, 8),
        sharex=True,
        sharey=True,
        layout="constrained",
    )

    visible = df[df["Consequence"].isin(FIG2B_TYPES)]
    values_max = visible["Percent_Of_HighImpact_In_Consequence"].max()
    xmax = (
        min(100, max(10, 5 * math.ceil(values_max * 1.20 / 5)))
        if np.isfinite(values_max)
        else 100
    )

    for ax, consequence in zip(axes.flat, FIG2B_TYPES):
        sub = (
            df[df["Consequence"] == consequence]
            .set_index("Condensate")
            .reindex(order)
        )
        percentages = sub["Percent_Of_HighImpact_In_Consequence"].to_numpy(float)
        counts = sub["N_HighImpact_In_Condensate"].fillna(0).to_numpy(int)
        total = int(sub["N_HighImpact_In_Consequence"].fillna(0).max())
        positions = np.arange(len(order))

        ax.barh(
            positions,
            np.nan_to_num(percentages),
            height=0.67,
            color=PRIMARY_BLUE,
        )
        ax.set_yticks(
            positions,
            [COMPARTMENT_LABELS[c] for c in order],
        )
        ax.set_xlim(0, xmax)

        for position, percentage, count in zip(
            positions, percentages, counts
        ):
            if count > 0 and np.isfinite(percentage):
                ax.text(
                    percentage + xmax * 0.012,
                    position,
                    f"{percentage:.1f}%",
                    va="center",
                    fontsize=7,
                )

        ax.set_title(
            f"{CONSEQUENCE_LABELS[consequence]} (n = {total:,})",
            loc="left",
            pad=9,
            weight="semibold",
            fontsize=9,
        )
        clean_axes(ax, "x")

    # Shared y-axis: invert once to put cell junction at the top.
    axes[0, 0].invert_yaxis()

    fig.supxlabel(
        "Share of higher-impact observations within each consequence (%)"
    )
    fig.suptitle("B", x=0.02, ha="left", fontsize=14, weight="bold")

    save_figure(
        fig,
        out,
        "Figure2B_high_impact_condensate_fractions_pooled",
    )


def plot_fig3a_option1(d: dict, out: Path) -> None:
    """Original detailed option: all points, consequence-stratified groups for chromosome/P-body.

    Reuses the small float32 arrays returned by read_predictions; unlike the
    previous v4 draft, never concatenates a large pandas DataFrame.
    """
    from matplotlib.patches import Patch

    consequences = [
        "missense_variant", "frameshift_variant", "stop_gained",
        "inframe_deletion", "inframe_insertion", "start_lost",
    ]
    consequence_indices = [VARIANT_TYPES.index(v) for v in consequences]
    fig, axes = plt.subplots(1, 2, figsize=(13.0, 5.15), sharey=True)
    rng = np.random.default_rng(SCATTER_SEED + 10)
    xs = np.arange(len(consequences), dtype=float)
    offsets = [-.18, .18]
    bar_width = .31

    for ax, comp in zip(axes, ["chromosome", "p-body"]):
        comp_idx = COMPARTMENT_CLASSES.index(comp)
        positions, series, color_order = [], [], []
        for ti, x in zip(consequence_indices, xs):
            for gi in [0, 1]:  # sibling first, proband second
                vals = d["abs"][(d["type"] == ti) & (d["group"] == gi), comp_idx]
                vals = vals[np.isfinite(vals)]
                pos = x + offsets[gi]
                positions.append(pos)
                series.append(vals if vals.size else np.array([np.nan]))
                color_order.append(GROUP_COLORS[GROUPS[gi]])
                if vals.size:
                    ax.scatter(
                        pos + rng.uniform(-.09, .09, size=vals.size), vals,
                        s=2.0, alpha=.15, c=GROUP_COLORS[GROUPS[gi]],
                        edgecolors="none", rasterized=True, zorder=2,
                    )
        bp = ax.boxplot(
            series, positions=positions, widths=bar_width, patch_artist=True,
            showfliers=False,
            medianprops={"color": INK_COLOR, "linewidth": .95},
            whiskerprops={"color": INK_COLOR, "linewidth": .72},
            capprops={"color": INK_COLOR, "linewidth": .72},
            boxprops={"color": INK_COLOR, "linewidth": .65},
        )
        for patch, color in zip(bp["boxes"], color_order):
            patch.set_facecolor(color)
            patch.set_alpha(.75)
        ax.set_xticks(xs, [CONSEQUENCE_LABELS[v] for v in consequences],
                      rotation=32, ha="right")
        ax.set_xlim(-.62, len(consequences)-.4)
        ax.set_ylim(0, 1.02)
        ax.set_xlabel("Variant consequence")
        ax.set_title(COMPARTMENT_LABELS[comp], loc="left", pad=10,
                     weight="semibold")
        clean_axes(ax, "y")

    axes[0].set_ylabel("Absolute change in predicted localization score  |Δ|")
    axes[1].legend(
        handles=[Patch(facecolor=GROUP_COLORS[g], label=g) for g in GROUPS],
        ncol=2, loc="upper right", frameon=False,
    )
    annotate_panel(axes[0], "A")
    fig.suptitle("Proband versus sibling localization changes by consequence",
                 fontsize=10, weight="semibold", y=.995)
    fig.tight_layout(rect=(0, 0, 1, .96), pad=1.3, w_pad=2.8)
    save_figure(fig, out, "Figure3A_option1_detailed_chromosome_pbody")

def plot_fig3a_option2(d: dict, out: Path) -> None:
    """Paired boxplots, all observations used for quartiles, consistent group colors."""
    fig, ax = plt.subplots(figsize=(8.5, 5.75))
    y = np.arange(len(COMPARTMENT_CLASSES))
    positions, series, group_indices = [], [], []
    for i in range(len(COMPARTMENT_CLASSES)):
        for g in (0, 1):
            vals = d["abs"][d["group"] == g, i]
            vals = vals[np.isfinite(vals)]
            positions.append(i + (-.18 if g == 0 else .18))
            series.append(vals if vals.size else np.array([np.nan]))
            group_indices.append(g)
    bp = ax.boxplot(series, positions=positions, vert=False, widths=.29,
                    patch_artist=True, showfliers=False,
                    medianprops={"color": INK_COLOR, "linewidth":1.0},
                    boxprops={"linewidth":.65, "edgecolor":INK_COLOR},
                    whiskerprops={"linewidth":.7, "color":INK_COLOR},
                    capprops={"linewidth":.7, "color":INK_COLOR})
    for patch, g in zip(bp["boxes"], group_indices):
        patch.set_facecolor(GROUP_COLORS[GROUPS[g]])
        patch.set_alpha(.82)
    ax.set_yticks(y, [COMPARTMENT_LABELS[c] for c in COMPARTMENT_CLASSES])
    ax.invert_yaxis()
    # Absolute score changes are nonnegative: eliminate Matplotlib's negative padding.
    ax.set_xlim(left=0)
    ax.set_xlabel("Absolute change in predicted localization score  |Δ|")
    clean_axes(ax, "x")
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(facecolor=GROUP_COLORS[g], label=g) for g in GROUPS],
              ncol=2, loc="upper right")
    title_panel(ax, "Proband versus sibling localization changes", "A")
    fig.tight_layout(pad=1.2)
    save_figure(fig, out, "Figure3A_option2_group_absolute_changes_all_12_compartments")


def compute_welch_fdr(d: dict, out: Path) -> pd.DataFrame:
    rows = []
    # Match AnalysisPub_2.ipynb: across all 12 x 10 tests, NOT only displayed cells.
    for ci, c in enumerate(COMPARTMENT_CLASSES):
        for ti, vt in enumerate(VARIANT_TYPES):
            stats = {}
            for gi, group in enumerate(GROUPS):
                mask = (d["type"] == ti) & (d["group"] == gi)
                vals = d["signed"][mask, ci].astype(np.float64)
                #vals = d["abs"][mask, ci].astype(np.float64)
                vals = vals[np.isfinite(vals)]
                stats[group] = (len(vals), float(vals.mean()) if len(vals) else np.nan,
                                float(vals.std(ddof=1)) if len(vals) >= 2 else np.nan)
            ns, ms, ss = stats["Sibling"]
            np_, mp, sp = stats["Proband"]
            t_value = p = np.nan
            if ns >= 2 and np_ >= 2 and np.isfinite(ss) and np.isfinite(sp):
                if ss >= 1e-9 and sp >= 1e-9:
                    result = ttest_ind_from_stats(mean1=mp, std1=sp, nobs1=np_,
                                                  mean2=ms, std2=ss, nobs2=ns,
                                                  equal_var=False)
                    t_value, p = float(result.statistic), float(result.pvalue)
            rows.append({"Condensate":c, "Consequence":vt, "N_Sibling":ns,
                         "N_Proband":np_, "Mean_Sibling_signed":ms,
                         "Mean_Proband_signed":mp,
                         "Mean_Difference_ProbandMinusSibling":mp-ms,
                         "T_Statistic":t_value, "P_Value":p})
    tab = pd.DataFrame(rows)
    tab["FDR_BH_q"] = np.nan
    valid = np.isfinite(tab["P_Value"].to_numpy(float))
    if valid.any():
        tab.loc[valid, "FDR_BH_q"] = multipletests(tab.loc[valid, "P_Value"],
                                                   method="fdr_bh")[1]
    tab["FDR_Significant_0_05"] = tab["FDR_BH_q"] < .05
    tab.to_csv(out / "Figure3B_Welch_SIGNED_difference_BH_FDR_all_120_tests.csv", index=False)
    return tab


def qstars(q: float) -> str:
    if not np.isfinite(q): return ""
    if q < .001: return "***"
    if q < .01: return "**"
    if q < .05: return "*"
    return ""


def plot_fig3b(tests: pd.DataFrame, out: Path) -> None:
    """Six-column, publication-readable heatmap; BH correction unchanged.

    All valid tests for 12 compartments x 10 consequences are still performed
    in compute_welch_fdr. Only the six main categories shown in the original
    draft are displayed; untested or sparsely tested extra columns are omitted.
    """
    display_types = [
        "missense_variant", "frameshift_variant", "stop_gained",
        "inframe_deletion", "inframe_insertion", "start_lost",
    ]
    heat = tests.pivot(index="Condensate", columns="Consequence", values="FDR_BH_q")
    heat = heat.reindex(index=COMPARTMENT_CLASSES, columns=display_types)
    raw = heat.to_numpy(dtype=float)
    transformed = -np.log10(np.maximum(raw, 1e-12))
    transformed[~np.isfinite(raw)] = np.nan
    arr = np.ma.masked_invalid(transformed)

    cm = mpl.colormaps["Blues"].copy()
    cm.set_bad("#E6E6E6")  # Missing individual tests remain gray
    fig, ax = plt.subplots(figsize=(8.7, 6.45))
    vmax = max(2.0, min(12.0, float(np.nanmax(transformed)))) if np.isfinite(transformed).any() else 2.0
    im = ax.imshow(arr, cmap=cm, aspect="auto", interpolation="nearest", vmin=0, vmax=vmax)

    # Short multi-line labels fit at 0 degrees, as in the original draft.
    display_labels = [
        "Missense", "Frame-\nshift", "Stop\ngained",
        "In-frame\ndeletion", "In-frame\ninsertion", "Start\nlost",
    ]
    ax.set_xticks(np.arange(len(display_types)), display_labels, rotation=0, ha="center")
    ax.set_yticks(np.arange(len(COMPARTMENT_CLASSES)),
                  [COMPARTMENT_LABELS[c] for c in COMPARTMENT_CLASSES])
    ax.tick_params(axis="x", labelsize=10.4, pad=7)
    ax.tick_params(axis="y", labelsize=10.0, pad=6)
    ax.set_xticks(np.arange(-.5, len(display_types), 1), minor=True)
    ax.set_yticks(np.arange(-.5, len(COMPARTMENT_CLASSES), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=.8)
    ax.tick_params(which="minor", length=0)

    norm = mpl.colors.Normalize(vmin=0, vmax=vmax)
    for row in range(len(COMPARTMENT_CLASSES)):
        for col in range(len(display_types)):
            q = raw[row, col]
            stars = qstars(q)
            if not stars:
                continue
            rgb = cm(norm(transformed[row, col]))[:3]
            lum = .2126 * rgb[0] + .7152 * rgb[1] + .0722 * rgb[2]
            ax.text(col, row, stars, va="center", ha="center", fontsize=12.2,
                    color="white" if lum < .55 else INK_COLOR, weight="bold")

    cb = fig.colorbar(im, ax=ax, shrink=.91, pad=.024, fraction=.046)
    cb.ax.tick_params(labelsize=9.5)
    cb.set_label(r"$-\log_{10}(\mathrm{FDR\ q\ value})$", fontsize=10.5)
    ax.set_xlabel("Variant consequence", fontsize=11, labelpad=11)
    ax.set_ylabel("Compartment", fontsize=11, labelpad=10)
    ax.set_title("Proband versus sibling comparisons (Welch, BH-FDR)",
                 fontsize=12, loc="left", weight="semibold", pad=13)
    ax.text(-.11, 1.06, "B", transform=ax.transAxes, fontsize=14,
            weight="bold", va="bottom", ha="right")
    fig.text(.96, .025,
             "* q < 0.05   ** q < 0.01   *** q < 0.001   Gray = not tested",
             ha="right", fontsize=9, color="#555555")
    fig.tight_layout(rect=(0, .057, 1, 1), pad=1.2)
    save_figure(fig, out, "Figure3B_Welch_FDR_heatmap")


def write_notes(out: Path, csv: Path, threshold: float, d: dict, tests: pd.DataFrame) -> None:
    audit = d["audit"]
    sig = tests[tests["FDR_Significant_0_05"]].sort_values("FDR_BH_q")
    details = [f"- {r.Consequence} / {r.Condensate}: q={r.FDR_BH_q:.4g}, "
               f"mean(proband−sibling)={r.Mean_Difference_ProbandMinusSibling:.4g}"
               for r in sig.itertuples()]
    note = f"""# Flatiron ProtGPS preprint: figure-generation notes

## Source and classification
- Input CSV: `{csv}`
- Unit counted: **one input CSV row / variant–transcript prediction observation**, NOT verified unique genetic variants. If one variant appears across multiple transcripts, it may be counted more than once. Verify manuscript wording.
- Retained rows: specified 10 consequence classes AND parseable `asd` as Proband/Sibling. Unknown ASD rows are excluded from **all** figures for denominator consistency.
- Figure 1A proportions: within all retained rows, by consequence; exact counts are in CSV rather than on each bar. Figure 1B includes all retained rows with a finite *chromosome* score pair, each rendered as a dot.
- Figure 2: a row is score-eligible when at least one of the 12 reference/mutant prediction pairs is finite; max |Δ| calculated across available valid compartment scores. Higher-impact means **strictly > {threshold:g}**. Each high-impact row is assigned to exactly one compartment based on its maximum absolute difference (ties resolved in the original COMPARTMENT_CLASSES order).
- Figure 2A denominator: score-eligible rows of a given consequence, **not** all high-impact variants. Labels show high-impact/scored counts.
- Figure 2B denominator: all high-impact rows **within that consequence type**, pooled across Proband and Sibling. Shares sum to 100% for each consequence with at least one high-impact row. Four principal consequence panels are shown in blue with percentages only (N per panel); the CSV provides counts and percentages for all 10 consequence types.
- Figure 3A option 1: detailed chromosome and P-body boxplots (six major consequences), all valid observations plotted, Proband vs Sibling.
- Figure 3A option 2: each of 12 compartments, pooled across variant consequences, Proband versus Sibling; all observations used in box statistics, outlier markers intentionally suppressed.
- Figure 3B: tests mean **SIGNED** Δ = Mutated−Reference (not |Δ|), for 12 compartments × 10 consequences. Welch unequal-variance tests with BH-FDR across all valid tests. Not directly a significance test of Figure 3A's absolute score distributions.
- Statistical caveat: per-row tests assume independent observations. Repeated variant/transcript/gene observations could violate that assumption and should be evaluated before publication.

## Run accounting
"""
    for name, value in audit.items():
        note += f"- {name}: {value}\n"
    note += "\n## Significant Welch comparisons at BH q < 0.05\n"
    note += "\n".join(details) + "\n" if details else "None from this run.\n"
    note += "\n## What to ask Natalie\n- Verify 0.5 threshold (an outline email also mentioned 0.05).\n- Confirm whether the manuscript describes observations or deduplicated variants.\n- Approve pooled, four-panel Figure 2B and choose one of the two Figure 3A options.\n"
    (out / "README_results_and_denominators.md").write_text(note, encoding="utf-8")


def main() -> None:
    p = argparse.ArgumentParser(description="Produce Flatiron ASD ProtGPS manuscript figure panels")
    p.add_argument("--input", type=Path, default=INPUT_CSV, help="Source CSV with original model predictions")
    p.add_argument("--output", type=Path, default=OUTPUT_DIR, help="Where to save figure PDF/PNG and tables")
    p.add_argument("--threshold", type=float, default=HIGH_IMPACT_ABS_DIFF_THRESHOLD,
                   help="High-impact criterion is strictly max(abs(delta)) > threshold")
    p.add_argument("--chunksize", type=int, default=CHUNKSIZE)
    args = p.parse_args()
    if args.chunksize < 1 or not np.isfinite(args.threshold) or args.threshold < 0:
        p.error("chunksize must be >=1 and threshold must be a finite nonnegative number")
    args.output.mkdir(parents=True, exist_ok=True)
    set_style()
    print("Input:", args.input)
    print("Output:", args.output.resolve())
    print("Higher-impact definition: max absolute change STRICTLY >", args.threshold)
    d = read_predictions(args.input, args.chunksize)
    tables = make_tables(d, args.output, args.threshold)
    tests = compute_welch_fdr(d, args.output)
    plot_fig1a(tables, args.output)
    for compartment in COMPARTMENT_CLASSES:
        plot_fig1b(d, args.output, compartment)
        #plot_fig1b(d, args.output)
    plot_fig2a(tables, args.threshold, args.output)
    plot_fig2b(tables, args.threshold, args.output)
    plot_fig3a_option1(d, args.output)
    plot_fig3a_option2(d, args.output)
    plot_fig3b(tests, args.output)
    write_notes(args.output, args.input, args.threshold, d, tests)
    print("\nCounts for Natalie's requested results:")
    print(pd.read_csv(args.output / "dataset_and_high_impact_summary.csv").to_string(index=False))
    print("\nBy consequence (Figure 2A):")
    print(tables["bytype"][["Label", "Rows_With_Valid_Scores", "HighImpact_N",
                            "HighImpact_Pct_Of_Valid_Score_Rows"]].to_string(index=False))
    print("\nFinished. See README_results_and_denominators.md for interpretation and caveats.")


if __name__ == "__main__":
    main()

