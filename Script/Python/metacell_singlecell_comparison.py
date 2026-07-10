#!/usr/bin/env python3
"""
metacell_singlecell_comparison.py

Compares cross-supported associations between metacells and singlecell CIRCE modes
for each dataset.

For each dataset, the comparison operates at two levels:
  - association level  : GHid_symbol pairs found in metacells / singlecell / both
  - gene level         : Jaccard similarity between the two GH sets for each gene
                         Jaccard(GH_meta(g), GH_sc(g)) ∈ [0, 1]
                         0 = completely different or found in only one mode
                         1 = identical GH element sets

Outputs (all in TMPResults/cross_dataset/metacell_singlecell_comparison/):
  summary_overlap.csv          — per-dataset association overlap statistics
  summary_overlap.png          — stacked bar with Jaccard annotation
  gene_consistency_violin.png  — distribution of gene-level Jaccard per dataset
  consistency_scatter.png      — connectivity vs. mode-consistency per dataset
  mode_specificity_heatmap.png — mode-discordant genes across datasets
  gene_consistency.csv         — per-gene, per-dataset mode comparison table

Snakemake interface
-------------------
input.metacells   : unique_conserved_associations.csv per dataset, metacells mode
input.singlecell  : unique_conserved_associations.csv per dataset, singlecell mode
output.*          : individual output file paths
params.datasets   : list of dataset names (same order as input files)
"""

import argparse
import logging
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns
import warnings
warnings.filterwarnings("ignore")

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(name)s] %(levelname)s: %(message)s",
)
log = logging.getLogger("metacell_singlecell_comparison")

CUSTOM_COLORS = ["#931D39", "#F20152", "#FE4684", "#FE90B5", "#FFB5CE"]
# Mode-specific colour scheme (used consistently across plots)
COL_META    = "#F20152"   # metacells-only
COL_BOTH    = "#931D39"   # shared
COL_SC      = "#4A90D9"   # singlecell-only
COL_ABSENT  = "#D9D9D9"   # not found in either mode

sns.set_style("whitegrid")


# ── Parameter handling ────────────────────────────────────────────────────────

def _get_params():
    try:
        _ = snakemake
        datasets = list(snakemake.params.datasets)
        meta_files = list(snakemake.input.metacells)
        sc_files   = list(snakemake.input.singlecell)
        meta_map = {ds: meta_files[i] for i, ds in enumerate(datasets)}
        sc_map   = {ds: sc_files[i]   for i, ds in enumerate(datasets)}
        return dict(
            datasets=datasets,
            meta_map=meta_map,
            sc_map=sc_map,
            out_summary_csv    = snakemake.output.summary_csv,
            out_summary_bar    = snakemake.output.summary_bar,
            out_violin         = snakemake.output.violin,
            out_scatter        = snakemake.output.scatter,
            out_specificity    = snakemake.output.specificity,
            out_gene_table     = snakemake.output.gene_table,
        )
    except NameError:
        pass

    p = argparse.ArgumentParser(description="Metacells vs singlecell cross-supported association comparison")
    p.add_argument("--datasets",       nargs="+", required=True)
    p.add_argument("--tmpresults-dir", default="TMPResults/")
    p.add_argument("--results-dir",    default="TMPResults/cross_dataset/metacell_singlecell_comparison/")
    a = p.parse_args()

    base = a.tmpresults_dir.rstrip("/")
    meta_map = {ds: f"{base}/{ds}/metacells/associations/unique_conserved_associations.csv"
                for ds in a.datasets}
    sc_map   = {ds: f"{base}/{ds}/singlecell/associations/unique_conserved_associations.csv"
                for ds in a.datasets}
    rd = Path(a.results_dir)
    return dict(
        datasets=a.datasets,
        meta_map=meta_map,
        sc_map=sc_map,
        out_summary_csv = str(rd / "summary_overlap.csv"),
        out_summary_bar = str(rd / "summary_overlap.png"),
        out_violin      = str(rd / "gene_consistency_violin.png"),
        out_scatter     = str(rd / "consistency_scatter.png"),
        out_specificity = str(rd / "mode_specificity_heatmap.png"),
        out_gene_table  = str(rd / "gene_consistency.csv"),
    )


# ── Data loading ──────────────────────────────────────────────────────────────

def _load_associations(path):
    """Return ({gene: set(GHids)}, set(association_strings)) from a CSV."""
    df = pd.read_csv(path)
    gene_gh = {}
    for gene, grp in df.groupby("symbol"):
        gene_gh[gene] = set(grp["GHid"].dropna())
    assoc_set = set(df["association"].dropna()) if "association" in df.columns else set()
    return gene_gh, assoc_set


# ── Per-dataset comparison ────────────────────────────────────────────────────

def compare_dataset(ds, meta_path, sc_path):
    """
    Full comparison between metacells and singlecell for one dataset.
    Returns a dict with association-level stats and a per-gene DataFrame.
    """
    meta_gh, meta_assoc = _load_associations(meta_path)
    sc_gh,   sc_assoc   = _load_associations(sc_path)

    # Association-level sets
    meta_only = meta_assoc - sc_assoc
    sc_only   = sc_assoc   - meta_assoc
    both      = meta_assoc & sc_assoc
    union     = meta_assoc | sc_assoc
    jaccard_assoc = len(both) / len(union) if union else 0.0

    # Gene-level Jaccard similarity
    all_genes = set(meta_gh) | set(sc_gh)
    gene_rows = []
    for gene in all_genes:
        m = meta_gh.get(gene, set())
        s = sc_gh.get(gene, set())
        u = m | s
        gene_jaccard = len(m & s) / len(u) if u else 0.0
        if m and s:
            category = "both"
        elif m:
            category = "meta_only"
        else:
            category = "sc_only"
        gene_rows.append({
            "dataset":       ds,
            "gene":          gene,
            "n_gh_meta":     len(m),
            "n_gh_sc":       len(s),
            "n_gh_shared":   len(m & s),
            "n_gh_total":    len(u),
            "gene_jaccard":  gene_jaccard,
            "mode_category": category,
        })

    gene_df = pd.DataFrame(gene_rows)

    return dict(
        n_meta=len(meta_assoc), n_sc=len(sc_assoc),
        n_meta_only=len(meta_only), n_sc_only=len(sc_only),
        n_both=len(both), n_union=len(union),
        jaccard_assoc=jaccard_assoc,
        gene_df=gene_df,
    )


# ── Plot 1: Per-dataset stacked bar ──────────────────────────────────────────

def plot_summary_bar(summary_df, out_path):
    """Stacked bar: metacells-only / shared / singlecell-only per dataset, Jaccard annotated."""
    ds_labels = [s.replace("10X_multiome_", "") for s in summary_df["dataset"]]
    x = np.arange(len(ds_labels))
    w = 0.55

    fig, ax = plt.subplots(figsize=(max(8, len(ds_labels) * 2), 6))

    b_meta = ax.bar(x, summary_df["n_meta_only"], w,
                    label="Metacells only", color=COL_META, alpha=0.85)
    b_both = ax.bar(x, summary_df["n_both"], w,
                    bottom=summary_df["n_meta_only"],
                    label="Shared (both modes)", color=COL_BOTH, alpha=0.85)
    b_sc   = ax.bar(x, summary_df["n_sc_only"], w,
                    bottom=summary_df["n_meta_only"] + summary_df["n_both"],
                    label="Singlecell only", color=COL_SC, alpha=0.85)

    # Annotate Jaccard above each bar
    for i, (_, row) in enumerate(summary_df.iterrows()):
        total = row["n_meta_only"] + row["n_both"] + row["n_sc_only"]
        ax.text(i, total + total * 0.02,
                f"J={row['jaccard_assoc']:.2f}",
                ha="center", va="bottom", fontsize=10, fontweight="bold")

    ax.set_xticks(x)
    ax.set_xticklabels(ds_labels, fontsize=11)
    ax.set_ylabel("Number of cross-supported associations", fontsize=12)
    ax.set_title(
        "Cross-supported associations — metacells vs. singlecell per dataset\n"
        "J = Jaccard similarity between the two mode sets",
        fontsize=12, fontweight="bold",
    )
    ax.legend(loc="upper right", fontsize=10)
    fig.tight_layout()
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    log.info("Saved: %s", out_path)


# ── Plot 2: Gene-level Jaccard violin ────────────────────────────────────────

def plot_violin(gene_df_all, out_path):
    """Violin + strip: distribution of gene-level Jaccard similarity per dataset."""
    gene_df_all = gene_df_all.copy()
    gene_df_all["dataset_short"] = gene_df_all["dataset"].str.replace("10X_multiome_", "")

    fig, ax = plt.subplots(figsize=(max(8, gene_df_all["dataset_short"].nunique() * 2.2), 6))

    order = sorted(gene_df_all["dataset_short"].unique())
    sns.violinplot(
        data=gene_df_all, x="dataset_short", y="gene_jaccard",
        order=order, palette=[COL_BOTH] * len(order),
        cut=0, inner=None, alpha=0.6, ax=ax,
    )
    sns.stripplot(
        data=gene_df_all, x="dataset_short", y="gene_jaccard",
        order=order, color="black", size=2, alpha=0.25, jitter=True, ax=ax,
    )

    # Median labels
    for i, ds in enumerate(order):
        med = gene_df_all.loc[gene_df_all["dataset_short"] == ds, "gene_jaccard"].median()
        ax.text(i, med + 0.02, f"{med:.2f}", ha="center", va="bottom",
                fontsize=9, fontweight="bold", color="white",
                bbox=dict(boxstyle="round,pad=0.2", facecolor=COL_BOTH, alpha=0.8))

    ax.set_xlabel("")
    ax.set_ylabel("Gene-level Jaccard similarity  (metacells vs. singlecell)", fontsize=11)
    ax.set_title(
        "Mode consistency per gene\n"
        "1 = identical GH sets in both modes,  0 = no overlap or found in only one mode",
        fontsize=11, fontweight="bold",
    )
    ax.set_ylim(-0.05, 1.1)
    fig.tight_layout()
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    log.info("Saved: %s", out_path)


# ── Plot 3: Connectivity vs. mode-consistency scatter ────────────────────────

def plot_scatter(gene_df_all, out_path, label_top=10):
    """
    One panel per dataset: connectivity (x) vs. gene-level Jaccard (y).
    Colored by mode category (both / meta-only / sc-only).
    """
    datasets = sorted(gene_df_all["dataset"].unique())
    n  = len(datasets)
    nc = min(n, 2)
    nr = int(np.ceil(n / nc))

    color_map = {"both": COL_BOTH, "meta_only": COL_META, "sc_only": COL_SC}
    label_map = {"both": "Both modes", "meta_only": "Metacells only",
                 "sc_only": "Singlecell only"}

    fig, axes = plt.subplots(nr, nc, figsize=(nc * 6.5, nr * 5.5), squeeze=False)

    for idx, ds in enumerate(datasets):
        ax  = axes[idx // nc][idx % nc]
        sub = gene_df_all[gene_df_all["dataset"] == ds].copy()
        ds_short = ds.replace("10X_multiome_", "")

        for cat, color in color_map.items():
            s = sub[sub["mode_category"] == cat]
            ax.scatter(s["n_gh_total"], s["gene_jaccard"],
                       color=color, alpha=0.45, s=22,
                       label=f"{label_map[cat]} ({len(s):,})")

        # Label: high connectivity + low Jaccard (most mode-sensitive)
        interesting = sub[sub["gene_jaccard"] < sub["gene_jaccard"].quantile(0.15)]
        top_label   = interesting.nlargest(label_top, "n_gh_total")
        for _, r in top_label.iterrows():
            ax.annotate(r["gene"], (r["n_gh_total"], r["gene_jaccard"]),
                        fontsize=6.5, alpha=0.8,
                        xytext=(3, 2), textcoords="offset points")

        ax.axhline(sub["gene_jaccard"].median(), color="grey",
                   linestyle="--", linewidth=0.8, alpha=0.6)
        ax.set_xlabel("Total unique GH elements  (connectivity)", fontsize=10)
        ax.set_ylabel("Gene-level Jaccard similarity", fontsize=10)
        ax.set_title(ds_short, fontsize=11, fontweight="bold")
        ax.set_ylim(-0.05, 1.1)
        ax.legend(fontsize=8)

    for ax in axes.flatten()[n:]:
        ax.set_visible(False)

    fig.suptitle(
        "Connectivity vs. mode consistency (metacells / singlecell)\n"
        "Low-Jaccard, high-connectivity genes are most mode-sensitive",
        fontsize=12, fontweight="bold",
    )
    fig.tight_layout()
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    log.info("Saved: %s", out_path)


# ── Plot 4: Mode-specificity heatmap across datasets ─────────────────────────

def plot_mode_specificity(gene_df_all, out_path, max_genes=60):
    """
    Heatmap: rows = mode-discordant genes, columns = datasets.
    Cell encoding:  0 = absent,  1 = metacells-only,  2 = singlecell-only,  3 = both.
    Only genes that are discordant (meta-only or sc-only) in at least one dataset.
    """
    datasets     = sorted(gene_df_all["dataset"].unique())
    ds_labels    = [ds.replace("10X_multiome_", "") for ds in datasets]
    cat_to_code  = {"absent": 0, "meta_only": 1, "sc_only": 2, "both": 3}

    # Build matrix
    pivot = gene_df_all.pivot_table(
        index="gene", columns="dataset", values="mode_category", aggfunc="first"
    ).fillna("absent")

    # Keep only genes that are discordant in at least one dataset
    discordant_mask = (pivot == "meta_only") | (pivot == "sc_only")
    discordant_genes = pivot.index[discordant_mask.any(axis=1)]

    if len(discordant_genes) == 0:
        log.warning("No mode-discordant genes found — skipping specificity heatmap")
        fig, ax = plt.subplots()
        ax.text(0.5, 0.5, "No mode-discordant genes", ha="center", va="center",
                transform=ax.transAxes, fontsize=14)
        fig.savefig(out_path, dpi=100)
        plt.close(fig)
        return

    pivot_disc = pivot.loc[discordant_genes, datasets]

    # Sort: most discordant first (most cells ≠ "both")
    n_discordant_cells = (pivot_disc != "both").sum(axis=1)
    pivot_disc = pivot_disc.loc[n_discordant_cells.sort_values(ascending=False).index]
    pivot_disc = pivot_disc.head(max_genes)

    # Encode to numbers
    mat = pivot_disc.replace(cat_to_code).astype(float)
    mat.columns = ds_labels

    cmap = matplotlib.colors.ListedColormap([COL_ABSENT, COL_META, COL_SC, COL_BOTH])
    bounds = [-0.5, 0.5, 1.5, 2.5, 3.5]
    norm   = matplotlib.colors.BoundaryNorm(bounds, cmap.N)

    height = max(6, len(mat) * 0.22)
    fig, ax = plt.subplots(figsize=(max(6, len(datasets) * 1.8), height))

    im = ax.imshow(mat.values, cmap=cmap, norm=norm, aspect="auto")

    ax.set_xticks(range(len(ds_labels)))
    ax.set_xticklabels(ds_labels, fontsize=10)
    ax.set_yticks(range(len(mat)))
    ax.set_yticklabels(mat.index, fontsize=7)
    ax.set_title(
        f"Mode-discordant genes across datasets\n"
        f"(top {len(mat)} genes discordant in ≥ 1 dataset)",
        fontsize=11, fontweight="bold",
    )

    legend_patches = [
        mpatches.Patch(color=COL_ABSENT, label="Not found"),
        mpatches.Patch(color=COL_META,   label="Metacells only"),
        mpatches.Patch(color=COL_SC,     label="Singlecell only"),
        mpatches.Patch(color=COL_BOTH,   label="Both modes"),
    ]
    ax.legend(handles=legend_patches, loc="upper right",
              bbox_to_anchor=(1.25, 1), fontsize=9, framealpha=0.9)

    fig.tight_layout()
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    log.info("Saved: %s", out_path)


# ── Entry point ───────────────────────────────────────────────────────────────

def run(params):
    out_dir = Path(params["out_summary_csv"]).parent
    out_dir.mkdir(parents=True, exist_ok=True)

    datasets = params["datasets"]
    summary_rows = []
    gene_dfs     = []

    for ds in datasets:
        meta_path = params["meta_map"].get(ds)
        sc_path   = params["sc_map"].get(ds)

        if not meta_path or not Path(meta_path).exists():
            log.warning("Missing metacells file for %s — skipping", ds)
            continue
        if not sc_path or not Path(sc_path).exists():
            log.warning("Missing singlecell file for %s — skipping", ds)
            continue

        log.info("Comparing modes for dataset: %s", ds)
        result = compare_dataset(ds, meta_path, sc_path)

        summary_rows.append({
            "dataset":       ds,
            "n_meta":        result["n_meta"],
            "n_sc":          result["n_sc"],
            "n_meta_only":   result["n_meta_only"],
            "n_sc_only":     result["n_sc_only"],
            "n_both":        result["n_both"],
            "n_union":       result["n_union"],
            "jaccard_assoc": result["jaccard_assoc"],
        })
        gene_dfs.append(result["gene_df"])

        log.info(
            "  meta: %d | sc: %d | shared: %d | meta-only: %d | sc-only: %d | J=%.3f",
            result["n_meta"], result["n_sc"], result["n_both"],
            result["n_meta_only"], result["n_sc_only"], result["jaccard_assoc"],
        )

    if not summary_rows:
        log.error("No datasets could be compared — check input paths.")
        return

    summary_df   = pd.DataFrame(summary_rows)
    gene_df_all  = pd.concat(gene_dfs, ignore_index=True)

    summary_df.to_csv(params["out_summary_csv"],  index=False)
    gene_df_all.to_csv(params["out_gene_table"], index=False)
    log.info("Saved summary table: %s", params["out_summary_csv"])
    log.info("Saved gene table:    %s", params["out_gene_table"])

    plot_summary_bar(summary_df,  params["out_summary_bar"])
    plot_violin(gene_df_all,      params["out_violin"])
    plot_scatter(gene_df_all,     params["out_scatter"])
    plot_mode_specificity(gene_df_all, params["out_specificity"])

    log.info("Metacell vs. singlecell comparison complete.")


params = _get_params()
run(params)
