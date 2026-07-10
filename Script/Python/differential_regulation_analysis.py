#!/usr/bin/env python3
"""
differential_regulation_analysis.py

Identifies genes with the most variable GH regulatory landscapes across datasets.
Three complementary analyses are run in one pass:

  1. conserved    — all genes present in unique_conserved_associations.csv
  2. core_genes   — restricted to genes present in ALL datasets' cross-supported associations
  3. expressed    — per-dataset filter: a gene's GH set is only counted for dataset d
                    if that gene is also expressed in d (≥ 1 % of cells, RNA modality)

Metric: mean pairwise Jaccard dissimilarity over GH element sets.
  jaccard_dis(d1, d2) = 1 - |GH(g,d1) ∩ GH(g,d2)| / |GH(g,d1) ∪ GH(g,d2)|
  Score = mean over all dataset pairs where the gene has a non-empty GH set.
  Score ∈ [0, 1]:  0 = identical GH sets,  1 = fully non-overlapping.

Outputs per mode, in three subfolders:
  differential_regulation/conserved/
  differential_regulation/core_genes/
  differential_regulation/expressed_genes/

Each subfolder contains:
  {mode}_scores.csv          — score table (+ _exclusive.csv for conserved only)
  {mode}_scatter.png         — connectivity vs. variability
  {mode}_heatmap.png         — top-N genes × datasets GH count heatmap
  {mode}_top_genes.png       — GH element presence/absence for top 9 genes

Snakemake interface
-------------------
input.conserved        : unique_conserved_associations.csv, one per dataset (for this mode)
input.h5mu             : GH_cells.h5mu, one per dataset
output.conserved_*     : paths in differential_regulation/conserved/
output.core_*          : paths in differential_regulation/core_genes/
output.expressed_*     : paths in differential_regulation/expressed_genes/
params.datasets        : list of dataset names (same order as input files)
params.mode            : "metacells" or "singlecell"
"""

import argparse
import logging
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import seaborn as sns
import scipy.sparse as sp
import warnings
warnings.filterwarnings("ignore")

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(name)s] %(levelname)s: %(message)s",
)
log = logging.getLogger("differential_regulation")

CUSTOM_COLORS = ["#931D39", "#F20152", "#FE4684", "#FE90B5", "#FFB5CE"]
sns.set_style("whitegrid")


# ── Parameter handling ────────────────────────────────────────────────────────

def _get_params():
    try:
        _ = snakemake
        datasets = list(snakemake.params.datasets)
        mode     = snakemake.params.mode

        conserved_files = list(snakemake.input.conserved)
        h5mu_files      = list(snakemake.input.h5mu)
        conserved_map   = {ds: conserved_files[i] for i, ds in enumerate(datasets)}
        h5mu_map        = {ds: h5mu_files[i]      for i, ds in enumerate(datasets)}

        return dict(
            datasets=datasets, mode=mode,
            conserved_map=conserved_map,
            h5mu_map=h5mu_map,
            # conserved analysis outputs
            conserved_scores  = snakemake.output.conserved_scores,
            conserved_scatter = snakemake.output.conserved_scatter,
            conserved_heatmap = snakemake.output.conserved_heatmap,
            conserved_top     = snakemake.output.conserved_top,
            # core genes outputs
            core_scores       = snakemake.output.core_scores,
            core_scatter      = snakemake.output.core_scatter,
            core_heatmap      = snakemake.output.core_heatmap,
            core_top          = snakemake.output.core_top,
            # expressed genes outputs
            expressed_scores  = snakemake.output.expressed_scores,
            expressed_scatter = snakemake.output.expressed_scatter,
            expressed_heatmap = snakemake.output.expressed_heatmap,
            expressed_top     = snakemake.output.expressed_top,
            # expressed genes shared in ≥2 datasets
            expressed_shared_scores  = snakemake.output.expressed_shared_scores,
            expressed_shared_scatter = snakemake.output.expressed_shared_scatter,
            expressed_shared_heatmap = snakemake.output.expressed_shared_heatmap,
            expressed_shared_top     = snakemake.output.expressed_shared_top,
        )
    except NameError:
        pass

    p = argparse.ArgumentParser(description="Differential GH regulation across datasets")
    p.add_argument("--datasets",       nargs="+", required=True)
    p.add_argument("--mode",           default="metacells")
    p.add_argument("--tmpresults-dir", default="TMPResults/")
    p.add_argument("--results-dir",    default="TMPResults/cross_dataset/differential_regulation/")
    a = p.parse_args()

    base = a.tmpresults_dir.rstrip("/")
    conserved_map = {
        ds: f"{base}/{ds}/{a.mode}/associations/unique_conserved_associations.csv"
        for ds in a.datasets
    }
    h5mu_map = {ds: f"{base}/{ds}/GH_cells.h5mu" for ds in a.datasets}

    def _out(subfolder, name):
        return str(Path(a.results_dir) / subfolder / f"{a.mode}_{name}")

    return dict(
        datasets=a.datasets, mode=a.mode,
        conserved_map=conserved_map, h5mu_map=h5mu_map,
        conserved_scores  = _out("conserved", "scores.csv"),
        conserved_scatter = _out("conserved", "scatter.png"),
        conserved_heatmap = _out("conserved", "heatmap.png"),
        conserved_top     = _out("conserved", "top_genes.png"),
        core_scores       = _out("core_genes", "scores.csv"),
        core_scatter      = _out("core_genes", "scatter.png"),
        core_heatmap      = _out("core_genes", "heatmap.png"),
        core_top          = _out("core_genes", "top_genes.png"),
        expressed_scores  = _out("expressed_genes", "scores.csv"),
        expressed_scatter = _out("expressed_genes", "scatter.png"),
        expressed_heatmap = _out("expressed_genes", "heatmap.png"),
        expressed_top     = _out("expressed_genes", "top_genes.png"),
        expressed_shared_scores  = _out("expressed_shared", "scores.csv"),
        expressed_shared_scatter = _out("expressed_shared", "scatter.png"),
        expressed_shared_heatmap = _out("expressed_shared", "heatmap.png"),
        expressed_shared_top     = _out("expressed_shared", "top_genes.png"),
    )


# ── Data loading ──────────────────────────────────────────────────────────────

def load_conserved_gh_sets(datasets, conserved_map):
    """Return {gene: {dataset: set(GHids)}} from all cross-supported association files."""
    gene_gh = {}
    for ds in datasets:
        path = conserved_map.get(ds)
        if not path or not Path(path).exists():
            log.warning("Missing conserved file: %s", path)
            continue
        df = pd.read_csv(path)
        if "symbol" not in df.columns or "GHid" not in df.columns:
            log.warning("Unexpected columns in %s — skipping", path)
            continue
        for gene, grp in df.groupby("symbol"):
            gene_gh.setdefault(gene, {})[ds] = set(grp["GHid"].dropna())
    return gene_gh


def load_expressed_genes(h5mu_path, min_cells_pct=0.01):
    """Return genes expressed in ≥ min_cells_pct fraction of cells (RNA modality)."""
    import muon as mu
    mdata = mu.read(h5mu_path)
    adata = mdata.mod.get("rna") or mdata.mod.get("Gene Expression")
    if adata is None:
        raise KeyError(f"No RNA modality found in {h5mu_path}")
    X = adata.X
    frac = (np.array((X > 0).mean(axis=0)).flatten()
            if sp.issparse(X) else (X > 0).mean(axis=0))
    expressed = set(np.array(adata.var_names)[frac >= min_cells_pct])
    log.info("  Expressed genes (≥ %.1f %% cells) in %s: %d",
             min_cells_pct * 100, Path(h5mu_path).parent.name, len(expressed))
    return expressed


# ── Gene set filtering ────────────────────────────────────────────────────────

def filter_core_genes(gene_gh, datasets):
    """Restrict gene_gh to genes with non-empty GH sets in ALL datasets."""
    core = {g for g, sets in gene_gh.items()
            if all(len(sets.get(ds, set())) > 0 for ds in datasets)}
    return {g: gene_gh[g] for g in core}


def filter_expressed_shared(expressed_gene_gh, min_datasets=2):
    """Keep only genes with non-empty GH sets in ≥ min_datasets after expression filter."""
    return {
        gene: sets
        for gene, sets in expressed_gene_gh.items()
        if sum(1 for s in sets.values() if s) >= min_datasets
    }


def filter_expressed_genes(gene_gh, datasets, expressed_per_ds):
    """
    For each gene-dataset pair, zero out the GH set if the gene is not expressed
    in that dataset. Genes with fewer than 2 non-empty sets are kept in the dict
    but will be excluded from scoring (handled in compute_scores).
    """
    result = {}
    for gene, sets in gene_gh.items():
        filtered = {}
        for ds in datasets:
            gh = sets.get(ds, set())
            if gene not in expressed_per_ds.get(ds, set()):
                gh = set()  # gene not expressed here → treat as absent
            filtered[ds] = gh
        result[gene] = filtered
    return result


# ── Metric ────────────────────────────────────────────────────────────────────

def _jaccard_dis(a, b):
    if not a and not b:
        return 0.0
    return 1.0 - len(a & b) / len(a | b)


def _mean_pairwise_jaccard(sets_by_dataset):
    present = [(ds, s) for ds, s in sets_by_dataset.items() if s]
    if len(present) < 2:
        return None
    return float(np.mean([_jaccard_dis(s1, s2)
                           for (_, s1), (_, s2) in combinations(present, 2)]))


def compute_scores(gene_gh, datasets):
    """Compute per-gene Jaccard scores and connectivity from a gene_gh dict."""
    ds_short = [ds.replace("10X_multiome_", "") for ds in datasets]
    rows = []
    for gene, sets in gene_gh.items():
        non_empty = [s for s in sets.values() if s]
        if not non_empty:
            continue
        n_ds   = len(non_empty)
        union  = set.union(*non_empty)
        shared = set.intersection(*non_empty) if n_ds > 1 else set()
        score  = _mean_pairwise_jaccard(sets)

        row = {
            "gene":                       gene,
            "n_datasets":                 n_ds,
            "n_gh_total":                 len(union),
            "n_gh_shared_all":            len(shared),
            "mean_jaccard_dissimilarity": score,
        }
        for ds, short in zip(datasets, ds_short):
            row[f"n_gh_{short}"] = len(sets.get(ds, set()))
        rows.append(row)

    df = pd.DataFrame(rows)
    df_scored    = (df[df["mean_jaccard_dissimilarity"].notna()]
                    .sort_values("mean_jaccard_dissimilarity", ascending=False)
                    .reset_index(drop=True))
    df_exclusive = df[df["n_datasets"] == 1].copy()
    return df_scored, df_exclusive


# ── Plotting ──────────────────────────────────────────────────────────────────

def plot_scatter(df, datasets, mode, out_path, subtitle="", label_top=20):
    palette   = plt.cm.plasma(np.linspace(0.15, 0.85, len(datasets)))
    color_map = {n: palette[i] for i, n in enumerate(range(2, len(datasets) + 1))}

    fig, ax = plt.subplots(figsize=(11, 8))
    for n_ds in sorted(df["n_datasets"].unique()):
        if n_ds < 2:
            continue
        sub = df[df["n_datasets"] == n_ds]
        ax.scatter(sub["n_gh_total"], sub["mean_jaccard_dissimilarity"],
                   alpha=0.45, s=25, label=f"{n_ds} datasets",
                   color=color_map.get(n_ds, "grey"))

    ax.axhline(df["mean_jaccard_dissimilarity"].median(), color="grey",
               linestyle="--", linewidth=0.8, alpha=0.6, label="median score")
    ax.axvline(df["n_gh_total"].median(), color="grey",
               linestyle=":", linewidth=0.8, alpha=0.6, label="median connectivity")

    title = f"GH regulatory landscape variability — {mode}\n"
    if subtitle:
        title += f"{subtitle}  |  "
    title += f"({len(df):,} genes in ≥ 2 datasets)"

    ax.set_xlabel("Total unique GH elements across datasets  (connectivity)", fontsize=12)
    ax.set_ylabel("Mean pairwise Jaccard dissimilarity  (variability)", fontsize=12)
    ax.set_title(title, fontsize=12, fontweight="bold")
    ax.legend(title="# datasets with gene", fontsize=9)
    fig.tight_layout()
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    log.info("Saved: %s", out_path)


def plot_heatmap(df, datasets, mode, out_path, subtitle="", top_n=40):
    ds_short   = [ds.replace("10X_multiome_", "") for ds in datasets]
    count_cols = [f"n_gh_{s}" for s in ds_short]

    top    = df.nlargest(top_n, "mean_jaccard_dissimilarity")
    matrix = top.set_index("gene")[count_cols].copy()
    matrix.columns = ds_short
    scores = top.set_index("gene")[["mean_jaccard_dissimilarity"]]

    height = max(8, top_n * 0.28)
    fig, axes = plt.subplots(
        1, 2, figsize=(12, height),
        gridspec_kw={"width_ratios": [len(datasets) * 1.5, 0.55]},
    )

    sns.heatmap(matrix, ax=axes[0], cmap="YlOrRd", annot=True, fmt="d",
                linewidths=0.4, linecolor="white",
                cbar_kws={"label": "# GH associations", "shrink": 0.6})
    title = f"Top {top_n} differentially regulated genes — {mode}"
    if subtitle:
        title += f"\n{subtitle}"
    axes[0].set_title(title, fontweight="bold", fontsize=11)
    axes[0].set_ylabel("")
    axes[0].tick_params(axis="y", labelsize=8)

    sns.heatmap(scores, ax=axes[1], cmap="Blues", annot=True, fmt=".2f",
                linewidths=0.4, linecolor="white",
                cbar_kws={"label": "Mean Jaccard\ndissimilarity", "shrink": 0.6},
                yticklabels=False)
    axes[1].set_title("Score", fontweight="bold", fontsize=10)
    axes[1].set_xlabel("")

    fig.tight_layout()
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    log.info("Saved: %s", out_path)


def _gh_presence_matrix(gene, datasets, gene_gh, max_gh=25):
    """Binary (GH elements × datasets) matrix for one gene from pre-loaded gene_gh."""
    sets  = gene_gh.get(gene, {})
    all_gh = set.union(*[s for s in sets.values() if s]) if sets else set()
    if not all_gh:
        return None

    # Sort GH elements: most-shared first, then alphabetically
    gh_order = sorted(
        all_gh,
        key=lambda g: (-sum(1 for ds in datasets if g in sets.get(ds, set())), g),
    )[:max_gh]

    ds_short = [ds.replace("10X_multiome_", "") for ds in datasets]
    mat = pd.DataFrame(
        [[int(gh in sets.get(ds, set())) for ds in datasets] for gh in gh_order],
        index=gh_order, columns=ds_short,
    )
    return mat


def plot_top_genes(df, datasets, gene_gh, mode, out_path, subtitle="", n_genes=9):
    top_genes = df.nlargest(n_genes, "mean_jaccard_dissimilarity")["gene"].tolist()

    ncols = 3
    nrows = int(np.ceil(n_genes / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(ncols * 5, nrows * 4.5))
    axes = axes.flatten()

    presence_cmap = mcolors.LinearSegmentedColormap.from_list(
        "gh_presence", ["#F7F7F7", CUSTOM_COLORS[0]]
    )

    for idx, gene in enumerate(top_genes):
        ax  = axes[idx]
        mat = _gh_presence_matrix(gene, datasets, gene_gh)
        if mat is None or mat.empty:
            ax.set_visible(False)
            continue
        score = df.loc[df["gene"] == gene, "mean_jaccard_dissimilarity"].values[0]
        sns.heatmap(mat, ax=ax, cmap=presence_cmap, vmin=0, vmax=1,
                    linewidths=0.5, linecolor="lightgrey", cbar=False)
        ax.set_title(f"{gene}  (score={score:.2f})", fontsize=10, fontweight="bold")
        ax.set_xlabel("")
        ax.set_ylabel("GH element", fontsize=8)
        ax.tick_params(axis="y", labelsize=6)
        ax.tick_params(axis="x", labelsize=8)

    for ax in axes[len(top_genes):]:
        ax.set_visible(False)

    suptitle = f"GH element presence/absence — top {n_genes} variable genes ({mode})"
    if subtitle:
        suptitle += f"\n{subtitle}"
    suptitle += "\ndark = GH association present,  light = absent"
    fig.suptitle(suptitle, fontsize=11, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    log.info("Saved: %s", out_path)


def plot_top_genes_by_count(df, datasets, gene_gh, mode, out_path, subtitle="",
                            n_per_group=3):
    """
    Presence/absence heatmaps for top genes, split into panels by n_datasets (2, 3, 4+).
    Each panel shows the top n_per_group genes for that group.
    """
    presence_cmap = mcolors.LinearSegmentedColormap.from_list(
        "gh_presence", ["#F7F7F7", CUSTOM_COLORS[0]]
    )
    counts = sorted(df["n_datasets"].unique())
    counts = [c for c in counts if c >= 2]
    if not counts:
        return

    ncols = len(counts)
    nrows = n_per_group
    fig, axes = plt.subplots(nrows, ncols,
                             figsize=(ncols * 5, nrows * 4),
                             squeeze=False)

    for col_idx, n_ds in enumerate(counts):
        sub = df[df["n_datasets"] == n_ds].nlargest(n_per_group, "mean_jaccard_dissimilarity")
        for row_idx in range(n_per_group):
            ax = axes[row_idx][col_idx]
            if row_idx >= len(sub):
                ax.set_visible(False)
                continue
            gene  = sub.iloc[row_idx]["gene"]
            score = sub.iloc[row_idx]["mean_jaccard_dissimilarity"]
            mat   = _gh_presence_matrix(gene, datasets, gene_gh)
            if mat is None or mat.empty:
                ax.set_visible(False)
                continue
            sns.heatmap(mat, ax=ax, cmap=presence_cmap, vmin=0, vmax=1,
                        linewidths=0.5, linecolor="lightgrey", cbar=False)
            ax.set_title(f"{gene}  (score={score:.2f})", fontsize=9, fontweight="bold")
            ax.set_ylabel("GH element", fontsize=7) if col_idx == 0 else ax.set_ylabel("")
            ax.tick_params(axis="y", labelsize=5)
            ax.tick_params(axis="x", labelsize=8)
            if row_idx == 0:
                ax.set_xlabel(f"Expressed in {n_ds} datasets", fontsize=10, labelpad=8)
                ax.xaxis.set_label_position("top")

    suptitle = f"Top variable genes by dataset count — {mode}"
    if subtitle:
        suptitle += f"\n{subtitle}"
    suptitle += "\ndark = GH present,  light = absent"
    fig.suptitle(suptitle, fontsize=11, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    log.info("Saved: %s", out_path)


# ── Per-analysis runners ──────────────────────────────────────────────────────

def _run_one(label, subtitle, gene_gh, datasets, mode,
             out_scores, out_scatter, out_heatmap, out_top,
             save_exclusive=False):
    """Score, save CSV, and produce all three plots for one analysis type."""
    Path(out_scores).parent.mkdir(parents=True, exist_ok=True)

    df_scored, df_exclusive = compute_scores(gene_gh, datasets)
    log.info("[%s] genes in ≥ 2 datasets: %d | exclusive to 1 dataset: %d",
             label, len(df_scored), len(df_exclusive))

    df_scored.to_csv(out_scores, index=False)
    if save_exclusive:
        excl_path = Path(out_scores).with_name(
            Path(out_scores).stem + "_exclusive.csv"
        )
        df_exclusive.to_csv(excl_path, index=False)

    if df_scored.empty:
        log.warning("[%s] No scored genes — skipping plots.", label)
        # create empty placeholder images so Snakemake is satisfied
        for path in (out_scatter, out_heatmap, out_top):
            fig, ax = plt.subplots()
            ax.text(0.5, 0.5, f"No data — {label}", ha="center", va="center",
                    transform=ax.transAxes, fontsize=14)
            fig.savefig(path, dpi=100)
            plt.close(fig)
        return

    plot_scatter(df_scored, datasets, mode, out_scatter, subtitle=subtitle)
    plot_heatmap(df_scored, datasets, mode, out_heatmap, subtitle=subtitle)
    plot_top_genes(df_scored, datasets, gene_gh, mode, out_top, subtitle=subtitle)


# ── Entry point ───────────────────────────────────────────────────────────────

def run(params):
    datasets = params["datasets"]
    mode     = params["mode"]
    log.info("Mode: %s | Datasets: %s", mode, datasets)

    # ── Load base conserved GH sets (shared across all three analyses) ────────
    base_gene_gh = load_conserved_gh_sets(datasets, params["conserved_map"])
    log.info("Total genes with cross-supported associations: %d", len(base_gene_gh))

    # ── 1. Conserved: all genes ───────────────────────────────────────────────
    _run_one(
        label     = "conserved",
        subtitle  = "All cross-supported associations",
        gene_gh   = base_gene_gh,
        datasets  = datasets, mode=mode,
        out_scores  = params["conserved_scores"],
        out_scatter = params["conserved_scatter"],
        out_heatmap = params["conserved_heatmap"],
        out_top     = params["conserved_top"],
        save_exclusive=True,
    )

    # ── 2. Core genes: intersection across all datasets ───────────────────────
    core_gene_gh = filter_core_genes(base_gene_gh, datasets)
    n_core = len(core_gene_gh)
    log.info("Core genes (present in all %d datasets): %d", len(datasets), n_core)

    _run_one(
        label     = "core_genes",
        subtitle  = f"Core genes only ({n_core:,} genes shared by all {len(datasets)} datasets)",
        gene_gh   = core_gene_gh,
        datasets  = datasets, mode=mode,
        out_scores  = params["core_scores"],
        out_scatter = params["core_scatter"],
        out_heatmap = params["core_heatmap"],
        out_top     = params["core_top"],
    )

    # ── 3. Expressed genes: per-dataset expression filter ────────────────────
    log.info("Loading expressed genes from RNA modality (≥ 1 %% cells)...")
    expressed_per_ds = {}
    for ds, h5mu_path in params["h5mu_map"].items():
        try:
            expressed_per_ds[ds] = load_expressed_genes(h5mu_path)
        except Exception as exc:
            log.warning("Could not load RNA for %s: %s — treating as no expressed genes", ds, exc)
            expressed_per_ds[ds] = set()

    expressed_gene_gh = filter_expressed_genes(base_gene_gh, datasets, expressed_per_ds)
    n_any_expressed = sum(
        1 for sets in expressed_gene_gh.values()
        if any(len(s) > 0 for s in sets.values())
    )
    log.info("Genes with ≥ 1 expressed-dataset GH set: %d", n_any_expressed)

    _run_one(
        label     = "expressed_genes",
        subtitle  = "Expressed genes filter (≥ 1 % cells RNA per dataset)",
        gene_gh   = expressed_gene_gh,
        datasets  = datasets, mode=mode,
        out_scores  = params["expressed_scores"],
        out_scatter = params["expressed_scatter"],
        out_heatmap = params["expressed_heatmap"],
        out_top     = params["expressed_top"],
    )

    # ── 4. Expressed genes shared in ≥2 datasets ─────────────────────────────
    expressed_shared = filter_expressed_shared(expressed_gene_gh, min_datasets=2)
    n_shared = len(expressed_shared)
    log.info("Genes expressed in ≥2 datasets (with GH associations): %d", n_shared)

    _run_one(
        label     = "expressed_shared",
        subtitle  = f"Expressed in ≥2 datasets ({n_shared:,} genes)  |  colored by dataset count",
        gene_gh   = expressed_shared,
        datasets  = datasets, mode=mode,
        out_scores  = params["expressed_shared_scores"],
        out_scatter = params["expressed_shared_scatter"],
        out_heatmap = params["expressed_shared_heatmap"],
        out_top     = params["expressed_shared_top"],
    )

    # Override the top-genes plot for expressed_shared with the by-count version
    df_shared, _ = compute_scores(expressed_shared, datasets)
    if not df_shared.empty:
        plot_top_genes_by_count(
            df_shared, datasets, expressed_shared, mode,
            out_path=params["expressed_shared_top"],
            subtitle=f"Top genes by number of expressed datasets  ({mode})",
        )

    log.info("Differential regulation analysis complete — mode: %s", mode)


params = _get_params()
run(params)
