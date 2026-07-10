#!/usr/bin/env python3
"""
association_activity.py — Compute per-cell activity of conserved GH–gene associations.

For each conserved (GH, gene) association and each cell:
    activity = max_accessibility(GH_peaks) × max_accessibility(TSS_peaks)

The resulting sparse (n_cells × n_associations) matrix is processed as a new
AnnData modality with TF-IDF → neighbors → Leiden → UMAP, then its clusters
are compared against RNA, ATAC, and GH clusters via ARI and AMI.

Snakemake interface
-------------------
input  : h5mu             – TMPResults/{dataset}/GH_cells.h5mu
         conserved        – TMPResults/{dataset}/{mode}/associations/conserved_associations.csv
         peak_gh_mapping  – TMPResults/{dataset}/{mode}/associations/peak_gh_mapping.csv
         peak_tss_mapping – TMPResults/{dataset}/{mode}/associations/peak_tss_mapping.csv
         rna_leiden       – TMPResults/{dataset}/Tables/rna_leiden_clusters.csv
output : h5ad             – association_activity.h5ad
         umap_png         – IMAGES/activity_umap_clusters.png
         ari_ami_csv      – Tables/cluster_comparison_ari_ami.csv
         heatmap_png      – IMAGES/cluster_comparison_heatmap.png
params : dataset, mode
"""

import os
import logging
import argparse

import numpy as np
import pandas as pd
import scipy.sparse as sp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

try:
    import scanpy as sc
except ImportError as e:
    raise ImportError("scanpy is required") from e

try:
    import muon as mu
    import muon.atac as ac
except ImportError as e:
    raise ImportError("muon is required") from e

from anndata import AnnData
from pathlib import Path
from sklearn.metrics import adjusted_rand_score, adjusted_mutual_info_score

# Cell-type remapping — mirrors GH_specificity_analysis_parallel.py
_PBMC_CT_REMAP = {
    "CD4 Naive":         "CD4+ T cells",
    "CD4 Memory":        "CD4+ T cells",
    "CD8 Naive":         "CD8+ T cells",
    "CD8 effector":      "CD8+ T cells",
    "CD14+ Monocytes":   "Monocytes",
    "CD16+ Monocytes":   "Monocytes",
    "NK dim":            "NK cells",
    "NK bright":         "NK cells",
    "Dendritic cell":    "Dendritic cells",
    "B cell progenitor": "B cells",
    "pre-B cell":        "B cells",
}

# ── Snakemake / standalone detection ────────────────────────────────────────

def _get_params():
    try:
        _ = snakemake
        return dict(
            h5mu             = snakemake.input.h5mu,
            conserved        = snakemake.input.conserved,
            peak_gh_mapping  = snakemake.input.peak_gh_mapping,
            peak_tss_mapping = snakemake.input.peak_tss_mapping,
            rna_leiden       = snakemake.input.rna_leiden,
            h5ad                = snakemake.output.h5ad,
            umap_png            = snakemake.output.umap_png,
            ari_ami_csv         = snakemake.output.ari_ami_csv,
            heatmap_png         = snakemake.output.heatmap_png,
            da_umap_rna              = snakemake.output.da_umap_rna,
            da_umap_activity         = snakemake.output.da_umap_activity,
            da_heatmap_rna           = snakemake.output.da_heatmap_rna,
            da_heatmap_activity      = snakemake.output.da_heatmap_activity,
            da_umap_rna_expr         = snakemake.output.da_umap_rna_expr,
            da_umap_activity_expr    = snakemake.output.da_umap_activity_expr,
            da_heatmap_rna_expr      = snakemake.output.da_heatmap_rna_expr,
            da_heatmap_activity_expr = snakemake.output.da_heatmap_activity_expr,
            da_umap_celltype         = snakemake.output.da_umap_celltype,
            da_heatmap_celltype      = snakemake.output.da_heatmap_celltype,
            da_umap_celltype_expr    = snakemake.output.da_umap_celltype_expr,
            da_heatmap_celltype_expr = snakemake.output.da_heatmap_celltype_expr,
            umap_pbmc_spotlight      = snakemake.output.umap_pbmc_spotlight,
            dataset             = snakemake.params.get("dataset", "dataset"),
            mode                = snakemake.params.get("mode", "mode"),
            threads             = snakemake.threads,
        )
    except NameError:
        pass
    p = argparse.ArgumentParser(description="Association activity matrix")
    p.add_argument("--h5mu",             required=True)
    p.add_argument("--conserved",        required=True)
    p.add_argument("--peak-gh-mapping",  required=True)
    p.add_argument("--peak-tss-mapping", required=True)
    p.add_argument("--rna-leiden",       required=True)
    p.add_argument("--h5ad",                required=True)
    p.add_argument("--umap-png",            required=True)
    p.add_argument("--ari-ami-csv",         required=True)
    p.add_argument("--heatmap-png",         required=True)
    p.add_argument("--da-umap-rna",              required=True)
    p.add_argument("--da-umap-activity",         required=True)
    p.add_argument("--da-heatmap-rna",           required=True)
    p.add_argument("--da-heatmap-activity",      required=True)
    p.add_argument("--da-umap-rna-expr",         required=True)
    p.add_argument("--da-umap-activity-expr",    required=True)
    p.add_argument("--da-heatmap-rna-expr",      required=True)
    p.add_argument("--da-heatmap-activity-expr", required=True)
    p.add_argument("--da-umap-celltype",         required=True)
    p.add_argument("--da-heatmap-celltype",      required=True)
    p.add_argument("--da-umap-celltype-expr",    required=True)
    p.add_argument("--da-heatmap-celltype-expr", required=True)
    p.add_argument("--umap-pbmc-spotlight",      required=True)
    p.add_argument("--dataset",                  default="dataset")
    p.add_argument("--mode",                default="mode")
    p.add_argument("--threads",             type=int, default=1)
    a = p.parse_args()
    return dict(
        h5mu                = a.h5mu,
        conserved           = a.conserved,
        peak_gh_mapping     = a.peak_gh_mapping,
        peak_tss_mapping    = a.peak_tss_mapping,
        rna_leiden          = a.rna_leiden,
        h5ad                = a.h5ad,
        umap_png            = a.umap_png,
        ari_ami_csv         = a.ari_ami_csv,
        heatmap_png         = a.heatmap_png,
        da_umap_rna         = a.da_umap_rna,
        da_umap_activity    = a.da_umap_activity,
        da_heatmap_rna           = a.da_heatmap_rna,
        da_heatmap_activity      = a.da_heatmap_activity,
        da_umap_rna_expr         = a.da_umap_rna_expr,
        da_umap_activity_expr    = a.da_umap_activity_expr,
        da_heatmap_rna_expr      = a.da_heatmap_rna_expr,
        da_heatmap_activity_expr = a.da_heatmap_activity_expr,
        da_umap_celltype         = a.da_umap_celltype,
        da_heatmap_celltype      = a.da_heatmap_celltype,
        da_umap_celltype_expr    = a.da_umap_celltype_expr,
        da_heatmap_celltype_expr = a.da_heatmap_celltype_expr,
        umap_pbmc_spotlight      = a.umap_pbmc_spotlight,
        dataset             = a.dataset,
        mode                = a.mode,
        threads             = a.threads,
    )

# ── Utilities ────────────────────────────────────────────────────────────────

def normalize_peak_name(peak: str) -> str:
    """Convert CIRCE peak format (chr:start_end) to h5mu format (chr:start-end)."""
    colon_idx = peak.find(':')
    return peak[:colon_idx + 1] + peak[colon_idx + 1:].replace('_', '-', 1)

# ── Core analysis ────────────────────────────────────────────────────────────

def build_activity_matrix(atac_adata, conserved_df, peak_gh_df, peak_tss_df):
    """
    Build a sparse (n_cells × n_associations) activity matrix.

    activity[c, assoc] = max(ATAC[c, gh_peaks]) * max(ATAC[c, tss_peaks])

    Key optimisation: pre-compute one activity vector per unique GH element and
    one per unique gene, then the assembly loop is only dict-lookups + elementwise
    multiply — reducing expensive sparse ops from O(n_assoc) to
    O(n_unique_GH + n_unique_genes).

    Returns (csr_matrix, association_names).
    """
    log = logging.getLogger("association_activity")

    # Peak name → ATAC column index (built once)
    var_index = {name: i for i, name in enumerate(atac_adata.var_names)}
    atac_var = set(var_index)

    # GH → list of ATAC column indices
    gh_to_cols = {}
    for _, row in peak_gh_df.iterrows():
        peak = normalize_peak_name(str(row['peak']))
        if peak in atac_var:
            gh_to_cols.setdefault(row['GH'], []).append(var_index[peak])

    # Gene → list of ATAC column indices
    gene_to_cols = {}
    for _, row in peak_tss_df.iterrows():
        peak = normalize_peak_name(str(row['prom_peaks']))
        if peak in atac_var:
            gene_to_cols.setdefault(row['Gene'], []).append(var_index[peak])

    # Unique associations
    assoc_col = 'association' if 'association' in conserved_df.columns else None
    if assoc_col:
        unique_assocs = conserved_df.drop_duplicates(subset=[assoc_col])
        gh_col   = 'GH'   if 'GH'   in unique_assocs.columns else unique_assocs.columns[0]
        gene_col = 'Gene' if 'Gene' in unique_assocs.columns else unique_assocs.columns[1]
    else:
        gh_col, gene_col = 'GH', 'Gene'
        unique_assocs = conserved_df.drop_duplicates(subset=[gh_col, gene_col])
    unique_assocs = unique_assocs.reset_index(drop=True)

    n_assoc = len(unique_assocs)
    n_cells = atac_adata.n_obs
    log.info("Building activity matrix: %d cells × %d associations", n_cells, n_assoc)

    # CSC format: fast column slicing (critical for performance)
    X_atac = atac_adata.X
    if not sp.issparse(X_atac):
        X_atac = sp.csc_matrix(X_atac)
    else:
        X_atac = X_atac.tocsc()

    def _col_max(col_indices):
        """Row-wise max over selected columns; always returns dense float32 1-D."""
        result = X_atac[:, col_indices].max(axis=1)
        if sp.issparse(result):
            arr = result.toarray()
        else:
            arr = np.asarray(result)
        return arr.ravel().astype(np.float32)

    # ── Step 1: pre-compute one vector per unique GH element ─────────────────
    unique_ghs = unique_assocs[gh_col].unique()
    log.info("Pre-computing activity for %d unique GH elements...", len(unique_ghs))
    gh_activity = {}
    for gh in unique_ghs:
        col_idx = gh_to_cols.get(gh)
        if col_idx:
            gh_activity[gh] = _col_max(col_idx)

    # ── Step 2: pre-compute one vector per unique gene ────────────────────────
    unique_genes = unique_assocs[gene_col].unique()
    log.info("Pre-computing activity for %d unique genes...", len(unique_genes))
    gene_activity = {}
    for gene in unique_genes:
        col_idx = gene_to_cols.get(gene)
        if col_idx:
            gene_activity[gene] = _col_max(col_idx)

    # ── Step 3: assemble COO triplets (dict-lookup + elementwise multiply) ───
    log.info("Assembling COO triplets...")
    gh_vals   = unique_assocs[gh_col].values
    gene_vals = unique_assocs[gene_col].values

    coo_rows, coo_cols, coo_vals = [], [], []
    n_no_gh = n_no_tss = 0

    for assoc_idx in range(n_assoc):
        gh_vec  = gh_activity.get(gh_vals[assoc_idx])
        tss_vec = gene_activity.get(gene_vals[assoc_idx])

        if gh_vec is None:
            n_no_gh += 1
            continue
        if tss_vec is None:
            n_no_tss += 1
            continue

        activity = gh_vec * tss_vec          # elementwise, both float32 1-D
        nz = np.flatnonzero(activity)
        if nz.size == 0:
            continue

        coo_rows.append(nz)
        coo_cols.append(np.full(nz.size, assoc_idx, dtype=np.int32))
        coo_vals.append(activity[nz])

    log.info("Skipped (no GH peaks):  %d / %d", n_no_gh, n_assoc)
    log.info("Skipped (no TSS peaks): %d / %d", n_no_tss, n_assoc)

    if coo_vals:
        all_rows = np.concatenate(coo_rows)
        all_cols = np.concatenate(coo_cols)
        all_vals = np.concatenate(coo_vals)
        log.info("Matrix density: %.4f%%", all_vals.size / (n_cells * n_assoc) * 100)
    else:
        all_rows = all_cols = np.array([], dtype=np.int32)
        all_vals = np.array([], dtype=np.float32)

    mat = sp.csr_matrix(
        (all_vals, (all_rows, all_cols)),
        shape=(n_cells, n_assoc),
        dtype=np.float32,
    )

    association_names = [f"{gh_vals[i]}::{gene_vals[i]}" for i in range(n_assoc)]
    return mat, association_names


def process_activity_anndata(activity_matrix, association_names, atac_adata, threads):
    """TF-IDF → neighbors → Leiden (res=0.5) → UMAP."""
    adata_act = AnnData(
        X=activity_matrix,
        obs=atac_adata.obs.copy(),
        var=pd.DataFrame(index=association_names),
    )
    adata_act.var_names_make_unique()

    sc.settings.n_jobs = threads

    ac.pp.tfidf(adata_act, scale_factor=1e4)
    sc.pp.neighbors(adata_act)
    sc.tl.leiden(
        adata_act,
        key_added="clusters",
        resolution=0.5,
        n_iterations=2,
        flavor="igraph",
        directed=False,
    )
    sc.tl.umap(adata_act)
    return adata_act


def compare_clusters(adata_act, mdata, rna_leiden_df):
    """ARI and AMI of RNA clusters vs activity, ATAC, and GH clusters.

    RNA is the reference (a); we ask how well each modality's clustering
    recovers the RNA structure.
    """
    log = logging.getLogger("association_activity")

    rna_labels = rna_leiden_df["leiden"].astype(str)
    rna_barcodes = set(rna_labels.index)

    comparisons = [
        ("Activity", adata_act.obs["clusters"]),
        ("ATAC",     mdata.mod["atac"].obs.get("clusters")),
        ("GH",       mdata.mod["GH"].obs.get("clusters")),
    ]

    records = []
    for name, ref in comparisons:
        if ref is None:
            log.warning("Cluster label '%s' not found — skipping", name)
            continue
        shared = rna_barcodes & set(ref.index)
        if len(shared) < 10:
            log.warning("RNA vs %s: only %d shared cells — skipping", name, len(shared))
            continue
        shared = sorted(shared)
        a = rna_labels.loc[shared].values
        b = ref.loc[shared].astype(str).values
        ari = adjusted_rand_score(a, b)
        ami = adjusted_mutual_info_score(a, b)
        records.append({"comparison": f"RNA vs {name}", "ARI": ari, "AMI": ami,
                        "n_cells": len(shared)})
        log.info("RNA vs %s → ARI=%.3f  AMI=%.3f  (n=%d)", name, ari, ami, len(shared))

    return pd.DataFrame(records)


def plot_umap_panels(adata_act, mdata, rna_leiden_df, dataset, mode, out_path):
    """6-panel UMAP figure coloured by different cluster labels.
    Obs columns (rna_clusters, atac_clusters, gh_clusters, cell_type, n_active)
    must already be populated before calling this function.
    """

    panels = [
        ("clusters",      f"Activity clusters ({mode})"),
        ("atac_clusters", "ATAC clusters"),
        ("gh_clusters",   "GH clusters"),
        ("rna_clusters",  "RNA clusters"),
        ("cell_type",     "Cell type"),
        ("n_active",      "# active associations"),
    ]

    fig, axes = plt.subplots(2, 3, figsize=(18, 11))
    axes = axes.ravel()

    for ax, (col, title) in zip(axes, panels):
        if col not in adata_act.obs.columns:
            ax.set_visible(False)
            continue
        sc.pl.umap(adata_act, color=col, ax=ax, show=False, title=title,
                   color_map="viridis" if col == "n_active" else None)

    fig.suptitle(f"{dataset} — {mode} — association activity", fontsize=13)
    fig.tight_layout()
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def plot_ari_ami_heatmap(ari_ami_df, dataset, mode, out_path):
    """Heatmap of ARI and AMI scores across comparisons."""
    if ari_ami_df.empty:
        logging.getLogger("association_activity").warning(
            "Empty ARI/AMI table — skipping heatmap"
        )
        return

    heat_df = ari_ami_df.set_index("comparison")[["ARI", "AMI"]]

    fig, ax = plt.subplots(figsize=(4, max(2, len(heat_df) * 0.8 + 1)))
    sns.heatmap(
        heat_df,
        ax=ax,
        annot=True,
        fmt=".3f",
        vmin=0,
        vmax=1,
        cmap="RdPu",
        linewidths=0.5,
    )
    ax.set_title(f"{dataset} — {mode}\nRNA cluster similarity (RNA vs Activity / ATAC / GH)")
    fig.tight_layout()
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    fig.savefig(out_path, dpi=150)
    plt.close(fig)

# ── Differential activity ────────────────────────────────────────────────────

def run_differential_activity(adata_act, groupby_key, n_top=5):
    """Wilcoxon differential activity per cluster; returns (df_markers, top_per_cluster)."""
    log = logging.getLogger("association_activity")
    if groupby_key not in adata_act.obs.columns:
        log.warning("'%s' not found in obs — skipping DA", groupby_key)
        return None, []
    # Drop cells with NaN labels (e.g., rna_clusters that didn't map)
    valid = adata_act.obs[groupby_key].notna()
    if valid.sum() < 10 or adata_act.obs.loc[valid, groupby_key].nunique() < 2:
        log.warning("Not enough cells/groups for DA on '%s' — skipping", groupby_key)
        return None, []

    adata_sub = adata_act[valid].copy()
    sc.tl.rank_genes_groups(
        adata_sub,
        groupby=groupby_key,
        method="wilcoxon",
        n_genes=n_top,
        use_raw=False,
        key_added=f"rgg_{groupby_key}",
    )
    rgg = adata_sub.uns[f"rgg_{groupby_key}"]

    clusters = rgg["names"].dtype.names
    records, top_per_cluster = [], []
    for cl in clusters:
        names  = rgg["names"][cl]
        scores = rgg["scores"][cl]
        for i in range(min(n_top, len(names))):
            records.append({"cluster": cl, "association": names[i],
                            "score": float(scores[i]), "rank": i + 1})
        if len(names) > 0:
            top_per_cluster.append(names[0])

    seen = set()
    top_unique = [a for a in top_per_cluster if not (a in seen or seen.add(a))]
    log.info("DA (%s): %d clusters, top assocs: %s", groupby_key, len(clusters),
             top_unique[:3])
    return pd.DataFrame(records), top_unique


def plot_da_umap(adata_act, top_assocs, groupby_key, dataset, mode, out_path, label):
    """UMAP panels coloured by activity level of the top DA association per cluster."""
    log = logging.getLogger("association_activity")
    n = min(len(top_assocs), 9)
    if n == 0:
        log.warning("No top DA associations for UMAP (%s) — skipping", label)
        _empty_fig(out_path, f"No data — {label}")
        return

    var_index = {name: i for i, name in enumerate(adata_act.var_names)}
    ncols = 3
    nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(ncols * 5, nrows * 4))
    axes = axes.ravel()

    for i, assoc in enumerate(top_assocs[:n]):
        ax = axes[i]
        idx = var_index.get(assoc)
        if idx is None:
            ax.set_visible(False)
            continue
        col = adata_act.X[:, idx]
        if sp.issparse(col):
            vals = np.asarray(col.toarray()).ravel()
        else:
            vals = np.asarray(col).ravel()
        tmp = f"__da_{i}"
        adata_act.obs[tmp] = vals.astype(float)
        if "::" in assoc:
            gh, gene = assoc.split("::", 1)
            short = f"{gh[:18]}::{gene[:20]}"
        else:
            short = assoc[:40]
        sc.pl.umap(adata_act, color=tmp, ax=ax, show=False,
                   title=short, color_map="YlOrRd")
        del adata_act.obs[tmp]

    for ax in axes[n:]:
        ax.set_visible(False)

    fig.suptitle(f"{dataset} — {mode}\nTop DA associations ({label})",
                 fontsize=12, fontweight="bold")
    fig.tight_layout()
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    log.info("Saved DA UMAP: %s", out_path)


def plot_da_heatmap(adata_act, df_markers, groupby_key, dataset, mode,
                    out_path, label, n_top=5):
    """Heatmap: top N DA associations per cluster × mean TF-IDF activity per cluster."""
    log = logging.getLogger("association_activity")
    if df_markers is None or df_markers.empty:
        log.warning("Empty DA markers for heatmap (%s) — skipping", label)
        _empty_fig(out_path, f"No data — {label}")
        return

    var_index = {name: i for i, name in enumerate(adata_act.var_names)}
    clusters  = sorted(df_markers["cluster"].unique(), key=str)

    seen, ordered = set(), []
    for cl in clusters:
        sub = df_markers[df_markers["cluster"] == cl].sort_values("rank")
        added = 0
        for a in sub["association"]:
            if added >= n_top:
                break
            if a in var_index and a not in seen:
                ordered.append(a)
                seen.add(a)
                added += 1

    if not ordered:
        log.warning("No valid associations for DA heatmap (%s)", label)
        _empty_fig(out_path, f"No valid data — {label}")
        return

    obs_labels = adata_act.obs[groupby_key].astype(str)
    col_idx    = [var_index[a] for a in ordered]
    X_sub      = adata_act.X[:, col_idx]
    if sp.issparse(X_sub):
        X_sub = X_sub.toarray()

    mean_mat = {str(cl): (X_sub[obs_labels == str(cl)].mean(axis=0)
                          if (obs_labels == str(cl)).sum() > 0
                          else np.zeros(len(ordered)))
                for cl in clusters}

    heat_df        = pd.DataFrame(mean_mat, index=ordered)
    heat_df.index  = [
        f"{a.split('::')[0][:18]}::{a.split('::')[1][:20]}" if "::" in a else a[:45]
        for a in ordered
    ]

    fig, ax = plt.subplots(figsize=(max(6, len(clusters) * 1.3), max(6, len(ordered) * 0.38 + 2)))
    sns.heatmap(heat_df, ax=ax, cmap="YlOrRd", linewidths=0.3, linecolor="white",
                cbar_kws={"label": "Mean TF-IDF activity", "shrink": 0.6})
    ax.set_title(f"{dataset} — {mode}\nTop DA associations ({label})",
                 fontsize=11, fontweight="bold")
    ax.set_xlabel("Cluster")
    ax.set_ylabel("Association (gene)")
    ax.tick_params(axis="y", labelsize=7)
    fig.tight_layout()
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    log.info("Saved DA heatmap: %s", out_path)


def _get_expr_matrix(mdata, genes):
    """
    Return log-normalised expression for a list of genes from the RNA modality.
    Returns (expr_dict, rna_obs_names):
      expr_dict: {gene: np.array(n_rna_cells, float32)} — only found genes
      rna_obs_names: list of RNA cell barcodes (same order as arrays)
    """
    rna = mdata.mod.get("rna")
    if rna is None:
        return {}, []

    rna_var_index = {name: i for i, name in enumerate(rna.var_names)}
    found = [g for g in genes if g in rna_var_index]
    if not found:
        return {}, list(rna.obs_names)

    # Row sums for per-cell normalisation (computed once for all genes)
    row_sums = np.asarray(rna.X.sum(axis=1)).ravel().astype(np.float32)
    row_sums[row_sums == 0] = 1.0

    expr_dict = {}
    for gene in found:
        col = rna.X[:, rna_var_index[gene]]
        raw = np.asarray(col.toarray()).ravel() if sp.issparse(col) else np.asarray(col).ravel()
        expr_dict[gene] = np.log1p(raw.astype(np.float32) / row_sums * 1e4)

    return expr_dict, list(rna.obs_names)


def plot_da_umap_expr(adata_act, mdata, top_assocs, groupby_key,
                      dataset, mode, out_path, label):
    """UMAP panels coloured by log-normalised RNA expression of the DA association genes."""
    log = logging.getLogger("association_activity")
    genes = [a.split("::")[-1] if "::" in a else a for a in top_assocs]
    expr_dict, rna_barcodes = _get_expr_matrix(mdata, genes)

    if not expr_dict:
        log.warning("No RNA expression found for DA genes (%s) — skipping", label)
        _empty_fig(out_path, f"No RNA expression data — {label}")
        return

    rna_bc_index = {b: i for i, b in enumerate(rna_barcodes)}
    act_barcodes  = list(adata_act.obs_names)

    n = min(len(top_assocs), 9)
    ncols = 3
    nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(ncols * 5, nrows * 4))
    axes = axes.ravel()

    for i, assoc in enumerate(top_assocs[:n]):
        ax   = axes[i]
        gene = genes[i]
        if gene not in expr_dict:
            ax.set_visible(False)
            continue

        # Map RNA expression to activity-matrix cell order
        src = expr_dict[gene]
        vals = np.array([src[rna_bc_index[b]] if b in rna_bc_index else np.nan
                         for b in act_barcodes], dtype=np.float32)

        tmp = f"__expr_{i}"
        adata_act.obs[tmp] = vals
        if "::" in assoc:
            gh, gn = assoc.split("::", 1)
            title = f"{gh[:18]}::{gn[:20]}\n(expr)"
        else:
            title = f"{assoc[:40]}\n(expr)"
        sc.pl.umap(adata_act, color=tmp, ax=ax, show=False,
                   title=title, color_map="Blues")
        del adata_act.obs[tmp]

    for ax in axes[n:]:
        ax.set_visible(False)

    fig.suptitle(f"{dataset} — {mode}\nRNA expression — top DA genes ({label})",
                 fontsize=12, fontweight="bold")
    fig.tight_layout()
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    log.info("Saved DA expr UMAP: %s", out_path)


def plot_da_heatmap_expr(adata_act, mdata, df_markers, groupby_key,
                         dataset, mode, out_path, label, n_top=5):
    """Heatmap of mean log-normalised RNA expression for top DA genes × clusters."""
    log = logging.getLogger("association_activity")
    if df_markers is None or df_markers.empty:
        _empty_fig(out_path, f"No data — {label}")
        return

    # Collect ordered gene list (same order as the activity heatmap)
    var_index = {name: i for i, name in enumerate(adata_act.var_names)}
    clusters  = sorted(df_markers["cluster"].unique(), key=str)

    seen, ordered_assocs = set(), []
    for cl in clusters:
        sub   = df_markers[df_markers["cluster"] == cl].sort_values("rank")
        added = 0
        for a in sub["association"]:
            if added >= n_top:
                break
            if a in var_index and a not in seen:
                ordered_assocs.append(a)
                seen.add(a)
                added += 1

    ordered_genes = [a.split("::")[-1] if "::" in a else a for a in ordered_assocs]
    expr_dict, rna_barcodes = _get_expr_matrix(mdata, ordered_genes)

    if not expr_dict:
        log.warning("No RNA expression data for DA heatmap expr (%s) — skipping", label)
        _empty_fig(out_path, f"No RNA expression data — {label}")
        return

    rna_bc_index  = {b: i for i, b in enumerate(rna_barcodes)}
    act_barcodes  = list(adata_act.obs_names)
    obs_labels    = adata_act.obs[groupby_key].astype(str)

    # Build mean-expression matrix: gene × cluster
    mean_mat = {}
    for cl in clusters:
        mask = (obs_labels == str(cl)).values
        act_cells_in_cl = [b for b, m in zip(act_barcodes, mask) if m]
        rna_idx = [rna_bc_index[b] for b in act_cells_in_cl if b in rna_bc_index]
        mean_col = []
        for gene in ordered_genes:
            if gene in expr_dict and rna_idx:
                mean_col.append(float(expr_dict[gene][rna_idx].mean()))
            else:
                mean_col.append(np.nan)
        mean_mat[str(cl)] = mean_col

    heat_df = pd.DataFrame(mean_mat, index=ordered_genes)
    row_labels = [
        f"{a.split('::')[0][:18]}::{a.split('::')[1][:20]}" if "::" in a else a[:45]
        for a in ordered_assocs
    ]
    heat_df.index = row_labels

    fig, ax = plt.subplots(figsize=(max(6, len(clusters) * 1.3),
                                    max(6, len(ordered_genes) * 0.38 + 2)))
    sns.heatmap(heat_df, ax=ax, cmap="Blues", linewidths=0.3, linecolor="white",
                cbar_kws={"label": "Mean log-norm expression", "shrink": 0.6})
    ax.set_title(f"{dataset} — {mode}\nRNA expression — top DA genes ({label})",
                 fontsize=11, fontweight="bold")
    ax.set_xlabel("Cluster")
    ax.set_ylabel("Association (gene)")
    ax.tick_params(axis="y", labelsize=7)
    fig.tight_layout()
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    log.info("Saved DA expr heatmap: %s", out_path)


_SPOTLIGHT_ASSOCS = ["GH02J086783::CD8A", "GH14J099255::BCL11B"]


def plot_pbmc_spotlight(adata_act, dataset, mode, out_path):
    """4-panel UMAP: activity clusters, cell types, activity of two spotlight associations."""
    log = logging.getLogger("association_activity")
    fig, axes = plt.subplots(2, 2, figsize=(12, 10))
    axes = axes.ravel()

    sc.pl.umap(adata_act, color="clusters", ax=axes[0], show=False,
               title="Activity clusters")

    ct_col = "cell_type_remapped" if "cell_type_remapped" in adata_act.obs.columns else "cell_type"
    sc.pl.umap(adata_act, color=ct_col, ax=axes[1], show=False, title="Cell types")

    var_list = list(adata_act.var_names)
    for ax, assoc in zip(axes[2:], _SPOTLIGHT_ASSOCS):
        if assoc in var_list:
            idx = var_list.index(assoc)
            col = adata_act.X[:, idx]
            vals = (col.toarray() if sp.issparse(col) else np.asarray(col)).ravel().astype(float)
            _key = f"_spot_{idx}"
            adata_act.obs[_key] = vals
            sc.pl.umap(adata_act, color=_key, ax=ax, show=False,
                       title=assoc, color_map="YlOrRd",
                       colorbar_loc="right")
            del adata_act.obs[_key]
        else:
            ax.text(0.5, 0.5, f"Association not found:\n{assoc}",
                    ha="center", va="center", transform=ax.transAxes, fontsize=9)
            ax.axis("off")
            log.warning("Spotlight association not in var_names: %s", assoc)

    fig.suptitle(f"{dataset} — {mode}  |  PBMC spotlight", fontsize=12, fontweight="bold")
    fig.tight_layout()
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    log.info("Saved PBMC spotlight UMAP: %s", out_path)


def _empty_fig(path, msg):
    """Save a placeholder figure when there is no data to plot."""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fig, ax = plt.subplots(figsize=(4, 3))
    ax.text(0.5, 0.5, msg, ha="center", va="center", transform=ax.transAxes, fontsize=11)
    ax.axis("off")
    fig.savefig(path, dpi=100)
    plt.close(fig)


# ── Orchestration ────────────────────────────────────────────────────────────

def run(params):
    log = logging.getLogger("association_activity")

    sc.settings.n_jobs = params["threads"]
    sc.settings.verbosity = 2

    dataset = params["dataset"]
    mode    = params["mode"]

    # --- Load inputs ---
    log.info("Loading %s", params["h5mu"])
    mdata = mu.read(params["h5mu"])

    atac_adata = mdata.mod["atac"]
    log.info("ATAC modality: %d cells × %d peaks", *atac_adata.shape)

    conserved_df  = pd.read_csv(params["conserved"])
    peak_gh_df    = pd.read_csv(params["peak_gh_mapping"])
    peak_tss_df   = pd.read_csv(params["peak_tss_mapping"])
    rna_leiden_df = pd.read_csv(params["rna_leiden"], index_col=0)

    log.info("Conserved associations: %d rows", len(conserved_df))
    log.info("peak_gh_mapping: %d rows", len(peak_gh_df))
    log.info("peak_tss_mapping: %d rows", len(peak_tss_df))

    # --- Build activity matrix ---
    activity_matrix, association_names = build_activity_matrix(
        atac_adata, conserved_df, peak_gh_df, peak_tss_df
    )
    log.info("Activity matrix shape: %s", activity_matrix.shape)

    # --- Process AnnData ---
    adata_act = process_activity_anndata(
        activity_matrix, association_names, atac_adata, params["threads"]
    )
    log.info(
        "Leiden clusters: %d  (resolution=0.5)",
        adata_act.obs["clusters"].nunique(),
    )

    # --- Populate adata_act.obs with all reference labels (done once, before DA) ---
    rna_col = rna_leiden_df["leiden"].astype(str).reindex(adata_act.obs_names)
    adata_act.obs["rna_clusters"] = pd.Categorical(rna_col)

    atac_cls = mdata.mod["atac"].obs.get("clusters")
    if atac_cls is not None:
        adata_act.obs["atac_clusters"] = pd.Categorical(
            atac_cls.astype(str).reindex(adata_act.obs_names))

    gh_cls = mdata.mod["GH"].obs.get("clusters")
    if gh_cls is not None:
        adata_act.obs["gh_clusters"] = pd.Categorical(
            gh_cls.astype(str).reindex(adata_act.obs_names))

    celltype = mdata.obs.get("Predicted_ID")
    if celltype is not None:
        ct_series = celltype.reindex(adata_act.obs_names)
        adata_act.obs["cell_type"] = ct_series
        remapped = ct_series.map(lambda x: _PBMC_CT_REMAP.get(x, x) if pd.notna(x) else np.nan)
        adata_act.obs["cell_type_remapped"] = pd.Categorical(remapped)

    adata_act.obs["n_active"] = np.asarray((adata_act.X > 0).sum(axis=1)).ravel()

    # --- Save h5ad ---
    os.makedirs(os.path.dirname(params["h5ad"]), exist_ok=True)
    adata_act.write_h5ad(params["h5ad"])
    log.info("Saved activity AnnData: %s", params["h5ad"])

    # --- Cluster comparison ---
    ari_ami_df = compare_clusters(adata_act, mdata, rna_leiden_df)

    os.makedirs(os.path.dirname(params["ari_ami_csv"]), exist_ok=True)
    ari_ami_df.to_csv(params["ari_ami_csv"], index=False)
    log.info("Saved ARI/AMI table: %s", params["ari_ami_csv"])

    # --- UMAP overview ---
    plot_umap_panels(adata_act, mdata, rna_leiden_df, dataset, mode, params["umap_png"])
    log.info("Saved UMAP figure: %s", params["umap_png"])

    plot_ari_ami_heatmap(ari_ami_df, dataset, mode, params["heatmap_png"])
    log.info("Saved heatmap: %s", params["heatmap_png"])

    # --- Differential activity ---
    da_tasks = [
        ("rna_clusters", params["da_umap_rna"],      params["da_heatmap_rna"],
                         params["da_umap_rna_expr"], params["da_heatmap_rna_expr"],
                         "RNA clusters"),
        ("clusters",     params["da_umap_activity"],  params["da_heatmap_activity"],
                         params["da_umap_activity_expr"], params["da_heatmap_activity_expr"],
                         "Activity clusters"),
    ]
    for groupby_key, umap_out, heatmap_out, umap_expr_out, heatmap_expr_out, label in da_tasks:
        df_markers, top_assocs = run_differential_activity(adata_act, groupby_key, n_top=5)
        plot_da_umap(adata_act, top_assocs, groupby_key, dataset, mode, umap_out, label)
        plot_da_heatmap(adata_act, df_markers, groupby_key, dataset, mode,
                        heatmap_out, label, n_top=5)
        plot_da_umap_expr(adata_act, mdata, top_assocs, groupby_key,
                          dataset, mode, umap_expr_out, label)
        plot_da_heatmap_expr(adata_act, mdata, df_markers, groupby_key,
                             dataset, mode, heatmap_expr_out, label, n_top=5)

    # --- Cell-type DA (PBMC with annotated cell types only) ---
    _ct_outputs = [
        params["da_umap_celltype"], params["da_heatmap_celltype"],
        params["da_umap_celltype_expr"], params["da_heatmap_celltype_expr"],
    ]
    _macro_groups = set(_PBMC_CT_REMAP.values())
    _ct_col = adata_act.obs.get("cell_type_remapped")
    _ct_mask = (_ct_col is not None) and _ct_col.isin(_macro_groups).any()
    if _ct_mask:
        # Restrict to cells with a canonical macro group label (same as specificity plot)
        _valid = adata_act.obs["cell_type_remapped"].isin(_macro_groups)
        adata_ct = adata_act[_valid].copy()
        adata_ct.obs["cell_type_remapped"] = pd.Categorical(
            adata_ct.obs["cell_type_remapped"].astype(str)
        )
        log.info("Cell-type DA: %d cells across %d macro groups",
                 adata_ct.n_obs, adata_ct.obs["cell_type_remapped"].nunique())
        df_ct, top_ct = run_differential_activity(adata_ct, "cell_type_remapped", n_top=5)
        # Pass adata_ct for DA/heatmap (restricted cells), but adata_act for UMAP coordinates
        plot_da_umap(adata_act, top_ct, "cell_type_remapped",
                     dataset, mode, params["da_umap_celltype"], "Cell types")
        plot_da_heatmap(adata_ct, df_ct, "cell_type_remapped",
                        dataset, mode, params["da_heatmap_celltype"], "Cell types", n_top=5)
        plot_da_umap_expr(adata_act, mdata, top_ct, "cell_type_remapped",
                          dataset, mode, params["da_umap_celltype_expr"], "Cell types")
        plot_da_heatmap_expr(adata_ct, mdata, df_ct, "cell_type_remapped",
                             dataset, mode, params["da_heatmap_celltype_expr"], "Cell types",
                             n_top=5)
        log.info("Cell-type DA plots saved.")
        plot_pbmc_spotlight(adata_act, dataset, mode, params["umap_pbmc_spotlight"])
    else:
        for _p in _ct_outputs:
            _empty_fig(_p, "No annotated cell types for this dataset")
        _empty_fig(params["umap_pbmc_spotlight"], "No annotated cell types for this dataset")


# ── Entry point ──────────────────────────────────────────────────────────────

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(name)s] %(levelname)s: %(message)s",
)

params = _get_params()
run(params)
