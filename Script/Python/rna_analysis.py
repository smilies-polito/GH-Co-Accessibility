#!/usr/bin/env python3
"""
rna_analysis.py - Standard Scanpy RNA workflow on the RNA modality of a MuData object.

Runs: QC filtering → normalization → HVG selection → PCA → neighbors → UMAP →
Leiden clustering → UMAP plots coloured by cluster and QC metrics.

Snakemake interface
-------------------
input  : input_file  – path to TMPResults/{dataset}/GH_cells.h5mu
output : umap_png    – UMAP coloured by Leiden cluster
         qc_png      – violin plot of QC metrics
params : dataset     – dataset name (used in plot titles)
         n_top_genes – number of highly variable genes (default 2000)
         resolution  – Leiden resolution (default 0.5)
"""

import os
import logging
import argparse

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

try:
    import scanpy as sc
except ImportError as e:
    raise ImportError("scanpy is required for rna_analysis.py") from e

try:
    import muon as mu
except ImportError as e:
    raise ImportError("muon is required for rna_analysis.py") from e

# ── Snakemake / standalone detection ────────────────────────────────────────

def _get_params():
    try:
        _ = snakemake  # injected by Snakemake's script: directive
        return dict(
            input_file       = snakemake.input.input_file,
            umap_png         = snakemake.output.umap_png,
            qc_png           = snakemake.output.qc_png,
            leiden_csv       = snakemake.output.leiden_csv,
            marker_genes_csv = snakemake.output.marker_genes_csv,
            dataset          = snakemake.params.get("dataset", "dataset"),
            n_top_genes      = int(snakemake.params.get("n_top_genes", 2000)),
            resolution       = float(snakemake.params.get("resolution", 0.5)),
            threads          = snakemake.threads,
            cell_type_file   = snakemake.params.get("cell_type_file", ""),
        )
    except NameError:
        pass
    # standalone
    p = argparse.ArgumentParser(description="RNA Scanpy workflow on MuData .h5mu")
    p.add_argument("--input",        required=True,  help="Path to .h5mu file")
    p.add_argument("--umap-png",          required=True,  help="Output UMAP PNG")
    p.add_argument("--qc-png",            required=True,  help="Output QC violin PNG")
    p.add_argument("--leiden-csv",        required=True,  help="Output Leiden clusters CSV")
    p.add_argument("--marker-genes-csv",  required=True,  help="Output top-3 DE markers per cluster CSV")
    p.add_argument("--cell-type-file",    default="",     help="Optional cell_type_table.csv (PBMC only)")
    p.add_argument("--dataset",           default="dataset")
    p.add_argument("--n-top-genes",  type=int, default=2000)
    p.add_argument("--resolution",   type=float, default=0.5)
    p.add_argument("--threads",      type=int, default=1)
    a = p.parse_args()
    return dict(
        input_file       = a.input,
        umap_png         = a.umap_png,
        qc_png           = a.qc_png,
        leiden_csv       = a.leiden_csv,
        marker_genes_csv = a.marker_genes_csv,
        cell_type_file   = a.cell_type_file,
        dataset          = a.dataset,
        n_top_genes      = a.n_top_genes,
        resolution       = a.resolution,
        threads          = a.threads,
    )

# ── Main workflow ────────────────────────────────────────────────────────────

def run(params):
    log = logging.getLogger("rna_analysis")

    sc.settings.n_jobs = params["threads"]
    sc.settings.verbosity = 2
    dataset = params["dataset"]

    # --- 1. Load RNA modality -----------------------------------------------
    log.info("Loading %s", params["input_file"])
    mdata = mu.read(params["input_file"])
    adata = mdata.mod.get("rna", mdata.mod.get("Gene Expression"))
    if adata is None:
        raise KeyError(
            f"No 'rna' / 'Gene Expression' modality found in {params['input_file']}. "
            f"Available modalities: {list(mdata.mod.keys())}"
        )
    adata = adata.copy()
    log.info("RNA shape: %d cells × %d genes", *adata.shape)

    # --- 2. QC metrics -------------------------------------------------------
    adata.var["mt"] = adata.var_names.str.upper().str.startswith("MT-")
    sc.pp.calculate_qc_metrics(
        adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True
    )

    # --- 3. QC violin plot ---------------------------------------------------
    os.makedirs(os.path.dirname(params["qc_png"]), exist_ok=True)
    fig, axes = plt.subplots(1, 3, figsize=(12, 4))
    for ax, var in zip(axes, ["n_genes_by_counts", "total_counts", "pct_counts_mt"]):
        ax.violinplot(adata.obs[var], showmedians=True)
        ax.set_title(var)
        ax.set_xticks([])
    fig.suptitle(f"{dataset} – RNA QC", fontsize=13)
    fig.tight_layout()
    fig.savefig(params["qc_png"], dpi=150)
    plt.close(fig)
    log.info("QC plot saved: %s", params["qc_png"])

    # --- 4. Filtering --------------------------------------------------------
    sc.pp.filter_cells(adata, min_genes=200)
    sc.pp.filter_genes(adata, min_cells=3)
    adata = adata[adata.obs["pct_counts_mt"] < 25].copy()
    log.info("After QC filter: %d cells × %d genes", *adata.shape)

    # Remove mitochondrial genes before normalisation
    n_before = adata.n_vars
    adata = adata[:, ~adata.var["mt"]].copy()
    log.info("Removed %d MT genes → %d genes remaining", n_before - adata.n_vars, adata.n_vars)

    # --- 5. Normalisation & log1p -------------------------------------------
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.raw = adata  # keep raw counts for later plotting

    # --- 6. Highly variable genes -------------------------------------------
    sc.pp.highly_variable_genes(
        adata,
        n_top_genes=params["n_top_genes"],
        subset=True,
        flavor="seurat",
    )

    # --- 7. Scale → PCA → neighbours → UMAP --------------------------------
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, svd_solver="arpack")
    sc.pp.neighbors(adata, n_neighbors=15, n_pcs=30)
    sc.tl.umap(adata)

    # --- 8. Leiden clustering ------------------------------------------------
    sc.tl.leiden(adata, resolution=params["resolution"], key_added="leiden")
    log.info(
        "Leiden clusters (res=%.2f): %d",
        params["resolution"],
        adata.obs["leiden"].nunique(),
    )

    os.makedirs(os.path.dirname(params["leiden_csv"]), exist_ok=True)
    adata.obs[["leiden"]].to_csv(params["leiden_csv"])
    log.info("Leiden clusters saved: %s", params["leiden_csv"])

    # --- 8b. DE markers — top 3 per cluster (Wilcoxon on log-normalised data) --
    sc.tl.rank_genes_groups(adata, groupby="leiden", method="wilcoxon",
                            n_genes=3, use_raw=True)
    rgg = adata.uns["rank_genes_groups"]
    clusters = rgg["names"].dtype.names
    marker_records = []
    for cl in clusters:
        for i in range(min(3, len(rgg["names"][cl]))):
            marker_records.append({
                "cluster": cl,
                "gene":    rgg["names"][cl][i],
                "score":   float(rgg["scores"][cl][i]),
            })
    marker_df = pd.DataFrame(marker_records)
    os.makedirs(os.path.dirname(params["marker_genes_csv"]), exist_ok=True)
    marker_df.to_csv(params["marker_genes_csv"], index=False)
    log.info("Marker genes saved: %s  (%d clusters × ≤3 genes)",
             params["marker_genes_csv"], len(clusters))

    # --- 8c. Write leiden labels and optional cell-type labels back to h5mu --
    mdata.mod["rna"].obs["leiden"] = (
        adata.obs["leiden"].astype(str).reindex(mdata.mod["rna"].obs_names)
    )

    ct_file = params.get("cell_type_file", "")
    if ct_file and os.path.exists(ct_file):
        import pandas as _pd
        ct_df = _pd.read_csv(ct_file, index_col=0)
        pred_col = ct_df.columns[0] if "Predicted_ID" not in ct_df.columns else "Predicted_ID"
        mdata.obs["Predicted_ID"] = ct_df[pred_col].reindex(mdata.obs_names)
        log.info("Cell type labels injected from: %s  (%d cells annotated)",
                 ct_file, mdata.obs["Predicted_ID"].notna().sum())

    mdata.write(params["input_file"])
    log.info("h5mu updated in-place: %s", params["input_file"])

    # --- 9. UMAP plot --------------------------------------------------------
    os.makedirs(os.path.dirname(params["umap_png"]), exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))

    # colour by cluster
    sc.pl.umap(adata, color="leiden", ax=axes[0], show=False,
               title=f"{dataset} – Leiden (res={params['resolution']})")
    # colour by total counts
    sc.pl.umap(adata, color="total_counts", ax=axes[1], show=False,
               title=f"{dataset} – total counts", color_map="viridis")

    fig.tight_layout()
    fig.savefig(params["umap_png"], dpi=150)
    plt.close(fig)
    log.info("UMAP plot saved: %s", params["umap_png"])


# ── Entry point ──────────────────────────────────────────────────────────────

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(name)s] %(levelname)s: %(message)s",
)

params = _get_params()
run(params)
