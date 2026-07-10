#!/usr/bin/env python3
"""
cross_dataset_analysis.py - Cross-dataset and per-dataset gene overlap analyses.

Analysis 1 — Cross-dataset UpSet / intersection plot (per CIRCE mode)
    Load unique_conserved_associations.csv per dataset → set of gene symbols.
    UpSet plot (upsetplot) or fallback bar chart of exclusive intersection sizes.

Analysis 2 — Per-dataset 3-way Venn
    Set A  Expressed genes : RNA modality, expressed in ≥ 1 % of cells
    Set B  TSS accessible  : genes_with_accessible_tss.csv (union across modes)
    Set C  Conserved assoc.: unique_conserved_associations.csv (union across modes)
    3-way Venn (matplotlib_venn) or fallback bar chart + horizontal breakdown bar.

Analysis 3 — Summary plot across all datasets.

Snakemake interface
-------------------
input.conserved  : expand("TMPResults/{dataset}/{mode}/associations/unique_conserved_associations.csv")
input.h5mu       : expand("TMPResults/{dataset}/GH_cells.h5mu")
input.tss        : expand("TMPResults/{dataset}/{mode}/associations/genes_with_accessible_tss.csv")
output.upset     : expand("Results/cross_dataset/upset_{mode}.png")
output.per_dataset : expand("Results/cross_dataset/{dataset}_gene_overlap.png")
output.summary   : "Results/cross_dataset/gene_overlap_summary.png"
params.datasets  : list of dataset names
params.modes     : list of modes
params.results_dir : output directory
"""

import logging
import argparse
from pathlib import Path
from itertools import combinations

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import scipy.sparse as sp

try:
    import muon as mu
except ImportError as e:
    raise ImportError("muon is required for cross_dataset_analysis.py") from e

try:
    from matplotlib_venn import venn3
    HAS_VENN = True
except ImportError:
    HAS_VENN = False

try:
    from upsetplot import from_contents, UpSet
    HAS_UPSET = True
except ImportError:
    HAS_UPSET = False

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(name)s] %(levelname)s: %(message)s",
)
log = logging.getLogger("cross_dataset_analysis")

# ── Parameter handling ────────────────────────────────────────────────────────

def _get_params():
    try:
        _ = snakemake
        datasets = list(snakemake.params.datasets)
        modes    = list(snakemake.params.modes)
        results_dir = snakemake.params.results_dir

        # expand() produces a flat list ordered datasets × modes
        conserved_files = list(snakemake.input.conserved)
        tss_files       = list(snakemake.input.tss)
        h5mu_files      = list(snakemake.input.h5mu)

        conserved_map = {}
        tss_map       = {}
        for i, (ds, mode) in enumerate([(d, m) for d in datasets for m in modes]):
            conserved_map[(ds, mode)] = conserved_files[i]
            tss_map[(ds, mode)]       = tss_files[i]

        h5mu_map = {ds: h5mu_files[i] for i, ds in enumerate(datasets)}

        return dict(datasets=datasets, modes=modes,
                    conserved_map=conserved_map, tss_map=tss_map,
                    h5mu_map=h5mu_map, results_dir=results_dir)
    except NameError:
        pass

    p = argparse.ArgumentParser(description="Cross-dataset and gene overlap analyses")
    p.add_argument("--datasets",       nargs="+", required=True)
    p.add_argument("--modes",          nargs="+", default=["metacells", "singlecell"])
    p.add_argument("--results-dir",    default="Results/cross_dataset/")
    p.add_argument("--tmpresults-dir", default="TMPResults/")
    a = p.parse_args()

    base = a.tmpresults_dir.rstrip("/")
    conserved_map = {
        (ds, mode): f"{base}/{ds}/{mode}/associations/unique_conserved_associations.csv"
        for ds in a.datasets for mode in a.modes
    }
    tss_map = {
        (ds, mode): f"{base}/{ds}/{mode}/associations/genes_with_accessible_tss.csv"
        for ds in a.datasets for mode in a.modes
    }
    h5mu_map = {ds: f"{base}/{ds}/GH_cells.h5mu" for ds in a.datasets}

    return dict(datasets=a.datasets, modes=a.modes,
                conserved_map=conserved_map, tss_map=tss_map,
                h5mu_map=h5mu_map, results_dir=a.results_dir)


# ── Data loaders ──────────────────────────────────────────────────────────────

def _load_conserved_genes(path):
    """Return set of gene symbols from unique_conserved_associations.csv."""
    df = pd.read_csv(path)
    if "symbol" in df.columns:
        return set(df["symbol"].dropna())
    return set()


def _load_conserved_pairs(path):
    """Return set of GHid_symbol pair strings from unique_conserved_associations.csv."""
    df = pd.read_csv(path)
    if "association" in df.columns:
        return set(df["association"].dropna())
    if "GHid" in df.columns and "symbol" in df.columns:
        return set((df["GHid"].astype(str) + "_" + df["symbol"].astype(str)).dropna())
    return set()


def _load_conserved_pairs_for_genes(path, gene_set):
    """Return conserved pairs filtered to those whose gene symbol is in gene_set."""
    df = pd.read_csv(path)
    if "symbol" in df.columns:
        df = df[df["symbol"].isin(gene_set)]
    if "association" in df.columns:
        return set(df["association"].dropna())
    if "GHid" in df.columns and "symbol" in df.columns:
        return set((df["GHid"].astype(str) + "_" + df["symbol"].astype(str)).dropna())
    return set()


def _load_tss_genes(path):
    """Return set of gene names from genes_with_accessible_tss.csv."""
    df = pd.read_csv(path)
    if "Gene" in df.columns:
        return set(df["Gene"].dropna())
    return set()


def _load_expressed_genes(h5mu_path, min_cells_pct=0.01):
    """Return genes expressed in ≥ min_cells_pct fraction of cells (RNA modality)."""
    log.info("Loading RNA from %s", h5mu_path)
    mdata = mu.read(h5mu_path)
    adata = mdata.mod.get("rna", mdata.mod.get("Gene Expression"))
    if adata is None:
        raise KeyError(f"No RNA modality in {h5mu_path}")

    X = adata.X
    if sp.issparse(X):
        expressed_frac = np.array((X > 0).mean(axis=0)).flatten()
    else:
        expressed_frac = (X > 0).mean(axis=0)

    genes = set(np.array(adata.var_names)[expressed_frac >= min_cells_pct])
    log.info("  Expressed genes (≥ %.1f%% cells): %d", min_cells_pct * 100, len(genes))
    return genes


# ── Analysis 1: Cross-dataset UpSet / intersection plot ──────────────────────

def _plot_upset_colored(sets, title, out_path):
    """
    Colored UpSet plot where bars are tinted by intersection degree:
      1 dataset  → lightest colour
      N datasets → darkest colour (plasma colormap)
    Falls back to a bar chart when upsetplot is not installed or all sets are empty.
    """
    import matplotlib.colors as mcolors

    ds_names = list(sets.keys())
    n = len(ds_names)

    if HAS_UPSET and any(len(s) > 0 for s in sets.values()):
        data = from_contents(sets)
        degree_colors = plt.cm.plasma(np.linspace(0.15, 0.85, n))

        upset = UpSet(data, show_counts=True, totals_plot_elements=3)
        for degree in range(1, n + 1):
            try:
                upset.style_subsets(
                    min_degree=degree, max_degree=degree,
                    facecolor=mcolors.to_hex(degree_colors[degree - 1])
                )
            except Exception:
                pass  # subset may not exist for this degree

        fig = plt.figure(figsize=(14, 8))
        upset.plot(fig)

        # Degree legend in the intersection-count axes (first axes)
        from matplotlib.patches import Patch
        legend_handles = [
            Patch(facecolor=mcolors.to_hex(degree_colors[i]),
                  label=f"Shared by {i + 1} dataset(s)")
            for i in range(n)
        ]
        fig.suptitle(title, fontsize=12, fontweight="bold", y=1.02)

        # Place the degree legend in the top-left white space of the figure
        fig.legend(
            handles=legend_handles,
            loc="upper left",
            bbox_to_anchor=(0.0, 0.98),
            bbox_transform=fig.transFigure,
            fontsize=8,
            framealpha=0.9,
            title="Intersection degree",
        )

        fig.savefig(out_path, dpi=150, bbox_inches="tight")
        plt.close(fig)
    else:
        _intersection_bar(sets, title, out_path)

    log.info("Saved: %s", out_path)


def plot_cross_dataset(datasets, mode, conserved_map, results_dir):
    """Colored UpSet plot of conserved GENES shared across datasets."""
    log.info("Cross-dataset gene plot — mode: %s", mode)
    sets = {}
    for ds in datasets:
        path = conserved_map.get((ds, mode))
        if path and Path(path).exists():
            sets[ds] = _load_conserved_genes(path)
            log.info("  %s: %d conserved genes", ds, len(sets[ds]))
        else:
            log.warning("  Missing: %s", path)
            sets[ds] = set()

    _plot_upset_colored(
        sets,
        title=f"Cross-dataset conserved genes ({mode})\nEach bar = genes in exactly that combination of datasets",
        out_path=Path(results_dir) / f"upset_{mode}.png"
    )


def plot_cross_dataset_assoc(datasets, mode, conserved_map, results_dir):
    """Colored UpSet plot of conserved GH-gene ASSOCIATIONS (pairs) shared across datasets."""
    log.info("Cross-dataset association plot — mode: %s", mode)
    sets = {}
    for ds in datasets:
        path = conserved_map.get((ds, mode))
        if path and Path(path).exists():
            sets[ds] = _load_conserved_pairs(path)
            log.info("  %s: %d cross-supported associations", ds, len(sets[ds]))
        else:
            log.warning("  Missing: %s", path)
            sets[ds] = set()

    _plot_upset_colored(
        sets,
        title=f"Cross-dataset cross-supported GH–gene associations ({mode})\nEach bar = associations in exactly that combination of datasets",
        out_path=Path(results_dir) / f"upset_assoc_{mode}.png"
    )


def plot_cross_dataset_core_assoc(datasets, modes, conserved_map, results_dir):
    """
    For each mode, find genes conserved in ALL datasets (core genes), then
    restrict each dataset's cross-supported associations to those core genes and
    produce a colored UpSet plot of the resulting filtered associations.
    """
    for mode in modes:
        log.info("Core-gene association plot — mode: %s", mode)

        # 1. Compute core genes: intersection across all datasets
        gene_sets = []
        for ds in datasets:
            path = conserved_map.get((ds, mode))
            if path and Path(path).exists():
                gene_sets.append(_load_conserved_genes(path))
            else:
                gene_sets.append(set())

        if not all(len(s) > 0 for s in gene_sets):
            log.warning("  Skipping mode %s — one or more datasets have no conserved genes", mode)
            continue

        core_genes = set.intersection(*gene_sets)
        log.info("  Core genes shared by all %d datasets: %d", len(datasets), len(core_genes))

        if not core_genes:
            log.warning("  No core genes for mode %s — skipping", mode)
            continue

        # 2. Filter each dataset's associations to core genes
        sets = {}
        for ds in datasets:
            path = conserved_map.get((ds, mode))
            if path and Path(path).exists():
                sets[ds] = _load_conserved_pairs_for_genes(path, core_genes)
                log.info("  %s: %d associations involving core genes", ds, len(sets[ds]))
            else:
                sets[ds] = set()

        _plot_upset_colored(
            sets,
            title=(
                f"Cross-supported associations within core genes ({mode})\n"
                f"Restricted to {len(core_genes):,} genes shared by all datasets"
            ),
            out_path=Path(results_dir) / f"upset_core_assoc_{mode}.png"
        )


def plot_cross_dataset_expressed_assoc(datasets, modes, conserved_map, h5mu_map, results_dir):
    """
    For each mode, restrict each dataset's cross-supported associations to genes
    that are expressed in that dataset's RNA modality (≥ 1% of cells), then
    produce a colored UpSet plot of the resulting per-dataset filtered sets.
    """
    for mode in modes:
        log.info("Expressed-gene association plot — mode: %s", mode)

        sets = {}
        expressed_per_ds = {}
        for ds in datasets:
            expressed = _load_expressed_genes(h5mu_map[ds])
            expressed_per_ds[ds] = expressed
            path = conserved_map.get((ds, mode))
            if path and Path(path).exists():
                sets[ds] = _load_conserved_pairs_for_genes(path, expressed)
                log.info("  %s: %d associations with expressed genes", ds, len(sets[ds]))
            else:
                log.warning("  Missing: %s", path)
                sets[ds] = set()

        _plot_upset_colored(
            sets,
            title=(
                f"Cross-supported associations (expressed-gene filter, {mode})\n"
                "Each dataset filtered to its own expressed genes (≥ 1% cells)"
            ),
            out_path=Path(results_dir) / f"upset_expressed_assoc_{mode}.png"
        )

    return expressed_per_ds  # reusable by _save_set_lists


def _save_set_lists(datasets, modes, conserved_map, results_dir, expressed_per_ds=None):
    """
    Save CSV membership tables and list files to results_dir/lists/.

    Per mode:
      lists/genes_{mode}.csv                  — one row per gene, binary membership per dataset + n_datasets
      lists/core_genes_{mode}.csv             — genes conserved in ALL datasets
      lists/assoc_{mode}.csv                  — one row per association, binary membership per dataset
      lists/core_assoc_{mode}.csv             — associations present in ALL datasets
      lists/core_assoc_{ds}_{mode}.csv        — associations involving core genes, per dataset
      lists/expressed_assoc_{ds}_{mode}.csv   — cross-supported associations filtered to expressed genes per dataset
    """
    lists_dir = Path(results_dir) / "lists"
    lists_dir.mkdir(parents=True, exist_ok=True)
    log.info("Saving set lists to %s", lists_dir)

    for mode in modes:
        # --- Gene membership table ---
        gene_sets = {}
        assoc_sets = {}
        for ds in datasets:
            path = conserved_map.get((ds, mode))
            if path and Path(path).exists():
                gene_sets[ds] = _load_conserved_genes(path)
                assoc_sets[ds] = _load_conserved_pairs(path)
            else:
                gene_sets[ds] = set()
                assoc_sets[ds] = set()

        all_genes = set.union(*gene_sets.values()) if gene_sets else set()
        if all_genes:
            rows = []
            for g in sorted(all_genes):
                row = {"gene": g}
                for ds in datasets:
                    row[f"in_{ds.replace('10X_multiome_', '')}"] = int(g in gene_sets[ds])
                row["n_datasets"] = sum(int(g in gene_sets[ds]) for ds in datasets)
                rows.append(row)
            pd.DataFrame(rows).to_csv(lists_dir / f"genes_{mode}.csv", index=False)
            log.info("  Saved genes_%s.csv (%d genes)", mode, len(rows))

            # Core genes
            core_genes = set.intersection(*gene_sets.values()) if all(gene_sets.values()) else set()
            if core_genes:
                pd.DataFrame(sorted(core_genes), columns=["gene"]).to_csv(
                    lists_dir / f"core_genes_{mode}.csv", index=False
                )
                log.info("  Saved core_genes_%s.csv (%d genes)", mode, len(core_genes))

                # Core associations per dataset (filtered to core genes)
                all_core_assoc = {}
                for ds in datasets:
                    path = conserved_map.get((ds, mode))
                    if path and Path(path).exists():
                        filtered = _load_conserved_pairs_for_genes(path, core_genes)
                    else:
                        filtered = set()
                    all_core_assoc[ds] = filtered
                    pd.DataFrame(sorted(filtered), columns=["association"]).to_csv(
                        lists_dir / f"core_assoc_{ds}_{mode}.csv", index=False
                    )
                    log.info("  Saved core_assoc_%s_%s.csv (%d assoc)", ds, mode, len(filtered))

                # Associations conserved in ALL datasets (over core genes)
                if all(all_core_assoc.values()):
                    common_core = set.intersection(*all_core_assoc.values())
                    pd.DataFrame(sorted(common_core), columns=["association"]).to_csv(
                        lists_dir / f"core_assoc_{mode}.csv", index=False
                    )
                    log.info("  Saved core_assoc_%s.csv (%d assoc)", mode, len(common_core))

        # --- Association membership table ---
        all_assoc = set.union(*assoc_sets.values()) if assoc_sets else set()
        if all_assoc:
            rows = []
            for a in sorted(all_assoc):
                row = {"association": a}
                for ds in datasets:
                    row[f"in_{ds.replace('10X_multiome_', '')}"] = int(a in assoc_sets[ds])
                row["n_datasets"] = sum(int(a in assoc_sets[ds]) for ds in datasets)
                rows.append(row)
            out_assoc = lists_dir / f"assoc_{mode}.csv"
            pd.DataFrame(rows).to_csv(out_assoc, index=False)
            log.info("  Saved assoc_%s.csv (%d associations)", mode, len(rows))

            # Associations conserved in ALL datasets (no gene filter)
            common_assoc = set.intersection(*assoc_sets.values()) if all(assoc_sets.values()) else set()
            if common_assoc:
                pd.DataFrame(sorted(common_assoc), columns=["association"]).to_csv(
                    lists_dir / f"assoc_all_datasets_{mode}.csv", index=False
                )
                log.info("  Saved assoc_all_datasets_%s.csv (%d assoc)", mode, len(common_assoc))

        # --- Expressed-gene-filtered associations per dataset ---
        if expressed_per_ds:
            exp_assoc_sets = {}
            for ds in datasets:
                expressed = expressed_per_ds.get(ds, set())
                path = conserved_map.get((ds, mode))
                if path and Path(path).exists() and expressed:
                    filtered = _load_conserved_pairs_for_genes(path, expressed)
                else:
                    filtered = set()
                exp_assoc_sets[ds] = filtered
                pd.DataFrame(sorted(filtered), columns=["association"]).to_csv(
                    lists_dir / f"expressed_assoc_{ds}_{mode}.csv", index=False
                )
                log.info("  Saved expressed_assoc_%s_%s.csv (%d assoc)", ds, mode, len(filtered))

            # Membership table across datasets
            all_exp_assoc = set.union(*exp_assoc_sets.values()) if exp_assoc_sets else set()
            if all_exp_assoc:
                rows = []
                for a in sorted(all_exp_assoc):
                    row = {"association": a}
                    for ds in datasets:
                        row[f"in_{ds.replace('10X_multiome_', '')}"] = int(a in exp_assoc_sets[ds])
                    row["n_datasets"] = sum(int(a in exp_assoc_sets[ds]) for ds in datasets)
                    rows.append(row)
                pd.DataFrame(rows).to_csv(lists_dir / f"expressed_assoc_{mode}.csv", index=False)
                log.info("  Saved expressed_assoc_%s.csv (%d associations)", mode, len(rows))


def _intersection_bar(sets, title, out_path):
    """Fallback: exclusive-intersection bar chart (when upsetplot is unavailable)."""
    import matplotlib.colors as mcolors
    ds_names = list(sets.keys())
    n = len(ds_names)
    rows = []

    for r in range(1, n + 1):
        for combo in combinations(range(n), r):
            s = set.intersection(*[sets[ds_names[i]] for i in combo])
            others = set.union(*[sets[ds_names[i]] for i in range(n) if i not in combo]) \
                     if r < n else set()
            exclusive = s - others
            label = " ∩\n".join([ds_names[i].replace("10X_multiome_", "") for i in combo])
            rows.append({"label": label, "count": len(exclusive), "n_sets": r})

    df = pd.DataFrame(rows).sort_values("count", ascending=False).head(25)
    degree_colors = plt.cm.plasma(np.linspace(0.15, 0.85, n))
    colors = [mcolors.to_hex(degree_colors[r - 1]) for r in df["n_sets"]]

    fig, ax = plt.subplots(figsize=(14, 6))
    ax.bar(range(len(df)), df["count"], color=colors)
    ax.set_xticks(range(len(df)))
    ax.set_xticklabels(df["label"], rotation=45, ha="right", fontsize=7)
    ax.set_ylabel("Items (exclusive intersection)")
    ax.set_title(title.split("\n")[0], fontweight="bold")

    from matplotlib.patches import Patch
    legend = [Patch(facecolor=mcolors.to_hex(degree_colors[i]),
                    label=f"Shared by {i+1} dataset(s)") for i in range(n)]
    ax.legend(handles=legend, loc="upper right")
    fig.tight_layout()
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)


# ── Analysis 2: Per-dataset 3-way overlap ────────────────────────────────────

def plot_gene_overlap(dataset, modes, conserved_map, tss_map, h5mu_path, results_dir):
    """3-way Venn + breakdown bar: expressed / TSS accessible / in cross-supported associations."""

    # Aggregate both modes (union)
    conserved_genes = set()
    tss_genes = set()
    for mode in modes:
        p = conserved_map.get((dataset, mode))
        if p and Path(p).exists():
            conserved_genes |= _load_conserved_genes(p)
        p = tss_map.get((dataset, mode))
        if p and Path(p).exists():
            tss_genes |= _load_tss_genes(p)

    expressed_genes = _load_expressed_genes(h5mu_path)

    A, B, C = expressed_genes, tss_genes, conserved_genes
    log.info("Dataset %s — expressed: %d | TSS: %d | conserved: %d",
             dataset, len(A), len(B), len(C))

    fig, axes = plt.subplots(1, 2, figsize=(16, 7))

    # Left panel: Venn or fallback
    if HAS_VENN:
        venn3([A, B, C],
              set_labels=("Expressed\ngenes", "TSS\naccessible", "Cross-supported\nassociations"),
              ax=axes[0])
        axes[0].set_title(f"{dataset.replace('10X_multiome_', '')}\nGene set overlaps",
                          fontweight="bold")
    else:
        _venn_bar_fallback(A, B, C, ["Expressed", "TSS accessible", "Cross-supported assoc."],
                           axes[0], title=f"{dataset.replace('10X_multiome_', '')} — overlaps")

    # Right panel: horizontal bar breakdown
    labels = [
        "Expressed only",
        "TSS accessible only",
        "Cross-supported assoc. only",
        "Expressed ∩ TSS",
        "Expressed ∩ Cross-supported",
        "TSS ∩ Cross-supported",
        "All three",
    ]
    counts = [
        len(A - B - C),
        len(B - A - C),
        len(C - A - B),
        len((A & B) - C),
        len((A & C) - B),
        len((B & C) - A),
        len(A & B & C),
    ]
    colors = ["#4e79a7", "#59a14f", "#e15759", "#f28e2b", "#76b7b2", "#edc948", "#b07aa1"]
    bars = axes[1].barh(range(len(labels)), counts, color=colors)
    axes[1].set_yticks(range(len(labels)))
    axes[1].set_yticklabels(labels)
    axes[1].set_xlabel("Number of genes")
    axes[1].set_title("Exclusive and shared counts", fontweight="bold")
    max_c = max(counts) if max(counts) > 0 else 1
    for bar, cnt in zip(bars, counts):
        axes[1].text(bar.get_width() + max_c * 0.01,
                     bar.get_y() + bar.get_height() / 2,
                     str(cnt), va="center", fontsize=9)

    fig.suptitle(f"{dataset} — Gene overlap analysis", fontsize=13, fontweight="bold")
    fig.tight_layout()

    out = Path(results_dir) / f"{dataset}_gene_overlap.png"
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)
    log.info("Saved: %s", out)

    return dict(
        dataset=dataset,
        expressed=len(A), tss_accessible=len(B), conserved=len(C),
        expressed_only=len(A - B - C),
        tss_only=len(B - A - C),
        conserved_only=len(C - A - B),
        expressed_tss=len((A & B) - C),
        expressed_conserved=len((A & C) - B),
        tss_conserved=len((B & C) - A),
        all_three=len(A & B & C),
    )


def _venn_bar_fallback(A, B, C, labels, ax, title=""):
    cats = ["Only A", "Only B", "Only C", "A∩B", "A∩C", "B∩C", "A∩B∩C"]
    vals = [len(A - B - C), len(B - A - C), len(C - A - B),
            len((A & B) - C), len((A & C) - B), len((B & C) - A), len(A & B & C)]
    ax.bar(range(7), vals, color=plt.cm.Set2(np.linspace(0, 1, 7)))
    ax.set_xticks(range(7))
    ax.set_xticklabels(
        [c.replace("A", labels[0]).replace("B", labels[1]).replace("C", labels[2])
         for c in cats], rotation=45, ha="right", fontsize=7
    )
    ax.set_title(title, fontweight="bold")


# ── Analysis 3: Summary plot ──────────────────────────────────────────────────

def plot_summary(stats_list, results_dir):
    df = pd.DataFrame(stats_list)
    x = np.arange(len(df))
    w = 0.25
    short = [s.replace("10X_multiome_", "") for s in df["dataset"]]

    fig, axes = plt.subplots(1, 2, figsize=(18, 7))

    # Total set sizes
    axes[0].bar(x - w, df["expressed"],     w, label="Expressed",        color="#4e79a7", alpha=0.85)
    axes[0].bar(x,     df["tss_accessible"], w, label="TSS accessible",   color="#59a14f", alpha=0.85)
    axes[0].bar(x + w, df["conserved"],     w, label="Cross-supported assoc.", color="#e15759", alpha=0.85)
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(short, rotation=20, ha="right")
    axes[0].set_ylabel("Number of genes")
    axes[0].set_title("Total gene set sizes per dataset", fontweight="bold")
    axes[0].legend()

    # Stacked breakdown
    cats = [
        ("expressed_only",      "Expressed only",        "#4e79a7"),
        ("tss_only",            "TSS only",              "#59a14f"),
        ("conserved_only",      "Conserved only",        "#e15759"),
        ("expressed_tss",       "Expressed ∩ TSS",       "#f28e2b"),
        ("expressed_conserved", "Expressed ∩ Conserved", "#76b7b2"),
        ("tss_conserved",       "TSS ∩ Conserved",       "#edc948"),
        ("all_three",           "All three",             "#b07aa1"),
    ]
    bottom = np.zeros(len(df))
    for col, label, color in cats:
        vals = df[col].values.astype(float)
        axes[1].bar(x, vals, 0.5, bottom=bottom, label=label, color=color, alpha=0.85)
        bottom += vals

    axes[1].set_xticks(x)
    axes[1].set_xticklabels(short, rotation=20, ha="right")
    axes[1].set_ylabel("Number of genes")
    axes[1].set_title("Gene overlap breakdown per dataset", fontweight="bold")
    axes[1].legend(loc="upper right", fontsize=8)

    fig.suptitle("Cross-dataset gene overlap summary", fontsize=14, fontweight="bold")
    fig.tight_layout()

    out = Path(results_dir) / "gene_overlap_summary.png"
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)
    log.info("Saved: %s", out)


# ── Entry point ───────────────────────────────────────────────────────────────

def run(params):
    results_dir = Path(params["results_dir"])
    results_dir.mkdir(parents=True, exist_ok=True)

    # 1. Cross-dataset intersection per mode — genes, all associations, core-gene and expressed-gene associations
    for mode in params["modes"]:
        plot_cross_dataset(params["datasets"], mode,
                           params["conserved_map"], results_dir)
        plot_cross_dataset_assoc(params["datasets"], mode,
                                 params["conserved_map"], results_dir)
    plot_cross_dataset_core_assoc(params["datasets"], params["modes"],
                                  params["conserved_map"], results_dir)
    expressed_per_ds = plot_cross_dataset_expressed_assoc(
        params["datasets"], params["modes"],
        params["conserved_map"], params["h5mu_map"], results_dir
    )

    # 1b. Save set membership lists
    _save_set_lists(params["datasets"], params["modes"],
                    params["conserved_map"], results_dir,
                    expressed_per_ds=expressed_per_ds)

    # 2. Per-dataset 3-way gene overlap
    stats_list = []
    for ds in params["datasets"]:
        stats = plot_gene_overlap(
            ds, params["modes"],
            params["conserved_map"], params["tss_map"],
            params["h5mu_map"][ds], results_dir
        )
        stats_list.append(stats)

    # 3. Summary plot
    plot_summary(stats_list, results_dir)
    log.info("Cross-dataset analysis complete.")


params = _get_params()
run(params)
