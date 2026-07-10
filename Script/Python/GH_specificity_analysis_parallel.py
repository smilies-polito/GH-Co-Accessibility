#!/usr/bin/env python3
"""
GH_specificity_analysis_parallel.py
HIGHLY OPTIMIZED parallel version for calculating GH element specificity across cell types

Key optimizations:
1. Multiprocessing for parallel computation across GH elements
2. Vectorized operations for metrics calculation
3. Batch processing to reduce overhead
4. Pre-computed cell type masks
5. Sparse matrix optimizations
"""

import numpy as np
import pandas as pd
import muon as mu
from typing import Dict, List, Tuple
from sklearn.metrics import confusion_matrix
from multiprocessing import Pool, cpu_count
from functools import partial
import warnings
warnings.filterwarnings('ignore')


def remap_cell_types_in_obs(mdata, cell_type_mapping: Dict[str, List[str]], 
                            original_column: str = 'Predicted_ID',
                            new_column: str = 'Cell_Type_Remapped') -> None:
    """
    Remap cell types in MuData obs to broader categories
    
    Parameters:
    -----------
    mdata : MuData
        MuData object with cell type annotations
    cell_type_mapping : Dict[str, List[str]]
        Dictionary mapping new (broad) cell type names to lists of original cell type names
        Example: {"CD4+ T cells": ["CD4 Naive", "CD4 Memory"]}
    original_column : str
        Column name containing original cell type labels
    new_column : str
        New column name for remapped cell types
        
    Note:
    -----
    This modifies mdata.obs in place, adding a new column with remapped cell types
    """
    print("\n" + "=" * 70)
    print("Remapping Cell Types")
    print("=" * 70)
    
    # Create reverse mapping (original -> new)
    reverse_mapping = {}
    for new_ct, original_cts in cell_type_mapping.items():
        for orig_ct in original_cts:
            reverse_mapping[orig_ct] = new_ct
    
    # Apply mapping
    mdata.obs[new_column] = mdata.obs[original_column].map(reverse_mapping)
    
    # Count mappings
    original_types = mdata.obs[original_column].unique()
    mapped_types = mdata.obs[new_column].dropna().unique()
    unmapped_mask = mdata.obs[new_column].isna()
    
    print(f"\nOriginal cell types: {len(original_types)}")
    print(f"New cell types: {len(mapped_types)}")
    
    if unmapped_mask.any():
        unmapped_types = mdata.obs.loc[unmapped_mask, original_column].unique()
        print(f"Warning: {unmapped_mask.sum()} cells with unmapped types: {list(unmapped_types)}")
        # Keep original label for unmapped types
        mdata.obs.loc[unmapped_mask, new_column] = mdata.obs.loc[unmapped_mask, original_column]
    
    # Print mapping summary
    print("\nMapping summary:")
    for new_ct, original_cts in cell_type_mapping.items():
        n_cells = mdata.obs[mdata.obs[new_column] == new_ct].shape[0]
        print(f"  {new_ct}: {n_cells} cells from {original_cts}")
    
    print("=" * 70)


def binarize_vector(vector: np.ndarray, threshold: float = 0.0) -> np.ndarray:
    """Fast binarization using numpy"""
    return (vector > threshold).astype(np.int8)


def calculate_metrics_vectorized(y_true: np.ndarray, y_pred: np.ndarray) -> Dict[str, float]:
    """
    Vectorized calculation of all metrics at once.
    Much faster than calling sklearn functions separately.
    """
    # Calculate confusion matrix components
    tp = np.sum((y_true == 1) & (y_pred == 1))
    tn = np.sum((y_true == 0) & (y_pred == 0))
    fp = np.sum((y_true == 0) & (y_pred == 1))
    fn = np.sum((y_true == 1) & (y_pred == 0))
    
    # Avoid division by zero
    specificity = tn / (tn + fp) if (tn + fp) > 0 else 0.0
    sensitivity = tp / (tp + fn) if (tp + fn) > 0 else 0.0
    precision = tp / (tp + fp) if (tp + fp) > 0 else 0.0
    npv = tn / (tn + fn) if (tn + fn) > 0 else 0.0
    
    # F1 score
    f1 = 2 * precision * sensitivity / (precision + sensitivity) if (precision + sensitivity) > 0 else 0.0
    
    # Accuracy and balanced accuracy
    accuracy = (tp + tn) / (tp + tn + fp + fn) if (tp + tn + fp + fn) > 0 else 0.0
    balanced_accuracy = (sensitivity + specificity) / 2
    
    # Matthews Correlation Coefficient
    mcc_num = (tp * tn) - (fp * fn)
    mcc_den = np.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    mcc = mcc_num / mcc_den if mcc_den > 0 else 0.0
    
    return {
        'specificity': specificity,
        'sensitivity': sensitivity,
        'precision': precision,
        'npv': npv,
        'f1_score': f1,
        'accuracy': accuracy,
        'balanced_accuracy': balanced_accuracy,
        'mcc': mcc,
        'tp': int(tp),
        'tn': int(tn),
        'fp': int(fp),
        'fn': int(fn)
    }


def process_single_gh_element(args: Tuple) -> Tuple[str, Dict]:
    """
    Process a single GH element across all cell types.
    This function will be called in parallel.
    
    Args:
        args: Tuple of (gh_idx, gh_name, gh_vector, cell_type_masks, cell_type_names, 
                        safe_cell_type_names, threshold, metrics_to_include)
    
    Returns:
        Tuple of (gh_name, results_dict)
    """
    (gh_idx, gh_name, gh_vector, cell_type_masks, cell_type_names, 
     safe_cell_type_names, threshold, metrics_to_include, cell_type_counts) = args
    
    # Binarize GH vector once
    gh_binary = binarize_vector(gh_vector, threshold)
    
    results = {}
    
    # Store general info (same for all cell types)
    results['n_cells_total'] = len(gh_vector)
    results['n_cells_gh_positive'] = int(gh_binary.sum())
    results['n_cells_gh_negative'] = int((gh_binary == 0).sum())
    
    # Calculate metrics for each cell type
    for ct_idx, (cell_type, safe_name) in enumerate(zip(cell_type_names, safe_cell_type_names)):
        try:
            # Get pre-computed cell type mask
            y_true = cell_type_masks[ct_idx]
            
            # Calculate all metrics at once
            metrics = calculate_metrics_vectorized(y_true, gh_binary)
            
            # Store requested metrics
            for metric in metrics_to_include:
                if metric in metrics:
                    column_name = f"{safe_name}_{metric}"
                    results[column_name] = metrics[metric]
            
            # Store cell count for this cell type
            results[f"{safe_name}_n_cells"] = cell_type_counts[ct_idx]
            
        except Exception as e:
            # Fill with NaN on error
            for metric in metrics_to_include:
                column_name = f"{safe_name}_{metric}"
                results[column_name] = np.nan
    
    return (gh_name, results)


def find_all_specific_gh_elements_parallel(
    mdata: mu.MuData,
    modality: str,
    gh_elements: list = None,
    cell_type_column: str = 'Predicted_ID',
    threshold: float = 0.0,
    metrics_to_include: list = None,
    n_jobs: int = -1,
    batch_size: int = 100
) -> pd.DataFrame:
    """
    Vectorized batched version: Calculate specificity metrics for ALL GH elements
    across ALL cell types using matrix operations (no multiprocessing).

    Processes GH elements in batches to avoid converting the full sparse matrix
    to dense at once.  numpy's internal BLAS threads handle parallelism;
    n_jobs controls that thread count.

    Parameters:
    -----------
    mdata : mu.MuData
    modality : str
    gh_elements : list, optional
    cell_type_column : str
    threshold : float
    metrics_to_include : list, optional
    n_jobs : int
        Number of BLAS/OpenMP threads (passed to numpy via env vars before any
        matrix op).  -1 = use all available CPUs.
    batch_size : int
        Number of GH elements to densify per batch. Keep ≤1000 to limit RAM.

    Returns:
    --------
    pd.DataFrame
    """
    import time
    import os as _os

    start_time = time.time()

    if metrics_to_include is None:
        metrics_to_include = ['specificity', 'sensitivity', 'precision', 'f1_score', 'balanced_accuracy']

    # Resolve thread count and tell numpy/BLAS to use it
    if n_jobs <= 0:
        n_jobs = cpu_count()
    n_jobs = min(n_jobs, cpu_count())
    for _env in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                 "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
        _os.environ.setdefault(_env, str(n_jobs))
    print(f"Using {n_jobs} threads (vectorized batch mode, no multiprocessing)")

    mod_data = mdata.mod[modality]
    if gh_elements is None:
        gh_elements = mod_data.var_names.tolist()

    cell_types = [ct for ct in mdata.obs[cell_type_column].unique() if pd.notna(ct)]
    safe_cell_type_names = [
        str(ct).replace(' ', '_').replace('+', 'pos').replace('-', 'neg').replace('/', '_')
        for ct in cell_types
    ]

    n_gh = len(gh_elements)
    n_cells = mod_data.n_obs
    n_ct = len(cell_types)

    print(f"\nCalculating metrics for {n_gh} GH elements across {n_ct} cell types")
    print(f"Total computations: {n_gh * n_ct:,}")
    print(f"Cell types: {list(cell_types)[:5]}{'...' if n_ct > 5 else ''}")
    print(f"Metrics: {metrics_to_include}")

    # Cell-type mask matrix: (n_ct, n_cells) float32
    print("\nPre-computing cell type masks...")
    ct_matrix = np.stack([
        (mdata.obs[cell_type_column] == ct).astype(np.float32).values
        for ct in cell_types
    ])  # (n_ct, n_cells)
    ct_counts = ct_matrix.sum(axis=1)  # (n_ct,)

    # Get sparse matrix in CSC format (fast column slicing)
    print("Loading GH data in CSC format for batch access...")
    import scipy.sparse as _sp
    X = mod_data[:, gh_elements].X
    if _sp.issparse(X):
        X = X.tocsc()

    # Pre-allocate per-column result arrays
    gh_pos = np.zeros(n_gh, dtype=np.float32)

    # metric_store[safe_name][metric] -> (n_gh,) array
    metric_store = {
        sn: {m: np.zeros(n_gh, dtype=np.float32) for m in metrics_to_include}
        for sn in safe_cell_type_names
    }

    # Use a generous internal batch even if batch_size was tuned for progress
    GH_BATCH = max(batch_size, 200)
    n_batches = (n_gh + GH_BATCH - 1) // GH_BATCH
    print(f"Processing in {n_batches} batches of {GH_BATCH} GH elements "
          f"(peak RAM per batch ≈ {GH_BATCH * n_cells * 4 / 1e6:.0f} MB)\n")

    for b_i, b_start in enumerate(range(0, n_gh, GH_BATCH)):
        b_end = min(b_start + GH_BATCH, n_gh)

        # Densify only this batch
        if _sp.issparse(X):
            batch_dense = X[:, b_start:b_end].toarray()      # (n_cells, b_size)
        else:
            batch_dense = X[:, b_start:b_end]

        # Binarize GH accessibility
        gh_bin = (batch_dense > threshold).astype(np.float32)  # (n_cells, b_size)
        gh_pos[b_start:b_end] = gh_bin.sum(axis=0)

        # Matrix multiply: (n_ct, n_cells) @ (n_cells, b_size) -> (n_ct, b_size)
        tp_all = ct_matrix @ gh_bin              # true positives
        pos_pred = gh_bin.sum(axis=0)            # (b_size,)

        for ct_idx, sn in enumerate(safe_cell_type_names):
            pos_true = float(ct_counts[ct_idx])
            tp = tp_all[ct_idx]                  # (b_size,)
            fn = pos_true - tp
            fp = pos_pred - tp
            tn = n_cells - tp - fp - fn

            with np.errstate(divide='ignore', invalid='ignore'):
                spec = np.where(tn + fp > 0, tn / (tn + fp), 0.0)
                sens = np.where(tp + fn > 0, tp / (tp + fn), 0.0)
                prec = np.where(tp + fp > 0, tp / (tp + fp), 0.0)
                f1   = np.where(prec + sens > 0, 2 * prec * sens / (prec + sens), 0.0)
                bacc = (sens + spec) / 2.0

            met_vals = {
                'specificity': spec, 'sensitivity': sens, 'precision': prec,
                'f1_score': f1, 'balanced_accuracy': bacc,
            }
            for m in metrics_to_include:
                if m in met_vals:
                    metric_store[sn][m][b_start:b_end] = met_vals[m]

        elapsed = time.time() - start_time
        rate = b_end / elapsed if elapsed > 0 else b_end
        remaining = (n_gh - b_end) / rate if rate > 0 else 0
        print(f"  Batch {b_i+1}/{n_batches}: {b_end}/{n_gh} "
              f"({b_end/n_gh*100:.1f}%) — ETA {remaining:.1f}s")

    # Assemble DataFrame
    print("\nAssembling result DataFrame...")
    col_data = {
        'n_cells_total':        np.full(n_gh, n_cells, dtype=np.int32),
        'n_cells_gh_positive':  gh_pos.astype(np.int32),
        'n_cells_gh_negative':  (n_cells - gh_pos).astype(np.int32),
    }
    for ct_idx, sn in enumerate(safe_cell_type_names):
        col_data[f"{sn}_n_cells"] = np.full(n_gh, int(ct_counts[ct_idx]), dtype=np.int32)
        for m in metrics_to_include:
            col_data[f"{sn}_{m}"] = metric_store[sn][m]

    results_df = pd.DataFrame(col_data, index=gh_elements)
    results_df.index.name = 'gh_element'

    # Keep consistent column order with original output
    general_cols = ['n_cells_total', 'n_cells_gh_positive', 'n_cells_gh_negative']
    other_cols   = sorted(c for c in results_df.columns if c not in general_cols)
    results_df   = results_df[general_cols + other_cols]

    total_time = time.time() - start_time
    print(f"\n{'='*70}")
    print(f"COMPLETED! {len(results_df)} GH elements × {n_ct} cell types")
    print(f"Shape: {results_df.shape}  |  Total time: {total_time:.2f}s")
    print(f"{'='*70}\n")

    return results_df


def calculate_gh_celltype_specificity(
    mdata: mu.MuData,
    modality: str,
    gh_element: str,
    cell_type_label: str,
    cell_type_column: str = 'Predicted_ID',
    threshold: float = 0.0
) -> Dict[str, float]:
    """
    Single GH element, single cell type calculation (for compatibility).
    Optimized with vectorized operations.
    """
    mod_data = mdata.mod[modality]
    
    if gh_element not in mod_data.var_names:
        raise ValueError(f"GH element '{gh_element}' not found in modality '{modality}'")
    
    if cell_type_column not in mdata.obs.columns:
        raise ValueError(f"Cell type column '{cell_type_column}' not found in obs")
    
    # Get GH vector
    gh_vector = mod_data[:, gh_element].X
    if hasattr(gh_vector, 'toarray'):
        gh_vector = gh_vector.toarray().flatten()
    else:
        gh_vector = np.array(gh_vector).flatten()
    
    # Binarize
    gh_binary = binarize_vector(gh_vector, threshold)
    
    # Cell type mask
    cell_type_binary = (mdata.obs[cell_type_column] == cell_type_label).astype(np.int8).values
    
    # Calculate metrics
    metrics = calculate_metrics_vectorized(cell_type_binary, gh_binary)
    
    # Add metadata
    metrics.update({
        'gh_element': gh_element,
        'cell_type': cell_type_label,
        'modality': modality,
        'threshold': threshold,
        'n_cells_total': len(cell_type_binary),
        'n_cells_celltype': int(cell_type_binary.sum()),
        'n_cells_other': int((cell_type_binary == 0).sum()),
        'n_cells_gh_positive': int(gh_binary.sum()),
        'n_cells_gh_negative': int((gh_binary == 0).sum()),
        'true_positives': metrics['tp'],
        'true_negatives': metrics['tn'],
        'false_positives': metrics['fp'],
        'false_negatives': metrics['fn']
    })
    
    return metrics


def print_classification_report(metrics: Dict[str, float]) -> None:
    """Print formatted classification report"""
    print("\n" + "=" * 70)
    print(f"GH Element: {metrics.get('gh_element', 'N/A')}")
    print(f"Cell Type: {metrics.get('cell_type', 'N/A')}")
    print(f"Modality: {metrics.get('modality', 'N/A')}")
    print("=" * 70)
    
    print("\nDataset Information:")
    print(f"  Total cells: {metrics.get('n_cells_total', 0):,}")
    print(f"  Target cell type cells: {metrics.get('n_cells_celltype', 0):,}")
    print(f"  Other cells: {metrics.get('n_cells_other', 0):,}")
    print(f"  GH+ cells: {metrics.get('n_cells_gh_positive', 0):,}")
    print(f"  GH- cells: {metrics.get('n_cells_gh_negative', 0):,}")
    
    print("\nConfusion Matrix:")
    print(f"  True Positives:  {metrics.get('true_positives', metrics.get('tp', 0)):,}")
    print(f"  True Negatives:  {metrics.get('true_negatives', metrics.get('tn', 0)):,}")
    print(f"  False Positives: {metrics.get('false_positives', metrics.get('fp', 0)):,}")
    print(f"  False Negatives: {metrics.get('false_negatives', metrics.get('fn', 0)):,}")
    
    print("\nClassification Metrics:")
    print(f"  ★ Specificity (TNR):     {metrics.get('specificity', 0):.4f}")
    print(f"  Sensitivity (TPR):       {metrics.get('sensitivity', 0):.4f}")
    print(f"  Precision (PPV):         {metrics.get('precision', 0):.4f}")
    print(f"  NPV:                     {metrics.get('npv', 0):.4f}")
    print(f"  F1 Score:                {metrics.get('f1_score', 0):.4f}")
    print(f"  Accuracy:                {metrics.get('accuracy', 0):.4f}")
    print(f"  Balanced Accuracy:       {metrics.get('balanced_accuracy', 0):.4f}")
    print(f"  Matthews Corr. Coef.:    {metrics.get('mcc', 0):.4f}")
    print("=" * 70 + "\n")


# ============================================================================
# DUAL-MODE SUPPORT (Snakemake + Standalone)
# ============================================================================

def get_parameters():
    """
    Get parameters from either Snakemake or command-line arguments.
    Returns a dictionary with all necessary parameters.
    """
    try:
        # Snakemake mode - extract parameters from snakemake object
        params = {
            'input_file': snakemake.input.input_file,
            'output_file': snakemake.output.output_file,
            'use_remapping': snakemake.params.get('use_remapping', False),
            'n_jobs': snakemake.threads if hasattr(snakemake, 'threads') else -1,
            'batch_size': snakemake.params.get('batch_size', 100)
        }
        
    except NameError:
        # Standalone mode - use argparse
        import argparse
        parser = argparse.ArgumentParser(
            description='Calculate GH element specificity across cell types (parallel version)'
        )
        parser.add_argument(
            '--input',
            required=True,
            help='Input MuData H5MU file'
        )
        parser.add_argument(
            '--output',
            required=True,
            help='Output specificity matrix CSV file'
        )
        parser.add_argument(
            '--use-remapping',
            action='store_true',
            help='Remap cell types to broader categories (default: False)'
        )
        parser.add_argument(
            '--n-jobs',
            type=int,
            default=-1,
            help='Number of parallel jobs (-1 = all CPUs, default: -1)'
        )
        parser.add_argument(
            '--batch-size',
            type=int,
            default=100,
            help='Batch size for parallel processing (default: 100)'
        )
        
        args = parser.parse_args()
        
        params = {
            'input_file': args.input,
            'output_file': args.output,
            'use_remapping': args.use_remapping,
            'n_jobs': args.n_jobs,
            'batch_size': args.batch_size
        }
    
    return params


def main(input_file, output_file, use_remapping=False, n_jobs=-1, batch_size=100):
    """
    Main analysis function
    
    Parameters:
    -----------
    input_file : str
        Path to input MuData H5MU file
    output_file : str
        Path to output specificity matrix CSV
    use_remapping : bool
        Whether to remap cell types to broader categories
    n_jobs : int
        Number of parallel jobs (-1 = all CPUs)
    batch_size : int
        Batch size for parallel processing
    """
    print("=" * 70)
    print("GH SPECIFICITY ANALYSIS - PARALLEL VERSION")
    print("=" * 70)
    print(f"Input file: {input_file}")
    print(f"Output file: {output_file}")
    print(f"Use remapping: {use_remapping}")
    print(f"Parallel jobs: {n_jobs if n_jobs > 0 else 'all CPUs'}")
    print(f"Batch size: {batch_size}")
    print("=" * 70)
    
    import muon as mu
    
    # Load MuData object
    print("\nLoading MuData object...")
    mdata = mu.read_h5mu(input_file)
    print(f"Loaded: {mdata}")
    print(f"Modalities: {list(mdata.mod.keys())}")
    print(f"Total cells: {mdata.n_obs}")
    
    # OPTION: Remap cell types to broader categories
    USE_REMAPPED_CELL_TYPES = use_remapping

    # --- Determine cell-type grouping column --------------------------------
    # Priority:
    #   1. Predicted_ID populated in mdata.obs  → PBMC cell types (with remapping)
    #   2. leiden in mdata.mod["rna"].obs        → RNA leiden clusters
    #   3. Fallback: any known column in mdata.obs

    _rna_mod = mdata.mod.get("rna", None)
    _has_predicted = (
        "Predicted_ID" in mdata.obs.columns
        and mdata.obs["Predicted_ID"].notna().any()
    )
    _has_rna_leiden = (
        _rna_mod is not None
        and "leiden" in _rna_mod.obs.columns
        and _rna_mod.obs["leiden"].notna().any()
    )

    if _has_predicted:
        print("\nPBMC mode: using Predicted_ID cell-type labels.")
        cell_type_column = "Predicted_ID"

        if USE_REMAPPED_CELL_TYPES:
            cell_type_mapping = {
                "CD4+ T cells": ["CD4 Naive", "CD4 Memory"],
                "CD8+ T cells": ["CD8 Naive", "CD8 effector"],
                "Monocytes": ["CD14+ Monocytes", "CD16+ Monocytes"],
                "NK cells": ["NK dim", "NK bright"],
                "Dendritic cells": ["Dendritic cell"],
                "B cells": ["B cell progenitor", "pre-B cell"],
            }
            remap_cell_types_in_obs(
                mdata, cell_type_mapping,
                original_column="Predicted_ID",
                new_column="Cell_Type_Remapped",
            )
            cell_type_column = "Cell_Type_Remapped"

    elif _has_rna_leiden:
        print("\nRNA-leiden mode: using RNA Leiden clusters as cell groups.")
        mdata.obs["rna_leiden"] = (
            _rna_mod.obs["leiden"].astype(str).reindex(mdata.obs_names)
        )
        cell_type_column = "rna_leiden"

    else:
        # Legacy fallback
        _CANDIDATE_COLUMNS = ["Predicted_ID", "clusters", "cell_type", "celltype", "leiden"]
        _available = [c for c in mdata.obs.columns if c in _CANDIDATE_COLUMNS]
        if not _available:
            raise KeyError(
                f"No cell-type column found in mdata.obs. "
                f"Available: {list(mdata.obs.columns)}"
            )
        cell_type_column = _available[0]
        print(f"\nFallback mode: using column '{cell_type_column}'.")

    print(f"Cell-type column: '{cell_type_column}'")
    
    # Comprehensive parallel analysis - ALL GH elements across ALL cell types
    print("\n" + "=" * 70)
    print("Comprehensive Parallel Analysis")
    print("=" * 70)
    
    all_results = find_all_specific_gh_elements_parallel(
        mdata=mdata,
        modality='GH',
        cell_type_column=cell_type_column,
        threshold=0.0,
        metrics_to_include=['specificity', 'sensitivity', 'precision', 'f1_score', 'balanced_accuracy'],
        n_jobs=n_jobs,
        batch_size=batch_size
    )
    
    print("\nResulting table:")
    print(f"  Shape: {all_results.shape}")
    print(f"  Columns: {len(all_results.columns)}")
    print(f"\nFirst few rows and columns:")
    print(all_results.iloc[:5, :10])
    
    # Save results
    print(f"\nSaving results to: {output_file}")
    all_results.to_csv(output_file)
    print("✓ Saved!")
    
    # Example analysis: Find top specific GH elements for each cell type
    print("\n" + "=" * 70)
    print("Top Specific GH Elements Per Cell Type")
    print("=" * 70)
    
    # Get all cell types from column names
    specificity_cols = [col for col in all_results.columns if col.endswith('_specificity')]
    
    print(f"\nFound {len(specificity_cols)} cell types")
    print("\nTop 5 GH elements for first 3 cell types:")
    
    for spec_col in specificity_cols[:3]:
        cell_type = spec_col.replace('_specificity', '')
        top_5 = all_results.nlargest(5, spec_col)
        
        print(f"\n{cell_type}:")
        for idx, (gh, row) in enumerate(top_5.iterrows(), 1):
            spec = row[spec_col]
            sens_col = spec_col.replace('_specificity', '_sensitivity')
            sens = row[sens_col] if sens_col in row else 0
            print(f"  {idx}. {gh}: specificity={spec:.3f}, sensitivity={sens:.3f}")
    
    print("\n" + "=" * 70)
    print("Analysis complete!")
    print("=" * 70)


# ============================================================================
# ENTRY POINT
# ============================================================================

if __name__ == "__main__":
    params = get_parameters()
    main(**params)
