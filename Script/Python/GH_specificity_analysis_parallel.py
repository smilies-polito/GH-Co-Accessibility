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
    PARALLEL version: Calculate specificity metrics for ALL GH elements across ALL cell types.
    
    Uses multiprocessing to parallelize across GH elements.
    
    Parameters:
    -----------
    mdata : mu.MuData
        MuData object containing multimodal data
    modality : str
        Name of the modality to focus on
    gh_elements : list, optional
        List of GH elements to test. If None, uses all variables in modality
    cell_type_column : str
        Column name in obs containing cell type labels
    threshold : float
        Threshold for binarizing GH element vectors
    metrics_to_include : list, optional
        List of metrics to include. Default: ['specificity', 'sensitivity', 'precision', 'f1_score']
    n_jobs : int
        Number of parallel jobs. -1 uses all available CPUs
    batch_size : int
        Number of GH elements to process in each batch (for progress reporting)
        
    Returns:
    --------
    pd.DataFrame
        Wide-format DataFrame with GH elements as rows and metrics for each cell type as columns
    """
    import time
    start_time = time.time()
    
    # Default metrics
    if metrics_to_include is None:
        metrics_to_include = ['specificity', 'sensitivity', 'precision', 'f1_score', 'balanced_accuracy']
    
    # Determine number of processes
    if n_jobs == -1:
        n_jobs = cpu_count()
    n_jobs = min(n_jobs, cpu_count())
    
    print(f"Using {n_jobs} CPU cores for parallel processing")
    
    # Get modality data
    mod_data = mdata.mod[modality]
    
    # Use all variables if not specified
    if gh_elements is None:
        gh_elements = mod_data.var_names.tolist()
    
    # Get all unique cell types
    cell_types = mdata.obs[cell_type_column].unique()
    cell_types = [ct for ct in cell_types if pd.notna(ct)]
    
    # Pre-compute sanitized cell type names
    safe_cell_type_names = [
        str(ct).replace(' ', '_').replace('+', 'pos').replace('-', 'neg').replace('/', '_')
        for ct in cell_types
    ]
    
    print(f"\nCalculating metrics for {len(gh_elements)} GH elements across {len(cell_types)} cell types")
    print(f"Total computations: {len(gh_elements) * len(cell_types):,}")
    print(f"Cell types: {list(cell_types)[:5]}{'...' if len(cell_types) > 5 else ''}")
    print(f"Metrics: {metrics_to_include}")
    
    # PRE-COMPUTE cell type masks (binary arrays for each cell type)
    # This is done once and shared across all GH elements
    print("\nPre-computing cell type masks...")
    cell_type_masks = []
    cell_type_counts = []
    for ct in cell_types:
        mask = (mdata.obs[cell_type_column] == ct).astype(np.int8).values
        cell_type_masks.append(mask)
        cell_type_counts.append(int(mask.sum()))
    
    # Extract all GH vectors at once (more efficient than one-by-one)
    print("Extracting GH element data...")
    gh_data = mod_data[:, gh_elements].X
    
    # Convert to dense if sparse (for faster access in parallel processing)
    if hasattr(gh_data, 'toarray'):
        print("Converting sparse matrix to dense for faster parallel processing...")
        gh_data = gh_data.toarray()
    
    # Prepare arguments for parallel processing
    print("\nPreparing data for parallel processing...")
    args_list = []
    for i, gh_name in enumerate(gh_elements):
        gh_vector = gh_data[:, i]
        args = (
            i,
            gh_name,
            gh_vector,
            cell_type_masks,
            cell_types,
            safe_cell_type_names,
            threshold,
            metrics_to_include,
            cell_type_counts
        )
        args_list.append(args)
    
    # Process in parallel
    print(f"\nStarting parallel processing with {n_jobs} workers...")
    results_dict = {}
    
    with Pool(processes=n_jobs) as pool:
        # Use imap for better progress tracking
        for idx, (gh_name, result) in enumerate(pool.imap(process_single_gh_element, args_list, chunksize=10)):
            results_dict[gh_name] = result
            
            # Progress reporting
            if (idx + 1) % batch_size == 0 or (idx + 1) == len(gh_elements):
                elapsed = time.time() - start_time
                rate = (idx + 1) / elapsed
                remaining = (len(gh_elements) - (idx + 1)) / rate if rate > 0 else 0
                print(f"Processed {idx + 1}/{len(gh_elements)} GH elements "
                      f"({(idx+1)/len(gh_elements)*100:.1f}%) - "
                      f"Rate: {rate:.1f} GH/sec - "
                      f"Elapsed: {elapsed:.1f}s - "
                      f"ETA: {remaining:.1f}s")
    
    # Convert to DataFrame
    print("\nConverting results to DataFrame...")
    results_df = pd.DataFrame.from_dict(results_dict, orient='index')
    results_df.index.name = 'gh_element'
    
    # Sort columns for readability
    general_cols = [col for col in results_df.columns if col.startswith('n_cells_')]
    general_cols = [col for col in general_cols if col in ['n_cells_total', 'n_cells_gh_positive', 'n_cells_gh_negative']]
    
    celltype_cols = [col for col in results_df.columns if col not in general_cols]
    celltype_cols = sorted(celltype_cols)
    
    results_df = results_df[general_cols + celltype_cols]
    
    total_time = time.time() - start_time
    total_calcs = len(gh_elements) * len(cell_types)
    
    print(f"\n{'='*70}")
    print(f"COMPLETED!")
    print(f"{'='*70}")
    print(f"Total GH elements: {len(results_df)}")
    print(f"Total cell types: {len(cell_types)}")
    print(f"Total columns: {len(results_df.columns)}")
    print(f"Shape: {results_df.shape}")
    print(f"Total calculations: {total_calcs:,}")
    print(f"Total time: {total_time:.2f} seconds")
    print(f"Average rate: {total_calcs/total_time:.1f} calculations/second")
    print(f"Average per GH element: {total_time/len(gh_elements):.3f} seconds")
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
    
    if USE_REMAPPED_CELL_TYPES:
        # Define cell type mapping (matching R script)
        cell_type_mapping = {
            "CD4+ T cells": ["CD4 Naive", "CD4 Memory"],
            "CD8+ T cells": ["CD8 Naive", "CD8 effector"],
            "Monocytes": ["CD14+ Monocytes", "CD16+ Monocytes"],
            "NK cells": ["NK dim", "NK bright"],
            "Dendritic cells": ["Dendritic cell"],
            "B cells": ["B cell progenitor", "pre-B cell"]
        }
        
        remap_cell_types_in_obs(
            mdata, 
            cell_type_mapping,
            original_column='Predicted_ID',
            new_column='Cell_Type_Remapped'
        )
        
        # Use remapped column for analysis
        cell_type_column = 'Cell_Type_Remapped'
        output_suffix = '_remapped'
    else:
        # Use original cell types
        cell_type_column = 'Predicted_ID'
        output_suffix = ''
    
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
