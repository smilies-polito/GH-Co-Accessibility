#!/usr/bin/env python3
"""
GRAIGH.py - GeneHancer Regulatory Analysis and Integration for GH
Python translation of GRAIGH.R (core processing parts).

This script creates GH-cell matrices from ATAC-seq peaks, performs dimensionality
reduction (TF-IDF, LSI, UMAP), clustering, and integrates cell type annotations.

This script can be run in two modes:
1. Snakemake mode: Use with `script:` directive in Snakemake rule
2. Standalone mode: Run directly from command line with arguments

Usage (standalone):
    python3 GRAIGH.py --input input.h5 --output GH_cells.h5mu --dataset 10X_multiome

Notes / assumptions:
- Uses pandas, scipy, pyranges, scanpy, muon, and umap-learn
- Requires GeneHancer reference data (GFF, element, and score files)
- Creates multimodal MuData object with ATAC, RNA, and GH modalities
"""

import os
from pathlib import Path
import logging
import argparse

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.io import mmread
import matplotlib.pyplot as plt
import seaborn as sns

try:
    import pyranges as pr
except Exception:
    pr = None

try:
    import anndata as ad
    import scanpy as sc
except Exception:
    ad = None
    sc = None

try:
    import muon as mu
    from muon import atac as ac
except Exception:
    mu = None

from sklearn.feature_extraction.text import TfidfTransformer
from sklearn.decomposition import TruncatedSVD
from sklearn.metrics import adjusted_rand_score, adjusted_mutual_info_score


# ============================================================================
# PARAMETER HANDLING (Snakemake + Standalone)
# ============================================================================

def get_parameters():
    """
    Get parameters from either Snakemake or command line arguments.
    
    Returns:
        dict: Parameters including input_file, output_file, dataset, and genehancer_path
    """
    try:
        # Snakemake mode - access snakemake object
        params = {
            'input_file': snakemake.input.input_file,
            'output_file': snakemake.output.output_file,
            'dataset': snakemake.params.get('dataset', '10X_multiome'),
            'genehancer_path': snakemake.params.get('genehancer_path', None),
        }
        print("Running in Snakemake mode")
        return params
    except NameError:
        # Standalone mode - parse command line arguments
        parser = argparse.ArgumentParser(
            description='GRAIGH: GeneHancer Regulatory Analysis and Integration'
        )
        parser.add_argument(
            '--input',
            type=str,
            required=True,
            help='Path to input multiome H5 file'
        )
        parser.add_argument(
            '--output',
            type=str,
            default='TMPResults/GH_cells.h5mu',
            help='Path to output MuData H5MU file (default: TMPResults/GH_cells.h5mu)'
        )
        parser.add_argument(
            '--dataset',
            type=str,
            default='10X_multiome',
            help='Dataset name (default: 10X_multiome)'
        )
        parser.add_argument(
            '--genehancer-path',
            type=str,
            default=None,
            help='Path to GeneHancer reference directory (default: auto-detect)'
        )
        
        args = parser.parse_args()
        params = {
            'input_file': args.input,
            'output_file': args.output,
            'dataset': args.dataset,
            'genehancer_path': args.genehancer_path,
        }
        print("Running in standalone mode")
        return params


# ============================================================================
# PATH SETUP
# ============================================================================

def setup_paths(output_file, dataset, genehancer_path=None):
    """
    Set up all necessary paths for input/output directories.
    
    Args:
        output_file: Path to output file (determines results directory)
        dataset: Dataset name for organizing outputs
        genehancer_path: Optional path to GeneHancer reference data
        
    Returns:
        dict: Dictionary containing all relevant paths
    """
    # Determine base directories from output file path
    output_path = Path(output_file)
    results_base = output_path.parent
    
    # Create output directories
    images_dir = results_base / 'IMAGES'
    tables_dir = results_base / 'Tables'
    
    for directory in [images_dir, tables_dir]:
        directory.mkdir(parents=True, exist_ok=True)
    
    # Auto-detect GeneHancer path if not provided
    if genehancer_path is None:
        # Try relative to script location
        script_dir = Path(__file__).resolve().parents[2]
        potential_paths = [
            script_dir.parents[2] / 'smilies/Bio',
            Path('/home/ldapusers/smilies/Bio'),
            script_dir / 'TMPDATA',
        ]
        for path in potential_paths:
            if (path / 'Genehancer').exists():
                genehancer_path = path
                break
    
    if genehancer_path is None:
        raise FileNotFoundError(
            "Could not find GeneHancer reference data. "
            "Please specify --genehancer-path"
        )
    
    genehancer_path = Path(genehancer_path)
    
    # Cell type table path - should be in the same folder as input data
    # Will be set when we know the input file path
    
    return {
        'results_base': results_base,
        'images_dir': images_dir,
        'tables_dir': tables_dir,
        'genehancer_path': genehancer_path
    }


# ============================================================================
# HELPER FUNCTIONS
# ============================================================================

def parse_gff_to_df(gff_path):
    """Read GFF into DataFrame; keep attributes column as 'attributes'"""
    # GFF often has comment lines starting with '#'
    gff = pd.read_csv(gff_path, sep='\t', header=None, comment='#', dtype=str,
                      names=['seqid','source','type','start','end','score','strand','phase','attributes'])
    # convert start/end to ints
    gff['start'] = gff['start'].astype(int)
    gff['end'] = gff['end'].astype(int)
    return gff


def parse_attributes_column(attr_str):
    """Parse key=value; separated by semicolons"""
    out = {}
    if pd.isna(attr_str):
        return out
    parts = [p for p in str(attr_str).split(';') if p]
    for p in parts:
        if '=' in p:
            k, v = p.split('=', 1)
        elif ' ' in p:
            k, v = p.split(' ', 1)
        else:
            continue
        out[k.strip()] = v.strip()
    return out


def specificity_raw(true_values, predicted_values):
    """Calculate specificity = TN / (TN + FP)

    true_values and predicted_values should be iterable of 0/1.
    """
    tv = np.asarray(true_values).astype(int)
    pv = np.asarray(predicted_values).astype(int)
    TP = int(np.sum((tv == 1) & (pv == 1)))
    TN = int(np.sum((tv == 0) & (pv == 0)))
    FP = int(np.sum((tv == 0) & (pv == 1)))
    FN = int(np.sum((tv == 1) & (pv == 0)))
    if (TN + FP) == 0:
        return np.nan
    return TN / (TN + FP)


# ============================================================================
# MAIN ANALYSIS FUNCTION
# ============================================================================

def run_graigh_analysis(input_file, output_file, dataset='10X_multiome', genehancer_path=None):
    """
    Main GRAIGH analysis function.
    
    Args:
        input_file: Path to input multiome H5 file
        output_file: Path to output MuData H5MU file
        dataset: Dataset name for organizing outputs
        genehancer_path: Path to GeneHancer reference directory
    """
    logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
    
    # Setup paths
    paths = setup_paths(output_file, dataset, genehancer_path)
    results_base = paths['results_base']
    images_dir = paths['images_dir']
    tables_dir = paths['tables_dir']
    genehancer_path = paths['genehancer_path']
    
    # Cell type table should be in the same directory as the input file
    input_path = Path(input_file)
    cell_type_table_path = input_path.parent / 'cell_type_table.csv'
    logging.info(f'Looking for cell type table at: {cell_type_table_path}')
    
    # ---------- Load GeneHancer data ----------
    gff_path = genehancer_path / 'Genehancer/GeneHancer_v5.15.gff'
    GH_element_path = genehancer_path / 'Genehancer/GeneHancer_AnnotSV_elements_v5.15.txt'
    GH_score_path = genehancer_path / 'Genehancer/GeneHancer_AnnotSV_gene_association_scores_v5.15.txt'
    
    logging.info('Reading GeneHancer GFF (this may be large)')
    gff = parse_gff_to_df(gff_path)
    GH_element = pd.read_csv(GH_element_path, sep='\t')
    GH_score = pd.read_csv(GH_score_path, sep='\t')
    
    # ---------- Load scATAC data ----------
    logging.info(f'Reading multiome data from: {input_file}')
    h5_path = Path(input_file)
    
    adata_atac = None
    if mu is not None and h5_path.exists():
        try:
            logging.info('Reading multiome HDF5 with muon')
            mdata = mu.read_10x_h5(str(h5_path))
            
            if 'atac' in mdata.mod.keys():
                logging.info("Extracting ATAC modality")
                adata_atac = mdata['atac']
            else:
                # fallback to first modality
                logging.warning('atac not in mdata keys: %s', list(mdata.mod.keys()))
                adata_atac = next(iter(mdata.mod.values()))
            
            cells = pd.Series(adata_atac.obs_names)
            peaks = pd.Series(adata_atac.var_names)
            matrix = adata_atac.X.T.tocsr() if sp.issparse(adata_atac.X) else sp.csr_matrix(adata_atac.X.T)
            logging.info('Loaded ATAC from HDF5 via muon: %d cells, %d peaks', adata_atac.n_obs, adata_atac.n_vars)
            
            # Extract and normalize RNA modality if present
            if 'rna' in mdata.mod.keys():
                logging.info("Extracting and normalizing RNA modality")
                adata_rna = mdata.mod['rna']
                sc.pp.normalize_total(adata_rna, target_sum=1e4)
                sc.pp.log1p(adata_rna)
                logging.info('Loaded and normalized RNA: %d cells, %d genes', adata_rna.n_obs, adata_rna.n_vars)
            elif 'gex' in mdata.mod.keys():
                logging.info("Extracting and normalizing GEX (gene expression) modality")
                adata_rna = mdata.mod['gex']
                sc.pp.normalize_total(adata_rna, target_sum=1e4)
                sc.pp.log1p(adata_rna)
                mdata.mod['rna'] = adata_rna  # Standardize to 'rna' name
                logging.info('Loaded and normalized GEX as RNA: %d cells, %d genes', adata_rna.n_obs, adata_rna.n_vars)
            else:
                logging.warning('No RNA/GEX modality found in multiome data')
                
        except Exception as e:
            logging.exception('mu.read_10x_h5 failed: %s', str(e))
            raise

    if adata_atac is None:
        raise ValueError("Failed to load ATAC data from input file")

    # ---------- Create Peak and GH ranges and overlaps ----------
    logging.info('Parsing GFF attributes for GeneHancer IDs')
    attrs = gff['attributes'].apply(parse_attributes_column)
    gff_attrs_df = pd.DataFrame(list(attrs))
    
    # genehancer id column may be named 'genehancer_id' or similar
    if 'genehancer_id' in gff_attrs_df.columns:
        gff['genehancer_id'] = gff_attrs_df['genehancer_id']
    elif 'ID' in gff_attrs_df.columns:
        gff['genehancer_id'] = gff_attrs_df['ID']
    else:
        gff['genehancer_id'] = gff.index.astype(str)

    # Parse peak coordinates from peak names (format: chr:start-end)
    peak_df = peaks.str.extract(r'(?P<Chromosome>[^:]+):(?P<Start>\d+)-(?P<End>\d+)')
    peak_df["features"] = peaks.values
    peak_df["Start"] = peak_df["Start"].astype(int)
    peak_df["End"] = peak_df["End"].astype(int)
    
    # Build GH dataframe
    gh_df = pd.DataFrame({
        'Chromosome': gff['seqid'].astype(str).values,
        'Start': gff['start'].astype(int).values,
        'End': gff['end'].astype(int).values,
        'genehancer_id': gff['genehancer_id'].astype(str).values
    })

    # Find overlaps using pyranges
    if pr is not None:
        logging.info('Using pyranges to find overlaps')
        pyr_peaks = pr.PyRanges(peak_df)
        pyr_gh = pr.PyRanges(gh_df)
        overlaps = pyr_gh.join(pyr_peaks)
        
        # Build connection matrix
        gh_index = {v: i for i, v in enumerate(gh_df['genehancer_id'])}
        peak_index = {v: j for j, v in enumerate(peak_df['features'])}
        rows = []
        cols = []
        for _, row in overlaps.df.iterrows():
            ghid = str(row['genehancer_id'])
            peakname = str(row['features'])
            rows.append(gh_index[ghid])
            cols.append(peak_index[peakname])
        connection_matrix = sp.csr_matrix((np.ones(len(rows), dtype=np.uint8), (rows, cols)),
                                          shape=(len(gh_df), len(peak_df)))
        row_names = gh_df['genehancer_id'].astype(str).values
        col_names = peak_df['features'].astype(str).values
    else:
        raise ImportError("pyranges is required for this analysis. Install with: pip install pyranges")

    # Drop GH rows with zero connections
    row_sums = np.asarray(connection_matrix.sum(axis=1)).ravel()
    nonzero_rows = row_sums != 0
    connection_matrix = connection_matrix[nonzero_rows, :]
    row_names = row_names[nonzero_rows]

    # ---------- Peaks per GH plot ----------
    peaks_per_GH = pd.Series(np.asarray(connection_matrix.sum(axis=1)).ravel())
    logging.info(f'Peaks per GH statistics: mean={peaks_per_GH.mean():.2f}, median={peaks_per_GH.median():.0f}')
    
    fig, ax = plt.subplots(figsize=(8, 6))
    sns.histplot(peaks_per_GH, log_scale=(False, True), color='#440156', ax=ax)
    ax.set_xlim(0, 18)
    ax.set_title('Peaks per GH element', fontsize=16)
    ax.set_xlabel('Number of Peaks')
    ax.set_ylabel('GH elements (log10 scale)')
    fig.tight_layout()
    fig.savefig(images_dir / 'peaks_per_GH.png', dpi=150)
    plt.close(fig)

    # ---------- Create GH cells matrix: connection_matrix %*% matrix ----------
    logging.info('Computing GH x cells matrix (sparse multiplication)')
    gh_cells = connection_matrix.dot(matrix)

    X_gh = gh_cells.T.tocsr()  # cells x GH
    if sc is not None:
        var_gh = pd.DataFrame(index=row_names)
        obs_gh = pd.DataFrame(index=cells.values)
        adata_gh = ad.AnnData(X=X_gh, var=var_gh, obs=obs_gh)
        sc.pp.normalize_total(adata_gh, target_sum=1e4)
        logging.info('Created GH AnnData: %d cells, %d GH elements', adata_gh.n_obs, adata_gh.n_vars)
    else:
        raise ImportError("scanpy is required. Install with: pip install scanpy")

    # Add GH modality to MuData
    mdata.mod['GH'] = adata_gh
    
    # ---------- Load cell type annotations ----------
    logging.info('Loading cell type table')
    if cell_type_table_path.exists():
        cell_type_table = pd.read_csv(cell_type_table_path, index_col=0)
        common_cells = mdata.obs.index.intersection(cell_type_table.index)
        logging.info(f'Found {len(common_cells)} cells with cell type annotations')
        
        # Add all columns from cell_type_table to mdata.obs and individual modalities
        for col in cell_type_table.columns:
            mdata.obs[col] = cell_type_table.loc[common_cells, col].reindex(mdata.obs.index)
        
        for modality in mdata.mod.keys():
            for col in cell_type_table.columns:
                mdata.mod[modality].obs[col] = cell_type_table.loc[common_cells, col].reindex(mdata.mod[modality].obs.index)
        
        logging.info(f'Added cell type columns: {list(cell_type_table.columns)}')
    else:
        logging.warning(f'Cell type table not found at {cell_type_table_path}')
    
    # ---------- TF-IDF, UMAP, and clustering for ATAC ----------
    logging.info('Computing TF-IDF and dimensionality reduction for ATAC')
    ac.pp.tfidf(mdata.mod['atac'], scale_factor=1e4)
    sc.pp.neighbors(mdata.mod['atac'])
    sc.tl.leiden(
        mdata.mod['atac'],
        key_added="clusters",
        resolution=0.5,
        n_iterations=2,
        flavor="igraph",
        directed=False,
    )
    sc.tl.umap(mdata.mod['atac'])
    
    # Plot ATAC UMAP colored by clusters
    fig, ax = plt.subplots(figsize=(10, 8))
    sc.pl.umap(
        mdata.mod['atac'],
        color="clusters",
        size=5,
        frameon=True,
        legend_loc='right margin',
        legend_fontsize=10,
        title='ATAC UMAP - Clusters',
        ax=ax,
        show=False
    )
    plt.savefig(images_dir / 'ATAC_embedding.png', dpi=300, bbox_inches='tight')
    plt.close()
    
    # Plot ATAC UMAP colored by cell type if available
    if 'Predicted_ID' in mdata.mod['atac'].obs.columns:
        fig, ax = plt.subplots(figsize=(12, 8))
        sc.pl.umap(
            mdata.mod['atac'],
            color="Predicted_ID",
            size=5,
            frameon=True,
            legend_loc='right margin',
            legend_fontsize=9,
            title='ATAC UMAP - Cell Types',
            ax=ax,
            show=False
        )
        plt.savefig(images_dir / 'ATAC_embedding_celltype.png', dpi=300, bbox_inches='tight')
        plt.close()

    # ---------- TF-IDF, UMAP, and clustering for GH ----------
    logging.info('Computing TF-IDF and dimensionality reduction for GH')
    ac.pp.tfidf(mdata.mod['GH'], scale_factor=1e4)
    sc.pp.neighbors(mdata.mod['GH'])
    sc.tl.leiden(
        mdata.mod['GH'],
        key_added="clusters",
        resolution=0.5,
        n_iterations=2,
        flavor="igraph",
        directed=False,
    )
    sc.tl.umap(mdata.mod['GH'])
    
    # Plot GH UMAP colored by clusters
    fig, ax = plt.subplots(figsize=(10, 8))
    sc.pl.umap(
        mdata.mod['GH'],
        color="clusters",
        size=5,
        frameon=True,
        legend_loc='right margin',
        legend_fontsize=10,
        title='GH UMAP - Clusters',
        ax=ax,
        show=False
    )
    plt.savefig(images_dir / 'GH_embedding.png', dpi=300, bbox_inches='tight')
    plt.close()
    
    # Plot GH UMAP colored by cell type if available
    if 'Predicted_ID' in mdata.mod['GH'].obs.columns:
        fig, ax = plt.subplots(figsize=(12, 8))
        sc.pl.umap(
            mdata.mod['GH'],
            color="Predicted_ID",
            size=5,
            frameon=True,
            legend_loc='right margin',
            legend_fontsize=9,
            title='GH UMAP - Cell Types',
            ax=ax,
            show=False
        )
        plt.savefig(images_dir / 'GH_embedding_celltype.png', dpi=300, bbox_inches='tight')
        plt.close()
    
    # ---------- Save MuData object ----------
    logging.info(f'Saving MuData object to {output_file}')
    logging.info(f'MuData contains modalities: {list(mdata.mod.keys())}')
    mdata.write(output_file)
    logging.info(f'MuData saved successfully')
    
    logging.info('GRAIGH analysis complete!')


# ============================================================================
# ENTRY POINT
# ============================================================================

def main():
    """Main entry point for the script."""
    params = get_parameters()
    
    run_graigh_analysis(
        input_file=params['input_file'],
        output_file=params['output_file'],
        dataset=params['dataset'],
        genehancer_path=params['genehancer_path']
    )


if __name__ == '__main__':
    main()
