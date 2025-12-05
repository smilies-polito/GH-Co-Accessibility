#!/usr/bin/env python3
"""
Python translation of GRAIGH.R (core processing parts).

This script reproduces the main data-loading, connection-matrix construction,
GH matrix creation, TF-IDF -> SVD -> UMAP -> clustering for ATAC and GH assays,
basic plotting, and the specificity helper functions.

Notes / assumptions:
- Uses pandas, scipy, pyranges, scanpy, sklearn and umap-learn for analogous
  functionality to Seurat/Signac. Some Seurat-specific steps (GeneActivity,
  FindTransferAnchors / TransferData, marker finding with Seurat) are left as
  placeholders or simplified.
- Paths are taken from the original R script; adjust TMPDATA path if needed.

Run: python3 Script/Python/GRAIGH.py
"""

import os
from pathlib import Path
import logging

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
    anndata = None
    sc = None

try:
    import muon as mu
    from muon import atac as ac
except Exception:
    mu = None

from sklearn.feature_extraction.text import TfidfTransformer
from sklearn.decomposition import TruncatedSVD
from sklearn.metrics import adjusted_rand_score, adjusted_mutual_info_score

# -------------------------
# Paths and results dirs
ROOT = Path(__file__).resolve().parents[2]
print(ROOT)
TMPDATA = Path(__file__).resolve().parents[4] / 'smilies/Bio'
print(os.path.exists('/home/ldapusers/smilies/Bio/'))

RESULTS = 'TMPResults'
IMAGES = RESULTS +'/IMAGES'
TABLES = RESULTS + '/Tables'

#for p in (RESULTS, IMAGES, TABLES):
#    p.mkdir(parents=True, exist_ok=True)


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


def specificity_analysis(SEU, cell_type_table, cell_type_list, gene_selected,
                         GH_score, gh_markers_ct):
    """
    SEU: dict-like with assays: 'ACTIVITY' (pd.DataFrame: genes x cells) and
         'GH' (pd.DataFrame: GHid x cells)
    cell_type_table: pd.DataFrame indexed by cell barcode with column 'predicted.id'
    cell_type_list: list of cell type names to consider as positive
    gene_selected: symbol string (e.g., 'CCR7')
    GH_score, gh_markers_ct: DataFrames parsed from GeneHancer annotations

    Returns: tuple (accessibility_mean_specificity, activity_specificity, delta)
    """
    # Activity vector for selected gene
    if 'ACTIVITY' not in SEU or gene_selected not in SEU['ACTIVITY'].index:
        raise KeyError(f"Gene {gene_selected} not found in ACTIVITY assay")
    activity_series = SEU['ACTIVITY'].loc[gene_selected]
    # align cell_type_table index to activity_series index
    ct = cell_type_table.copy()
    ct = ct.reindex(activity_series.index)
    ct['Activity'] = (activity_series != 0).astype(int)

    # find GHs associated to gene_selected and flagged is_elite == 1
    gene_GHs = GH_score[(GH_score['symbol'] == gene_selected) & (GH_score['is_elite'] == 1)]
    gh_list = gh_markers_ct[gh_markers_ct['gene'].isin(gene_GHs['GHid']) & (gh_markers_ct['avg_log2FC'] > 0)]['gene'].unique()

    acc_specs = []
    for gh in gh_list:
        if gh not in SEU['GH'].index:
            continue
        acc_series = SEU['GH'].loc[gh]
        ct = ct.reindex(acc_series.index)
        ct['Accessibility'] = (acc_series != 0).astype(int)
        ct['bin_ct'] = ct['predicted.id'].isin(cell_type_list).astype(int)
        spec = specificity_raw(ct['bin_ct'], ct['Accessibility'])
        acc_specs.append(spec)

    acc_mean = float(np.nanmean(acc_specs)) if len(acc_specs) > 0 else np.nan
    activity_spec = specificity_raw(ct['bin_ct'], ct['Activity'])
    delta = acc_mean - activity_spec if (not np.isnan(acc_mean) and not np.isnan(activity_spec)) else np.nan
    return acc_mean, activity_spec, delta


def parse_gff_to_df(gff_path):
    # Read GFF into DataFrame; keep attributes column as 'attributes'
    # GFF often has comment lines starting with '#'
    gff = pd.read_csv(gff_path, sep='\t', header=None, comment='#', dtype=str,
                      names=['seqid','source','type','start','end','score','strand','phase','attributes'])
    # convert start/end to ints
    gff['start'] = gff['start'].astype(int)
    gff['end'] = gff['end'].astype(int)
    return gff


def parse_attributes_column(attr_str):
    # parse key=value; separated by semicolons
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


def main():
    logging.basicConfig(level=logging.INFO)
    # ---------- Load GeneHancer data ----------
    gff_path = TMPDATA /'Genehancer/GeneHancer_v5.15.gff'
    GH_element_path = TMPDATA / 'Genehancer/GeneHancer_AnnotSV_elements_v5.15.txt'
    GH_score_path = TMPDATA / 'Genehancer/GeneHancer_AnnotSV_gene_association_scores_v5.15.txt'
    logging.info('Reading GeneHancer GFF (this may be large)')
    gff = parse_gff_to_df(gff_path)
    GH_element = pd.read_csv(GH_element_path, sep='\t')
    GH_score = pd.read_csv(GH_score_path, sep='\t')
    # ---------- Load scATAC data ----------
    # Prefer the multiome .h5 file if present. Use mu.read_10x_h5 (multimodal) or
    # scanpy.read_10x_h5, otherwise fall back to manual MTX/TSV reading.
    h5_path = TMPDATA / 'single_cell/10X/10X_multiome/10k_PBMC_Multiome_nextgem_Chromium_X_filtered_feature_bc_matrix.h5'
    #mat_dir = TMPDATA / 'Human_PBMC' / 'filtered_peak_bc_matrix'
    #mat_path = mat_dir / 'matrix.mtx'
    #barcodes_path = mat_dir / 'barcodes.tsv'
    #peaks_path = mat_dir / 'peaks.bed'

    logging.info('Reading ATAC data (prefer .h5 multiome file if available)')
    adata_atac = None
    # Try muon HDF5 reader first (preferred for Multiome)
    if mu is not None and h5_path.exists():
        try:
            logging.info('Reading multiome HDF5 with muon: %s', str(h5_path))
            logging.info("reading now")
            mdata = mu.read_10x_h5(str(h5_path))
            #mdata = mu.read_10x_h5('/home/ldapusers/smilies/Bio/single_cell/10X/10X_multiome/10k_PBMC_Multiome_nextgem_Chromium_X_filtered_feature_bc_matrix.h5')
            if 'atac' in mdata.mod.keys():
                logging.info("subsetting ATAC")
                adata_atac = mdata['atac']
            else:
                # if mu returned a single AnnData or different keys, try to pick atac-like modality
                # fallback to first modality
                print('atac not in mu mdata keys:', list(mdata.keys()))
                adata_atac = next(iter(mdata.values()))
            logging.info("pd of obs and vars")
            cells = pd.Series(adata_atac.obs_names)
            peaks = pd.Series(adata_atac.var_names)
            print(adata_atac)
            
            matrix = adata_atac.X.T.tocsr() if sp.issparse(adata_atac.X) else sp.csr_matrix(adata_atac.X.T)
            logging.info('Loaded ATAC from HDF5 via muon: %d cells, %d peaks', adata_atac.n_obs, adata_atac.n_vars)
            
            # Extract and normalize RNA modality if present
            if 'rna' in mdata.mod.keys():
                logging.info("Extracting and normalizing RNA modality")
                adata_rna = mdata['rna']
                # Normalize RNA: total count normalization + log1p
                sc.pp.normalize_total(adata_rna, target_sum=1e4)
                sc.pp.log1p(adata_rna)
                logging.info('Loaded and normalized RNA: %d cells, %d genes', adata_rna.n_obs, adata_rna.n_vars)
            elif 'gex' in mdata.mod.keys():
                logging.info("Extracting and normalizing GEX (gene expression) modality")
                adata_rna = mdata['gex']
                # Normalize RNA: total count normalization + log1p
                sc.pp.normalize_total(adata_rna, target_sum=1e4)
                sc.pp.log1p(adata_rna)
                mdata.mod['rna'] = adata_rna  # Standardize to 'rna' name
                logging.info('Loaded and normalized GEX as RNA: %d cells, %d genes', adata_rna.n_obs, adata_rna.n_vars)
            else:
                logging.warning('No RNA/GEX modality found in multiome data')
                
        except Exception:
            logging.exception('mu.read_10x_h5 failed; will try other readers')

    # If mu didn't work, try scanpy's h5 reader
    if adata_atac is None and sc is not None and h5_path.exists():
        try:
            logging.info('Reading HDF5 with scanpy: %s', str(h5_path))
            adata_all = sc.read_10x_h5(str(h5_path))
            # scanpy returns an AnnData; for multiome this may contain combined features
            adata_atac = adata_all
            cells = pd.Series(adata_atac.obs_names)
            features = pd.Series(adata_atac.var_names)
            matrix = adata_atac.X.T.tocsr() if sp.issparse(adata_atac.X) else sp.csr_matrix(adata_atac.X.T)
            logging.info('Loaded ATAC from HDF5 via scanpy: %d cells, %d features', adata_atac.n_obs, adata_atac.n_vars)
        except Exception:
            logging.exception('scanpy.read_10x_h5 failed; falling back to manual mtx read')

    if adata_atac is None:
        # fallback: manual read of mtx/barcodes/peaks
        logging.info('Reading matrix.mtx and barcodes/peaks manually')
        matrix = mmread(mat_path).tocsr()
        cells = pd.read_csv(barcodes_path, header=None, sep='\t')[0].astype(str)
        peaks = pd.read_csv(peaks_path, header=None, sep='\t')
        # create feature names "chr-start-end" like in R
        features = peaks.iloc[:, [0,1,2]].astype(str).agg('-'.join, axis=1)
        # create a minimal AnnData if anndata is available
        if anndata is not None:
            try:
                adata_atac = anndata.AnnData(X=matrix.T.tocsr(), obs=pd.DataFrame(index=cells.values), var=pd.DataFrame(index=features.values))
            except Exception:
                adata_atac = None

    # Subset to first 165376 features to match the R script
    #max_features = 165376
    #if matrix.shape[0] > max_features:
    #    logging.info('Subsetting matrix and features to first %d peaks', max_features)
    #    matrix = matrix[:max_features, :]
    #    features = features.iloc[:max_features].reset_index(drop=True)
    # assign row/col names via pandas indexing when converting to DataFrame as needed

    # ---------- Create Peak and GH ranges and overlaps ----------
    # Parse genehancer id from GFF attributes
    logging.info('Parsing GFF attributes for GeneHancer IDs')
    attrs = gff['attributes'].apply(parse_attributes_column)
    gff_attrs_df = pd.DataFrame(list(attrs))
    # genehancer id column may be named 'genehancer_id' or similar; try common keys
    if 'genehancer_id' in gff_attrs_df.columns:
        gff['genehancer_id'] = gff_attrs_df['genehancer_id']
    elif 'ID' in gff_attrs_df.columns:
        gff['genehancer_id'] = gff_attrs_df['ID']
    else:
        # fallback: use index as id
        gff['genehancer_id'] = gff.index.astype(str)

    print(peaks)
    peak_df = peaks.str.extract(r'(?P<Chromosome>[^:]+):(?P<Start>\d+)-(?P<End>\d+)')
    # Optional: Add feature column (e.g., from original index or name)
    peak_df["features"] = peaks.values
    peak_df["Start"] = peak_df["Start"].astype(int)
    peak_df["End"] = peak_df["End"].astype(int)
    print(peak_df)
    # Build PyRanges objects if available, else do a simple interval join
    '''
    peak_df = pd.DataFrame({
        'Chromosome': peaks.iloc[:len(peaks), 0].astype(str).values,
        'Start': peaks.iloc[:len(peaks), 1].astype(int).values,
        'End': peaks.iloc[:len(peaks), 2].astype(int).values,
        'features': peaks.values
    })
    '''
    gh_df = pd.DataFrame({
        'Chromosome': gff['seqid'].astype(str).values,
        'Start': gff['start'].astype(int).values,
        'End': gff['end'].astype(int).values,
        'genehancer_id': gff['genehancer_id'].astype(str).values
    })

    if pr is not None:
        logging.info('Using pyranges to find overlaps')
        pyr_peaks = pr.PyRanges(peak_df)
        pyr_gh = pr.PyRanges(gh_df)
        overlaps = pyr_gh.join(pyr_peaks)
        # overlaps has columns: Chromosome, Start, End (from GH), and columns from peaks with suffixes
        # build index mapping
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
        logging.info('pyranges not available, using naive overlap (may be slow)')
        # naive approach: iterate GH and find peaks that overlap
        rows = []
        cols = []
        peak_starts = peak_df['Start'].values
        peak_ends = peak_df['End'].values
        for i, (gstart, gend) in enumerate(zip(gh_df['Start'].values, gh_df['End'].values)):
            # boolean mask of overlapping peaks
            mask = (peak_starts <= gend) & (peak_ends >= gstart)
            j_indices = np.nonzero(mask)[0]
            if j_indices.size > 0:
                rows.extend([i] * len(j_indices))
                cols.extend(j_indices.tolist())
        connection_matrix = sp.csr_matrix((np.ones(len(rows), dtype=int), (rows, cols)),
                                          shape=(len(gh_df), len(peak_df)))
        row_names = gh_df['genehancer_id'].astype(str).values
        col_names = peak_df['features'].astype(str).values

    # drop GH rows with zero connections
    row_sums = np.asarray(connection_matrix.sum(axis=1)).ravel()
    nonzero_rows = row_sums != 0
    connection_matrix = connection_matrix[nonzero_rows, :]
    row_names = row_names[nonzero_rows]

    #---------- peaks per GH plot ----------
    peaks_per_GH = pd.Series(np.asarray(connection_matrix.sum(axis=1)).ravel())
    print(peaks_per_GH)
    fig, ax = plt.subplots(figsize=(8, 6))
    sns.histplot(peaks_per_GH, log_scale=(False, True), color='#440156', ax=ax)
    ax.set_xlim(0, 18)
    ax.set_title('Peaks per GH element', fontsize=16)
    ax.set_xlabel('Number of Peaks')
    ax.set_ylabel('GH elements (log10 scale)')
    fig.tight_layout()
    fig.savefig(IMAGES + '/peaks_per_GH.png', dpi=150)
    plt.close(fig)

    # ---------- Create GH cells matrix: connection_matrix %*% matrix ----------
    logging.info('Computing GH x cells matrix (sparse multiplication)')
    # ensure matrix and connection_matrix shapes align: matrix is peaks x cells
    gh_cells = connection_matrix.dot(matrix)

    X_gh = gh_cells.T.tocsr()  # cells x GH
    if sc is not None:
        var_gh = pd.DataFrame(index=row_names)
        obs_gh = pd.DataFrame(index=cells.values)
        adata_gh = ad.AnnData(X=X_gh, var=var_gh, obs=obs_gh)
        sc.pp.normalize_total(adata_gh, target_sum=1e4)
    else:
        adata_gh = None

    #adata_gh.write_h5ad(RESULTS + '/GH_cells.h5ad')
    #sc.pp.normalize_total(adata_gh, target_sum=1e4)

    mdata.mod['GH'] = adata_gh
    
    # ---------- Load cell type annotations ----------
    logging.info('Loading cell type table')
    cell_type_table_path = RESULTS + '/10X_multiome/cell_type_table.csv'
    if os.path.exists(cell_type_table_path):
        cell_type_table = pd.read_csv(cell_type_table_path, index_col=0)
        # Add cell type information to mdata.obs
        # Align by index (cell barcodes)
        common_cells = mdata.obs.index.intersection(cell_type_table.index)
        logging.info(f'Found {len(common_cells)} cells with cell type annotations')
        
        # Add all columns from cell_type_table to mdata.obs
        for col in cell_type_table.columns:
            mdata.obs[col] = cell_type_table.loc[common_cells, col].reindex(mdata.obs.index)
        
        # IMPORTANT: Also add to individual modalities' obs so scanpy can access them
        for modality in mdata.mod.keys():
            for col in cell_type_table.columns:
                mdata.mod[modality].obs[col] = cell_type_table.loc[common_cells, col].reindex(mdata.mod[modality].obs.index)
        
        logging.info(f'Added cell type columns: {list(cell_type_table.columns)}')
        print(mdata.obs)
        print(mdata.obs['Predicted_ID'])
        print(f"ATAC obs columns: {list(mdata.mod['atac'].obs.columns)}")
        print(f"GH obs columns: {list(mdata.mod['GH'].obs.columns)}")
        if 'rna' in mdata.mod.keys():
            print(f"RNA obs columns: {list(mdata.mod['rna'].obs.columns)}")
    else:
        logging.warning(f'Cell type table not found at {cell_type_table_path}')
    
    print(mdata)
    print(f"Available modalities: {list(mdata.mod.keys())}")
    print(mdata.mod['GH'])
    if 'rna' in mdata.mod.keys():
        print(mdata.mod['rna'])

    logging.info('Saving MuData object as .h5mu')
    mdata_output_path = RESULTS + '/GH_cells.h5mu'
    mdata.write(mdata_output_path)
    logging.info(f'MuData saved to {mdata_output_path}')
    # gh_cells is (n_GH x n_cells)
    # ---------- Build AnnData objects and run TF-IDF -> SVD -> UMAP -> clustering ----------
    # We'll use scanpy if available; otherwise perform SVD + UMAP manually
    # Create ATAC AnnData (cells x peaks)
    logging.info('Preparing AnnData for ATAC (this may use a lot of memory)')
    
    # TF-IDF on peaks x cells (original pipeline) -> apply to matrix (peaks x cells)
    logging.info('Computing TF-IDF and SVD for ATAC')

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
    
    # Plot UMAP colored by clusters
    sc.pl.umap(
        mdata.mod['atac'],
        color="clusters",
        size=5,  # Increased point size for better visibility
        frameon=True,
        legend_loc='right margin',
        legend_fontsize=10,
        title='ATAC UMAP - Clusters',
        figsize=(10, 8)  # Larger figure size
    )
    plt.savefig(IMAGES + '/ATAC_embedding.png', dpi=300, bbox_inches='tight')  # Higher DPI and tight bbox
    plt.close()
    
    # Plot UMAP colored by cell type
    sc.pl.umap(
        mdata.mod['atac'],
        color="Predicted_ID",
        size=5,  # Increased point size
        frameon=True,
        legend_loc='right margin',
        legend_fontsize=9,
        title='ATAC UMAP - Cell Types',
        figsize=(12, 8)  # Wider to accommodate legend
    )
    plt.savefig(IMAGES + '/ATAC_embedding_celltype.png', dpi=300, bbox_inches='tight')
    plt.close()


    # UMAP
    print(mdata.mod['GH'])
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
    
    # Plot UMAP colored by clusters
    sc.pl.umap(
        mdata.mod['GH'],
        color="clusters",
        size=5,  # Increased point size for better visibility
        frameon=True,
        legend_loc='right margin',
        legend_fontsize=10,
        title='GH UMAP - Clusters',
        figsize=(10, 8)  # Larger figure size
    )
    plt.savefig(IMAGES + '/GH_embedding.png', dpi=300, bbox_inches='tight')  # Higher DPI and tight bbox
    plt.close()
    
    # Plot UMAP colored by cell type
    sc.pl.umap(
        mdata.mod['GH'],
        color="Predicted_ID",
        size=5,  # Increased point size
        frameon=True,
        legend_loc='right margin',
        legend_fontsize=9,
        title='GH UMAP - Cell Types',
        figsize=(12, 8)  # Wider to accommodate legend
    )
    plt.savefig(IMAGES + '/GH_embedding_celltype.png', dpi=300, bbox_inches='tight')
    plt.close()
    
    # Save MuData object as .h5mu
    logging.info('Saving MuData object as .h5mu')
    mdata_output_path = RESULTS + '/GH_cells.h5mu'
    mdata.write(mdata_output_path)
    logging.info(f'MuData saved to {mdata_output_path}')

    try:
        import umap
        umap_model = umap.UMAP(n_components=2, random_state=0)
        umap_atac = umap_model.fit_transform(lsi_atac[:, 1:30])
    except Exception:
        umap_atac = lsi_atac[:, :2]

    # clustering via Leiden if scanpy available
    if sc is not None:
        adata_atac.obsm['X_lsi'] = lsi_atac
        adata_atac.obsm['X_umap'] = umap_atac
        sc.pp.neighbors(adata_atac, use_rep='X_lsi', n_neighbors=15)
        sc.tl.leiden(adata_atac, resolution=0.8, key_added='ATAC_leiden')
        # save umap plot
        sc.pl.embedding(adata_atac, basis='X_umap', color='ATAC_leiden', show=False,
                        title='ATAC embedding')
        plt.savefig(IMAGES / 'ATAC_embedding.png', dpi=150)
        plt.close()
        atac_clusters = adata_atac.obs['ATAC_leiden'].values
    else:
        atac_clusters = np.zeros(X_atac.shape[0], dtype=int)

    # Repeat for GH assay: GH_cells is GH x cells -> we want cells x GH for AnnData
    logging.info('Processing GH assay (TF-IDF + SVD + UMAP)')
    X_gh = gh_cells.T.tocsr()  # cells x GH
    if sc is not None:
        var_gh = pd.DataFrame(index=row_names)
        adata_gh = anndata.AnnData(X=X_gh, obs=obs.copy(), var=var_gh)
        sc.pp.normalize_total(adata_gh, target_sum=1e4)
    else:
        adata_gh = None

    # If muon is available, assemble a multimodal MuData container
    mu_data = None
    if mu is not None and adata_atac is not None and adata_gh is not None:
        logging.info('Creating MuData multimodal object with modalities: atac, gh')
        try:
            mu_data = mu.MuData({'atac': adata_atac, 'gh': adata_gh})
        except Exception:
            # fallback: keep separate AnnData objects
            mu_data = None

    tfidf_gh = TfidfTransformer()
    tfidf_cellsxgh = tfidf_gh.fit_transform(X_gh)
    svd_gh = TruncatedSVD(n_components=30, random_state=0)
    lsi_gh = svd_gh.fit_transform(tfidf_cellsxgh)
    try:
        umap_gh = umap_model.fit_transform(lsi_gh[:, 1:30])
    except Exception:
        umap_gh = lsi_gh[:, :2]

    if sc is not None:
        adata_gh.obsm['X_lsi'] = lsi_gh
        adata_gh.obsm['X_umap'] = umap_gh
        sc.pp.neighbors(adata_gh, use_rep='X_lsi', n_neighbors=15)
        sc.tl.leiden(adata_gh, resolution=0.8, key_added='GH_leiden')
        sc.pl.embedding(adata_gh, basis='X_umap', color='GH_leiden', show=False, title='GH embedding')
        plt.savefig(IMAGES / 'GH_embedding.png', dpi=150)
        plt.close()
        gh_clusters = adata_gh.obs['GH_leiden'].values
    else:
        gh_clusters = np.zeros(X_gh.shape[0], dtype=int)

    # If we have a MuData container and scanpy, create a joint LSI by concatenating
    # modality LSIs and run Leiden clustering on the joint representation.
    joint_clusters = None
    if mu is not None and mu_data is not None and sc is not None:
        try:
            logging.info('Creating joint LSI (concatenate ATAC and GH LSI) and clustering in MuData')
            # both lsi_atac and lsi_gh are cells x components
            joint_lsi = np.hstack([lsi_atac, lsi_gh])
            # store in MuData (obsm is per-modality; put joint in .obsm of MuData)
            mu_data.obsm['X_lsi_joint'] = joint_lsi
            # Create a temporary AnnData wrapper to run neighbors/leiden using scanpy
            adata_joint = anndata.AnnData(X=joint_lsi, obs=obs.copy())
            adata_joint.obsm['X_lsi'] = joint_lsi
            sc.pp.neighbors(adata_joint, use_rep='X_lsi', n_neighbors=15)
            sc.tl.leiden(adata_joint, resolution=0.8, key_added='joint_leiden')
            joint_clusters = adata_joint.obs['joint_leiden'].values
            # also attach cluster labels back into mu_data.obs
            mu_data.obs['joint_leiden'] = adata_joint.obs['joint_leiden'].values
            # save joint UMAP for visualization
            try:
                umap_joint = umap_model.fit_transform(joint_lsi[:, 1:30])
            except Exception:
                umap_joint = joint_lsi[:, :2]
            mu_data.obsm['X_umap_joint'] = umap_joint
            fig, ax = plt.subplots(figsize=(6, 5))
            sns.scatterplot(x=umap_joint[:, 0], y=umap_joint[:, 1], hue=mu_data.obs['joint_leiden'], palette='tab10', ax=ax, s=10, legend=False)
            ax.set_title('Joint modality embedding (UMAP)')
            fig.tight_layout()
            fig.savefig(IMAGES / 'joint_embedding.png', dpi=150)
            plt.close(fig)
        except Exception:
            logging.exception('Joint clustering in MuData failed; continuing without it')

    # Compute clustering metrics (ARI, AMI) if clusterings exist
    if (len(atac_clusters) == len(gh_clusters)):
        ARI = adjusted_rand_score(atac_clusters, gh_clusters)
        AMI = adjusted_mutual_info_score(atac_clusters, gh_clusters)
        logging.info('Clustering metrics: ARI=%.3f AMI=%.3f', ARI, AMI)

    # Save key outputs
    pd.DataFrame({'peaks_per_GH': peaks_per_GH}).to_csv(TABLES / 'peaks_per_GH.csv', index=False)
    # Save connection matrix row/col names
    pd.Series(row_names).to_csv(TABLES / 'connection_matrix_row_names.txt', index=False, header=False)
    pd.Series(col_names).to_csv(TABLES / 'connection_matrix_col_names.txt', index=False, header=False)

    logging.info('Done. Results and images saved under %s', RESULTS)


if __name__ == '__main__':
    main()
