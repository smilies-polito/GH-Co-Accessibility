#!/usr/bin/env python3
"""
gene_gh_correlation_analysis.py
Analyze association between GH element accessibility and gene expression using 
Jaccard Index

This script:
1. Loads MuData with GH accessibility and RNA expression
2. Loads GH-gene association database
3. Calculates similarity metrics (Jaccard Index) between GH elements and their linked genes
4. Provides filtering strategies: All GH, Elite GH, Overlapping GH, Cross-supported associations

Metrics:
- Jaccard Index: Measures overlap between binarized GH accessibility and gene expression
  Range: [0, 1], where 1 = perfect overlap, 0 = no overlap
"""

import numpy as np
import pandas as pd
import muon as mu
from pathlib import Path
from typing import List, Dict, Tuple, Optional
from scipy.stats import pearsonr, spearmanr
from scipy.sparse import issparse
from sklearn.metrics import jaccard_score
import warnings
warnings.filterwarnings('ignore')


class GeneGHCorrelationAnalyzer:
    """
    Analyzer for GH-gene expression correlation
    """
    
    def __init__(self, 
                 mdata_path: str,
                 gh_score_path: str,
                 gh_modality: str = 'GH',
                 rna_modality: str = 'rna'):
        """
        Initialize the analyzer with data paths
        
        Parameters:
        -----------
        mdata_path : str
            Path to MuData h5mu file
        gh_score_path : str
            Path to GH gene association scores file
        gh_modality : str
            Name of GH modality in MuData (default: 'GH')
        rna_modality : str
            Name of RNA modality in MuData (default: 'rna')
        """
        print("=" * 70)
        print("Gene-GH Correlation Analyzer")
        print("=" * 70)
        
        # Load MuData
        print(f"\nLoading MuData from: {mdata_path}")
        self.mdata = mu.read_h5mu(mdata_path)
        self.gh_modality = gh_modality
        self.rna_modality = rna_modality
        
        print(f"  ✓ Loaded MuData with {self.mdata.n_obs} cells")
        print(f"  ✓ Modalities: {list(self.mdata.mod.keys())}")
        print(f"  ✓ GH elements: {self.mdata.mod[gh_modality].n_vars}")
        print(f"  ✓ Genes: {self.mdata.mod[rna_modality].n_vars}")
        
        # Load GH-gene associations
        print(f"\nLoading GH-gene associations from: {gh_score_path}")
        self.gh_score = pd.read_csv(gh_score_path, sep='\t')
        print(f"  ✓ Loaded {len(self.gh_score)} GH-gene associations")
        print(f"  ✓ Unique GH elements: {self.gh_score['GHid'].nunique()}")
        print(f"  ✓ Unique genes: {self.gh_score['symbol'].nunique()}")
        
        # Create association column if not present
        if 'association' not in self.gh_score.columns:
            self.gh_score['association'] = (
                self.gh_score['GHid'].astype(str) + '_' + 
                self.gh_score['symbol'].astype(str)
            )
        
        print("\n" + "=" * 70)
    
    def get_gh_accessibility(self, gh_id: str) -> np.ndarray:
        """
        Get GH accessibility vector for a specific GH element
        
        Parameters:
        -----------
        gh_id : str
            GH element ID
            
        Returns:
        --------
        np.ndarray
            Accessibility vector across all cells
        """
        if gh_id not in self.mdata.mod[self.gh_modality].var_names:
            return None
        
        gh_data = self.mdata.mod[self.gh_modality][:, gh_id].X
        
        if issparse(gh_data):
            gh_data = gh_data.toarray().flatten()
        else:
            gh_data = gh_data.flatten()
        
        return gh_data
    
    def get_gene_expression(self, gene_symbol: str) -> np.ndarray:
        """
        Get gene expression vector for a specific gene
        
        Parameters:
        -----------
        gene_symbol : str
            Gene symbol
            
        Returns:
        --------
        np.ndarray
            Expression vector across all cells
        """
        if gene_symbol not in self.mdata.mod[self.rna_modality].var_names:
            return None
        
        expr_data = self.mdata.mod[self.rna_modality][:, gene_symbol].X
        
        if issparse(expr_data):
            expr_data = expr_data.toarray().flatten()
        else:
            expr_data = expr_data.flatten()
        
        return expr_data
    
    def calculate_correlation(self, 
                             gh_vector: np.ndarray, 
                             expr_vector: np.ndarray,
                             method: str = 'jaccard',
                             binarize_gh: bool = True,
                             binarize_expr: bool = True) -> Dict[str, float]:
        """
        Calculate similarity between GH accessibility and gene expression
        
        Parameters:
        -----------
        gh_vector : np.ndarray
            GH accessibility vector
        expr_vector : np.ndarray
            Gene expression vector
        method : str
            Similarity method: 'jaccard', 'pearson', or 'spearman'
        binarize_gh : bool
            If True, binarize GH accessibility (0/1) - required for jaccard
        binarize_expr : bool
            If True, binarize gene expression (0/1) - required for jaccard
            
        Returns:
        --------
        Dict with similarity score and method
        """
        # Binarize GH if requested
        if binarize_gh:
            gh_vector = (gh_vector > 0).astype(int)
        
        # Binarize expression if requested
        if binarize_expr:
            expr_vector = (expr_vector > 0).astype(int)
        
        # Calculate similarity
        if method == 'jaccard':
            # Jaccard Index: measures similarity between binary sets
            # Range: [0, 1], where 1 = perfect overlap
            score = jaccard_score(gh_vector, expr_vector, zero_division=0)
            return {
                'correlation': score,  # Keep 'correlation' key for compatibility
                'pvalue': np.nan,  # Jaccard doesn't have p-value
                'method': 'jaccard'
            }
        elif method == 'pearson':
            corr, pval = pearsonr(gh_vector, expr_vector)
            return {
                'correlation': corr,
                'pvalue': pval,
                'method': 'pearson'
            }
        elif method == 'spearman':
            corr, pval = spearmanr(gh_vector, expr_vector)
            return {
                'correlation': corr,
                'pvalue': pval,
                'method': 'spearman'
            }
        else:
            raise ValueError(f"Unknown method: {method}. Use 'jaccard', 'pearson', or 'spearman'")
        
        return {
            'correlation': score,
            'pvalue': np.nan
        }
    
    def calculate_gene_gh_correlation(self,
                                     gene_symbol: str,
                                     gh_id: str,
                                     method: str = 'jaccard',
                                     binarize_gh: bool = True,
                                     binarize_expr: bool = True) -> Optional[Dict]:
        """
        Calculate similarity for a specific gene-GH pair
        
        Parameters:
        -----------
        gene_symbol : str
            Gene symbol
        gh_id : str
            GH element ID
        method : str
            Similarity method: 'jaccard', 'pearson', or 'spearman'
        binarize_gh : bool
            Binarize GH accessibility (required for jaccard)
        binarize_expr : bool
            Binarize gene expression (required for jaccard)
            
        Returns:
        --------
        Dict with correlation results or None if data not available
        """
        # Get data
        gh_vector = self.get_gh_accessibility(gh_id)
        expr_vector = self.get_gene_expression(gene_symbol)
        
        if gh_vector is None or expr_vector is None:
            return None
        
        # Calculate correlation
        result = self.calculate_correlation(gh_vector, expr_vector, method, binarize_gh, binarize_expr)
        
        return {
            'gene': gene_symbol,
            'GHid': gh_id,
            'correlation': result['correlation'],
            'pvalue': result['pvalue']
        }
    
    def calculate_gene_all_gh_correlations(self,
                                          gene_symbol: str,
                                          filter_elite: bool = False,
                                          method: str = 'jaccard',
                                          binarize_gh: bool = True,
                                          binarize_expr: bool = True) -> pd.DataFrame:
        """
        Calculate similarity metrics for all GH elements linked to a gene
        
        Parameters:
        -----------
        gene_symbol : str
            Gene symbol
        filter_elite : bool
            Filter for elite associations only
        method : str
            Similarity method: 'jaccard', 'pearson', or 'spearman'
        binarize_gh : bool
            Binarize GH accessibility (required for jaccard)
        binarize_expr : bool
            Binarize gene expression (required for jaccard)
            
        Returns:
        --------
        pd.DataFrame
            DataFrame with similarity scores for all GH-gene pairs
        """
        # Get GH associations for this gene
        gene_assoc = self.gh_score[self.gh_score['symbol'] == gene_symbol].copy()
        
        if len(gene_assoc) == 0:
            return pd.DataFrame()
        
        if filter_elite:
            gene_assoc = gene_assoc[gene_assoc['is_elite'] == 1]
        
        # Calculate correlations
        results = []
        for _, row in gene_assoc.iterrows():
            gh_id = row['GHid']
            
            corr_result = self.calculate_gene_gh_correlation(
                gene_symbol, gh_id, method, binarize_gh, binarize_expr
            )
            
            if corr_result is not None:
                # Add association info
                corr_result['combined_score'] = row['combined_score']
                corr_result['is_elite'] = row['is_elite']
                corr_result['association'] = row['association']
                results.append(corr_result)
        
        if len(results) == 0:
            return pd.DataFrame()
        
        return pd.DataFrame(results)
    
    def create_gene_correlation_comparison_table(self,
                                                 gene_list: List[str],
                                                 conserved_associations_path: str = None,
                                                 circe_network_path: str = None,
                                                 method: str = 'jaccard',
                                                 binarize_gh: bool = True,
                                                 binarize_expr: bool = True,
                                                 aggregation: str = 'mean') -> pd.DataFrame:
        """
        Create comprehensive comparison table with multiple filtering strategies
        
        This calculates similarity metrics under different conditions:
        1. All GH elements (no filtering)
        2. Elite GH elements only (is_elite == 1)
        3. Overlapping GH elements (those present in data)
        4. Conserved associations only (from conserved_associations.csv)
        
        Parameters:
        -----------
        gene_list : List[str]
            List of gene symbols to analyze
        conserved_associations_path : str, optional
            Path to conserved_associations.csv file
        method : str
            Similarity method: 'jaccard', 'pearson', or 'spearman' (default: 'jaccard')
        binarize_gh : bool
            Binarize GH accessibility (default: True, required for jaccard)
        binarize_expr : bool
            Binarize gene expression (default: True, required for jaccard)
        aggregation : str
            Aggregation method (default: 'mean')
            
        Returns:
        --------
        pd.DataFrame
            Table with columns: gene, All_GH, Elite_GH, Overlapping_GH, 
                               Conserved_GH, n_gh_*
        """
        metric_name = "Jaccard Index" if method == 'jaccard' else "Correlation"
        print(f"\n{'='*70}")
        print(f"Creating {metric_name} comparison table")
        print(f"Method: {method}, Binarize GH: {binarize_gh}, Binarize Expr: {binarize_expr}, Aggregation: {aggregation}")
        print(f"{'='*70}\n")
        
        # Load cross-supported associations if path provided
        conserved_associations = None
        conserved_assoc_set = None
        if conserved_associations_path:
            print(f"Loading cross-supported associations from: {conserved_associations_path}")
            conserved_associations = pd.read_csv(conserved_associations_path)
            
            # Create association ID if not present
            if 'association' not in conserved_associations.columns:
                conserved_associations['association'] = (
                    conserved_associations['GHid'].astype(str) + '_' + 
                    conserved_associations['symbol'].astype(str)
                )
            
            conserved_assoc_set = set(conserved_associations['association'].unique())
            print(f"  ✓ Loaded {len(conserved_assoc_set)} unique cross-supported associations\n")

            # Compute Q75 threshold from the full CIRCE co-accessibility network
            if circe_network_path and Path(circe_network_path).exists():
                circe_df = pd.read_csv(circe_network_path)
                positive_coaccess = circe_df.loc[circe_df['coaccess'] > 0, 'coaccess']
                q75 = float(np.percentile(positive_coaccess.values, 75))
                print(f"  ✓ Q75 threshold from full CIRCE network "
                      f"({len(positive_coaccess):,} positive links): {q75:.4f}")
            else:
                mean_coaccess_all = conserved_associations.groupby('association')['coaccess'].mean()
                q75 = float(np.percentile(mean_coaccess_all.values, 75))
                print(f"  ✓ Q75 threshold from conserved associations (fallback): {q75:.4f}")

            # Filter conserved associations to those with max coaccess >= Q75
            max_coaccess = conserved_associations.groupby('association')['coaccess'].max()
            conserved_assoc_set_75 = set(max_coaccess[max_coaccess >= q75].index)
            print(f"  ✓ Associations above Q75: {len(conserved_assoc_set_75)}\n")
        
        results = []
        
        for gene in gene_list:
            print(f"Processing gene: {gene}")
            result_row = {'gene': gene}
            
            # Check if gene exists in RNA data
            if gene not in self.mdata.mod[self.rna_modality].var_names:
                print(f"  Warning: Gene '{gene}' not found in RNA data")
                result_row.update({
                    'All_GH': np.nan, 'n_gh_all': 0,
                    'Elite_GH': np.nan, 'n_gh_elite': 0,
                    'Overlapping_GH': np.nan, 'n_gh_overlapping': 0,
                    'Conserved_GH': np.nan, 'n_gh_conserved': 0
                })
                results.append(result_row)
                continue
            
            # 1. ALL GH elements (no filtering, including missing as 0 correlation)
            corr_all = self.calculate_gene_all_gh_correlations(
                gene, filter_elite=False, method=method, binarize_gh=binarize_gh, binarize_expr=binarize_expr
            )
            
            if len(corr_all) > 0:
                if aggregation == 'mean':
                    result_row['All_GH'] = corr_all['correlation'].mean()
                elif aggregation == 'median':
                    result_row['All_GH'] = corr_all['correlation'].median()
                elif aggregation == 'max':
                    result_row['All_GH'] = corr_all['correlation'].max()
                result_row['n_gh_all'] = len(corr_all)
            else:
                result_row['All_GH'] = np.nan
                result_row['n_gh_all'] = 0
            
            # 2. ELITE GH elements only
            corr_elite = self.calculate_gene_all_gh_correlations(
                gene, filter_elite=True, method=method, binarize_gh=binarize_gh, binarize_expr=binarize_expr
            )
            
            if len(corr_elite) > 0:
                if aggregation == 'mean':
                    result_row['Elite_GH'] = corr_elite['correlation'].mean()
                elif aggregation == 'median':
                    result_row['Elite_GH'] = corr_elite['correlation'].median()
                elif aggregation == 'max':
                    result_row['Elite_GH'] = corr_elite['correlation'].max()
                result_row['n_gh_elite'] = len(corr_elite)
            else:
                result_row['Elite_GH'] = np.nan
                result_row['n_gh_elite'] = 0
            
            # 3. Overlapping GH elements (same as All in this case, kept for consistency)
            result_row['Overlapping_GH'] = result_row['All_GH']
            result_row['n_gh_overlapping'] = result_row['n_gh_all']
            
            # 4. CONSERVED associations only
            # 5. CONSERVED associations filtered to top-75th-percentile co-accessibility
            if conserved_assoc_set is not None:
                gene_assoc = self.gh_score[self.gh_score['symbol'] == gene].copy()

                # --- step 4: all conserved ---
                gene_assoc_conserved = gene_assoc[
                    gene_assoc['association'].isin(conserved_assoc_set)
                ]
                if len(gene_assoc_conserved) > 0:
                    conserved_results = []
                    for _, row in gene_assoc_conserved.iterrows():
                        corr_result = self.calculate_gene_gh_correlation(
                            gene, row['GHid'], method, binarize_gh, binarize_expr
                        )
                        if corr_result is not None:
                            conserved_results.append(corr_result['correlation'])
                    if len(conserved_results) > 0:
                        if aggregation == 'mean':
                            result_row['Conserved_GH'] = np.mean(conserved_results)
                        elif aggregation == 'median':
                            result_row['Conserved_GH'] = np.median(conserved_results)
                        elif aggregation == 'max':
                            result_row['Conserved_GH'] = np.max(conserved_results)
                        result_row['n_gh_conserved'] = len(conserved_results)
                    else:
                        result_row['Conserved_GH'] = np.nan
                        result_row['n_gh_conserved'] = 0
                else:
                    result_row['Conserved_GH'] = np.nan
                    result_row['n_gh_conserved'] = 0

                # --- step 5: conserved > Q75 co-accessibility ---
                gene_assoc_75 = gene_assoc[
                    gene_assoc['association'].isin(conserved_assoc_set_75)
                ]
                if len(gene_assoc_75) > 0:
                    results_75 = []
                    for _, row in gene_assoc_75.iterrows():
                        corr_result = self.calculate_gene_gh_correlation(
                            gene, row['GHid'], method, binarize_gh, binarize_expr
                        )
                        if corr_result is not None:
                            results_75.append(corr_result['correlation'])
                    if len(results_75) > 0:
                        result_row['Conserved_GH_75'] = float(np.mean(results_75))
                        result_row['n_gh_conserved_75'] = len(results_75)
                    else:
                        result_row['Conserved_GH_75'] = np.nan
                        result_row['n_gh_conserved_75'] = 0
                else:
                    result_row['Conserved_GH_75'] = np.nan
                    result_row['n_gh_conserved_75'] = 0
            else:
                result_row['Conserved_GH'] = np.nan
                result_row['n_gh_conserved'] = 0
                result_row['Conserved_GH_75'] = np.nan
                result_row['n_gh_conserved_75'] = 0

            # Print summary
            all_corr = result_row.get('All_GH', np.nan)
            elite_corr = result_row.get('Elite_GH', np.nan)
            overlap_corr = result_row.get('Overlapping_GH', np.nan)
            cons_corr = result_row.get('Conserved_GH', np.nan)

            print(f"  All: {all_corr:.3f} ({result_row['n_gh_all']} GH), "
                  f"Elite: {elite_corr:.3f} ({result_row['n_gh_elite']} GH), "
                  f"Overlapping: {overlap_corr:.3f} ({result_row['n_gh_overlapping']} GH), "
                  f"Conserved: {cons_corr:.3f} ({result_row['n_gh_conserved']} GH)")
            
            results.append(result_row)
        
        result_df = pd.DataFrame(results)
        
        # Reorder columns for clarity
        col_order = ['gene', 'All_GH', 'Elite_GH', 'Overlapping_GH',
                     'Conserved_GH', 'Conserved_GH_75',
                     'n_gh_all', 'n_gh_elite',
                     'n_gh_overlapping', 'n_gh_conserved', 'n_gh_conserved_75']
        result_df = result_df[col_order]
        
        print(f"\n{'='*70}")
        print(f"Correlation comparison table complete!")
        print(f"{'='*70}\n")
        
        return result_df


# ============================================================================
# CONVENIENCE FUNCTIONS
# ============================================================================

def analyze_single_gene_correlation(analyzer: GeneGHCorrelationAnalyzer,
                                    gene_symbol: str,
                                    filter_elite: bool = False,
                                    method: str = 'jaccard',
                                    binarize_gh: bool = True,
                                    binarize_expr: bool = True) -> None:
    """
    Print comprehensive similarity analysis for a single gene using Jaccard Index
    """
    print("\n" + "=" * 70)
    print(f"Gene: {gene_symbol}")
    print("=" * 70)
    
    # Calculate correlations
    correlations = analyzer.calculate_gene_all_gh_correlations(
        gene_symbol, filter_elite, method, binarize_gh, binarize_expr
    )
    
    if len(correlations) == 0:
        print(f"  No similarity data available for '{gene_symbol}'")
        return
    
    metric_name = "Jaccard Index" if method == 'jaccard' else "Correlation"
    print(f"\nGH-Gene {metric_name} Analysis:")
    print(f"  Total GH elements: {len(correlations)}")
    if filter_elite:
        print(f"  (Elite associations only)")
    
    print(f"\n{metric_name} Statistics:")
    print(f"  Mean {metric_name}: {correlations['correlation'].mean():.3f}")
    print(f"  Median {metric_name}: {correlations['correlation'].median():.3f}")
    print(f"  Max {metric_name}: {correlations['correlation'].max():.3f}")
    print(f"  Min {metric_name}: {correlations['correlation'].min():.3f}")
    print(f"  Std deviation: {correlations['correlation'].std():.3f}")
    
    # Show top scoring GH elements
    print(f"\nTop 5 GH elements with highest {metric_name}:")
    top_5 = correlations.nlargest(5, 'correlation')
    for idx, row in top_5.iterrows():
        pval_str = f", p={row['pvalue']:.3e}" if not np.isnan(row['pvalue']) else ""
        print(f"  {row['GHid']}: {metric_name}={row['correlation']:.3f}{pval_str}")
    
    print(f"\nBottom 5 GH elements with lowest {metric_name}:")
    bottom_5 = correlations.nsmallest(5, 'correlation')
    for idx, row in bottom_5.iterrows():
        pval_str = f", p={row['pvalue']:.3e}" if not np.isnan(row['pvalue']) else ""
        print(f"  {row['GHid']}: {metric_name}={row['correlation']:.3f}{pval_str}")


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
            'mdata_path': snakemake.input.input_file,
            'output_file': snakemake.output.output_file,
            'dataset': snakemake.params.get('dataset', '10X_multiome'),
            'genehancer_path': snakemake.params.get('genehancer_path', None),
            'conserved_associations_path': snakemake.input.conserved_associations,
            'marker_genes_csv': snakemake.input.get('marker_genes', ''),
            'circe_network_path': snakemake.input.circe_network,
        }
        
    except NameError:
        # Standalone mode - use argparse
        import argparse
        parser = argparse.ArgumentParser(
            description='Analyze GH-gene correlation using Jaccard Index for marker genes'
        )
        parser.add_argument(
            '--input',
            required=True,
            help='Input MuData H5MU file with GH and RNA modalities'
        )
        parser.add_argument(
            '--output',
            required=True,
            help='Output Jaccard comparison table CSV file'
        )
        parser.add_argument(
            '--dataset',
            default='10X_multiome',
            help='Dataset name (default: 10X_multiome)'
        )
        parser.add_argument(
            '--genehancer-path',
            default=None,
            help='Path to GeneHancer reference directory (default: auto-detect)'
        )
        parser.add_argument(
            '--conserved-associations',
            default=None,
            help='Path to cross-supported associations CSV'
        )
        parser.add_argument(
            '--marker-genes-csv',
            default='',
            help='Path to rna_marker_genes.csv (top-3 DE markers per RNA cluster)'
        )
        parser.add_argument(
            '--circe-network',
            default=None,
            help='Path to full CIRCE co-accessibility network CSV (used for Q75 threshold)'
        )

        args = parser.parse_args()

        conserved_path = args.conserved_associations
        if conserved_path is None:
            conserved_path = f'TMPResults/{args.dataset}/associations/conserved_associations.csv'

        params = {
            'mdata_path': args.input,
            'output_file': args.output,
            'dataset': args.dataset,
            'genehancer_path': args.genehancer_path,
            'conserved_associations_path': conserved_path,
            'marker_genes_csv': args.marker_genes_csv,
            'circe_network_path': args.circe_network,
        }
    
    return params


def main(mdata_path, output_file, dataset='10X_multiome',
         genehancer_path=None, conserved_associations_path=None,
         marker_genes_csv='', circe_network_path=None):
    """
    Main analysis function
    
    Parameters:
    -----------
    mdata_path : str
        Path to MuData H5MU file
    output_file : str
        Path to output Jaccard comparison table CSV
    dataset : str
        Dataset name
    genehancer_path : str, optional
        Path to GeneHancer reference directory
    conserved_associations_path : str, optional
        Path to cross-supported associations CSV
    """
    from pathlib import Path
    
    # Determine GeneHancer path
    if genehancer_path is None:
        # Auto-detect using relative path (backward compatible)
        genehancer_path = Path(__file__).resolve().parents[4] / 'smilies/Bio'
    else:
        genehancer_path = Path(genehancer_path)
    
    # Validate GeneHancer path
    gh_score_file = genehancer_path / "Genehancer" / "GeneHancer_AnnotSV_gene_association_scores_v5.15.txt"
    if not gh_score_file.exists():
        raise FileNotFoundError(
            f"GeneHancer association file not found: {gh_score_file}\n"
            f"Expected structure: {genehancer_path}/Genehancer/GeneHancer_AnnotSV_gene_association_scores_v5.15.txt"
        )
    
    # Construct cross-supported associations path if not provided
    if conserved_associations_path is None:
        conserved_associations_path = f'TMPResults/{dataset}/associations/conserved_associations.csv'
    
    print("=" * 70)
    print("GENE-GH CORRELATION ANALYSIS (JACCARD INDEX)")
    print("=" * 70)
    print(f"MuData file: {mdata_path}")
    print(f"Output file: {output_file}")
    print(f"Dataset: {dataset}")
    print(f"GeneHancer path: {genehancer_path}")
    print(f"GH score file: {gh_score_file}")
    print(f"Cross-supported associations: {conserved_associations_path}")
    print("=" * 70)
    
    # Initialize analyzer
    analyzer = GeneGHCorrelationAnalyzer(
        mdata_path=mdata_path,
        gh_score_path=str(gh_score_file),
        gh_modality='GH',
        rna_modality='rna'
    )
    
    # --- Build marker gene task list (PBMC vs RNA-cluster mode) -------------
    pbmc_marker_genes = {
        'CD4+ T cells': ['CD4', 'CD3D', 'CD3E', 'CCR7', 'IL7R'],
        'CD8+ T cells': ['CD8A', 'CD8B', 'GZMA', 'GZMB', 'PRF1'],
        'Monocytes':    ['CD14', 'FCGR3A', 'LYZ', 'S100A8', 'S100A9'],
        'B cells':      ['CD19', 'MS4A1', 'CD79A', 'CD27'],
        'NK cells':     ['NCAM1', 'NKG7', 'GNLY', 'PRF1'],
    }

    # Detect mode from mdata: Predicted_ID populated → PBMC; else RNA clusters
    _has_predicted = (
        "Predicted_ID" in analyzer.mdata.obs.columns
        and analyzer.mdata.obs["Predicted_ID"].notna().any()
    )

    if _has_predicted:
        print("\nPBMC-mode: using curated cell-type marker genes.")
        task_list = list(pbmc_marker_genes.items())   # [(cell_type_name, [genes])]
    elif marker_genes_csv and Path(marker_genes_csv).exists():
        print(f"\nRNA-cluster mode: using DE marker genes from {marker_genes_csv}")
        mk_df = pd.read_csv(marker_genes_csv)
        task_list = []
        for cluster in sorted(mk_df['cluster'].unique(), key=lambda x: str(x)):
            genes = mk_df[mk_df['cluster'] == cluster]['gene'].tolist()
            task_list.append((f"cluster_{cluster}", genes))
    else:
        print("\nNo marker genes available — writing empty output.")
        pd.DataFrame(columns=['cell_type', 'gene', 'All_GH', 'Elite_GH',
                               'Overlapping_GH', 'Conserved_GH',
                               'n_gh_all', 'n_gh_elite',
                               'n_gh_overlapping', 'n_gh_conserved']).to_csv(
            output_file, index=False)
        return

    # Comprehensive Jaccard analysis per task
    print("\n" + "=" * 70)
    print("Comprehensive Jaccard Index Analysis")
    print("=" * 70)

    all_comparison_tables = []

    for cell_type_name, genes in task_list:
        print(f"\n{'='*70}")
        print(f"Analyzing {cell_type_name} markers")
        print(f"{'='*70}")

        comparison_table = analyzer.create_gene_correlation_comparison_table(
            gene_list=genes,
            conserved_associations_path=conserved_associations_path,
            circe_network_path=circe_network_path,
            method='jaccard',
            binarize_gh=True,
            binarize_expr=True,
            aggregation='mean'
        )

        comparison_table.insert(0, 'cell_type', cell_type_name)

        print(f"\n{cell_type_name} - Jaccard Index Comparison:")
        print(comparison_table.to_string(index=False))

        all_comparison_tables.append(comparison_table)
    
    # Combine all tables
    final_comparison_table = pd.concat(all_comparison_tables, ignore_index=True)
    
    # Save to file
    final_comparison_table.to_csv(output_file, index=False)
    print(f"\n{'='*70}")
    print(f"Final Jaccard Index comparison table saved to: {output_file}")
    print(f"{'='*70}")
    
    print("\n" + "=" * 70)
    print("Analysis complete!")
    print("=" * 70)


# ============================================================================
# ENTRY POINT
# ============================================================================

if __name__ == "__main__":
    params = get_parameters()
    main(**params)
