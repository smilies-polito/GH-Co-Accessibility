#!/usr/bin/env python3
"""
gene_gh_specificity_analysis.py
Analyze GH element specificity for specific genes using GH-gene associations

This script:
1. Loads the comprehensive GH specificity matrix
2. Loads GH-gene association database
3. Provides functions to retrieve GH elements linked to specific genes
4. Calculates aggregate metrics (mean, median, etc.) for gene-associated GH elements
"""

import numpy as np
import pandas as pd
from pathlib import Path
from typing import List, Dict, Tuple, Optional
import warnings
warnings.filterwarnings('ignore')


class GeneGHSpecificityAnalyzer:
    """
    Analyzer for gene-specific GH element specificity
    """
    
    def __init__(self, 
                 specificity_matrix_path: str,
                 gh_score_path: str,
                 tmpdata_path: str = '/home/ldapusers/smilies/Bio'):
        """
        Initialize the analyzer with data paths
        
        Parameters:
        -----------
        specificity_matrix_path : str
            Path to the CSV file with GH specificity matrix (output from parallel analysis)
        gh_score_path : str
            Path to GH gene association scores file
        tmpdata_path : str
            Base path to TMPDATA directory
        """
        print("=" * 70)
        print("Gene-GH Specificity Analyzer")
        print("=" * 70)
        
        # Load specificity matrix
        print(f"\nLoading specificity matrix from: {specificity_matrix_path}")
        self.specificity_df = pd.read_csv(specificity_matrix_path, index_col=0)
        print(f"  ✓ Loaded {len(self.specificity_df)} GH elements")
        print(f"  ✓ Shape: {self.specificity_df.shape}")
        
        # Load GH-gene associations
        print(f"\nLoading GH-gene associations from: {gh_score_path}")
        self.gh_score = pd.read_csv(gh_score_path, sep='\t')
        print(f"  ✓ Loaded {len(self.gh_score)} GH-gene associations")
        print(f"  ✓ Unique GH elements: {self.gh_score['GHid'].nunique()}")
        print(f"  ✓ Unique genes: {self.gh_score['symbol'].nunique()}")
        
        # Extract cell types from column names
        self._extract_cell_types()
        
        # Extract metrics from column names
        self._extract_metrics()
        
        print(f"\n  ✓ Detected {len(self.cell_types)} cell types")
        print(f"  ✓ Detected {len(self.metrics)} metrics: {self.metrics}")
        print("\n" + "=" * 70)
    
    def _extract_cell_types(self):
        """Extract unique cell types from column names"""
        self.cell_types = []
        specificity_cols = [col for col in self.specificity_df.columns if col.endswith('_specificity')]
        
        for col in specificity_cols:
            cell_type = col.replace('_specificity', '')
            self.cell_types.append(cell_type)
    
    def _extract_metrics(self):
        """Extract available metrics from column names"""
        # Get first cell type and find all its metrics
        if self.cell_types:
            first_ct = self.cell_types[0]
            self.metrics = []
            for col in self.specificity_df.columns:
                if col.startswith(first_ct + '_'):
                    metric = col.replace(first_ct + '_', '')
                    if metric not in ['n_cells']:  # Exclude count columns
                        self.metrics.append(metric)
        else:
            self.metrics = []
    
    def get_gh_for_gene(self, 
                        gene_symbol: str, 
                        filter_elite: bool = False,
                        min_score: float = None) -> pd.DataFrame:
        """
        Get all GH elements associated with a specific gene
        
        Parameters:
        -----------
        gene_symbol : str
            Gene symbol (e.g., 'CCR7', 'CD4')
        filter_elite : bool
            If True, only return elite GH-gene associations (is_elite == 1)
        min_score : float, optional
            Minimum combined_score threshold for filtering associations
            
        Returns:
        --------
        pd.DataFrame
            DataFrame with GH-gene associations for the specified gene
        """
        # Filter for the specific gene
        gene_associations = self.gh_score[self.gh_score['symbol'] == gene_symbol].copy()
        
        if len(gene_associations) == 0:
            print(f"Warning: No GH associations found for gene '{gene_symbol}'")
            return pd.DataFrame()
        
        # Apply filters
        if filter_elite:
            gene_associations = gene_associations[gene_associations['is_elite'] == 1]
        
        if min_score is not None:
            gene_associations = gene_associations[gene_associations['combined_score'] >= min_score]
        
        return gene_associations
    
    def get_specificity_for_gene(self,
                                 gene_symbol: str,
                                 filter_elite: bool = False,
                                 min_score: float = None,
                                 include_missing_as_zeros: bool = False) -> pd.DataFrame:
        """
        Get specificity metrics for all GH elements associated with a gene
        
        Parameters:
        -----------
        gene_symbol : str
            Gene symbol
        filter_elite : bool
            Filter for elite associations only
        min_score : float, optional
            Minimum association score threshold
        include_missing_as_zeros : bool
            If True, GH elements not found in specificity matrix will be added as rows of zeros.
            If False (default), missing GH elements are dropped with a warning.
            
        Returns:
        --------
        pd.DataFrame
            Specificity matrix subset for GH elements linked to the gene
        """
        # Get GH elements for this gene
        gene_gh_assoc = self.get_gh_for_gene(gene_symbol, filter_elite, min_score)
        
        if len(gene_gh_assoc) == 0:
            return pd.DataFrame()
        
        # Get unique GH elements
        gh_elements = gene_gh_assoc['GHid'].unique()
        
        # Subset specificity matrix to these GH elements
        # Find which GH elements are in our specificity matrix
        available_gh = [gh for gh in gh_elements if gh in self.specificity_df.index]
        missing_gh = [gh for gh in gh_elements if gh not in self.specificity_df.index]
        
        if len(available_gh) == 0:
            print(f"Warning: None of the {len(gh_elements)} GH elements for '{gene_symbol}' "
                  f"found in specificity matrix")
            if not include_missing_as_zeros:
                return pd.DataFrame()
        
        if len(missing_gh) > 0:
            print(f"Note: {len(available_gh)}/{len(gh_elements)} GH elements found in specificity matrix")
            if include_missing_as_zeros:
                print(f"      Adding {len(missing_gh)} missing GH elements as zeros")
        
        # Get available data
        if len(available_gh) > 0:
            result_df = self.specificity_df.loc[available_gh].copy()
        else:
            result_df = pd.DataFrame()
        
        # Add missing GH elements as zeros if requested
        if include_missing_as_zeros and len(missing_gh) > 0:
            # Create DataFrame with zeros for missing GH elements
            zero_rows = pd.DataFrame(
                0.0,
                index=missing_gh,
                columns=self.specificity_df.columns
            )
            
            # Concatenate with available data
            if len(result_df) > 0:
                result_df = pd.concat([result_df, zero_rows])
            else:
                result_df = zero_rows
        
        return result_df
    
    def calculate_gene_aggregate_metrics(self,
                                        gene_symbol: str,
                                        filter_elite: bool = False,
                                        min_score: float = None,
                                        aggregation: str = 'mean',
                                        include_missing_as_zeros: bool = False) -> pd.DataFrame:
        """
        Calculate aggregate metrics across all GH elements for a gene
        
        Parameters:
        -----------
        gene_symbol : str
            Gene symbol
        filter_elite : bool
            Filter for elite associations only
        min_score : float, optional
            Minimum association score threshold
        aggregation : str
            Aggregation method: 'mean', 'median', 'max', 'min', or 'std'
        include_missing_as_zeros : bool
            If True, include missing GH elements as zeros in aggregation
            
        Returns:
        --------
        pd.DataFrame
            Single-row DataFrame with aggregated metrics for each cell type
        """
        # Get specificity data for this gene
        gene_spec = self.get_specificity_for_gene(gene_symbol, filter_elite, min_score, include_missing_as_zeros)
        
        if len(gene_spec) == 0:
            return pd.DataFrame()
        
        # Calculate aggregate metrics
        if aggregation == 'mean':
            aggregated = gene_spec.mean()
        elif aggregation == 'median':
            aggregated = gene_spec.median()
        elif aggregation == 'max':
            aggregated = gene_spec.max()
        elif aggregation == 'min':
            aggregated = gene_spec.min()
        elif aggregation == 'std':
            aggregated = gene_spec.std()
        else:
            raise ValueError(f"Unknown aggregation method: {aggregation}")
        
        # Convert to DataFrame
        result = pd.DataFrame([aggregated])
        result.insert(0, 'gene', gene_symbol)
        result.insert(1, 'n_gh_elements', len(gene_spec))
        
        return result
    
    def compare_genes_specificity(self,
                                  gene_list: List[str],
                                  cell_type: str,
                                  metric: str = 'specificity',
                                  filter_elite: bool = False,
                                  min_score: float = None,
                                  aggregation: str = 'mean',
                                  include_missing_as_zeros: bool = False) -> pd.DataFrame:
        """
        Compare specificity metrics across multiple genes for a specific cell type
        
        Parameters:
        -----------
        gene_list : List[str]
            List of gene symbols to compare
        cell_type : str
            Cell type name (sanitized format, e.g., 'CD4pos_T_cells')
        metric : str
            Metric to compare (e.g., 'specificity', 'sensitivity')
        filter_elite : bool
            Filter for elite associations only
        min_score : float, optional
            Minimum association score threshold
        aggregation : str
            Aggregation method
        include_missing_as_zeros : bool
            If True, include missing GH elements as zeros in aggregation
    
        Returns:
        --------
        pd.DataFrame
            Comparison table with genes and their metrics
        """
        results = []
        
        metric_col = f"{cell_type}_{metric}"
        
        if metric_col not in self.specificity_df.columns:
            available_cols = [col for col in self.specificity_df.columns if cell_type in col]
            raise ValueError(f"Column '{metric_col}' not found. Available columns for '{cell_type}': {available_cols}")
        
        for gene in gene_list:
            gene_spec = self.get_specificity_for_gene(gene, filter_elite, min_score, include_missing_as_zeros)
            
            if len(gene_spec) == 0:
                results.append({
                    'gene': gene,
                    'n_gh_elements': 0,
                    metric: np.nan
                })
                continue
            
            # Calculate aggregate for this specific metric
            if aggregation == 'mean':
                value = gene_spec[metric_col].mean()
            elif aggregation == 'median':
                value = gene_spec[metric_col].median()
            elif aggregation == 'max':
                value = gene_spec[metric_col].max()
            elif aggregation == 'min':
                value = gene_spec[metric_col].min()
            elif aggregation == 'std':
                value = gene_spec[metric_col].std()
            else:
                value = gene_spec[metric_col].mean()
            
            results.append({
                'gene': gene,
                'n_gh_elements': len(gene_spec),
                metric: value
            })
        
        return pd.DataFrame(results).sort_values(metric, ascending=False)
    
    def analyze_gene_celltype_profile(self,
                                     gene_symbol: str,
                                     filter_elite: bool = False,
                                     min_score: float = None,
                                     include_missing_as_zeros: bool = False) -> pd.DataFrame:
        """
        Get specificity profile across all cell types for a gene
        
        Parameters:
        -----------
        gene_symbol : str
            Gene symbol
        filter_elite : bool
            Filter for elite associations only
        min_score : float, optional
            Minimum association score threshold
        include_missing_as_zeros : bool
            If True, include missing GH elements as zeros in aggregation
            
        Returns:
        --------
        pd.DataFrame
            Table with mean specificity and sensitivity for each cell type
        """
        gene_spec = self.get_specificity_for_gene(gene_symbol, filter_elite, min_score, include_missing_as_zeros)
        
        if len(gene_spec) == 0:
            return pd.DataFrame()
        
        results = []
        
        for cell_type in self.cell_types:
            spec_col = f"{cell_type}_specificity"
            sens_col = f"{cell_type}_sensitivity"
            
            if spec_col in gene_spec.columns and sens_col in gene_spec.columns:
                results.append({
                    'cell_type': cell_type,
                    'mean_specificity': gene_spec[spec_col].mean(),
                    'mean_sensitivity': gene_spec[sens_col].mean(),
                    'median_specificity': gene_spec[spec_col].median(),
                    'median_sensitivity': gene_spec[sens_col].median(),
                    'max_specificity': gene_spec[spec_col].max(),
                    'n_gh_elements': len(gene_spec)
                })
        
        result_df = pd.DataFrame(results)
        result_df = result_df.sort_values('mean_specificity', ascending=False)
        
        return result_df
    
    def find_genes_by_celltype_specificity(self,
                                          cell_type: str,
                                          min_specificity: float = 0.8,
                                          filter_elite: bool = False,
                                          top_n: int = 20,
                                          include_missing_as_zeros: bool = False) -> pd.DataFrame:
        """
        Find genes with high mean GH specificity for a cell type
        
        Parameters:
        -----------
        cell_type : str
            Cell type name (sanitized)
        min_specificity : float
            Minimum mean specificity threshold
        filter_elite : bool
            Filter for elite associations
        top_n : int
            Return top N genes
        include_missing_as_zeros : bool
            If True, include missing GH elements as zeros in aggregation
            
        Returns:
        --------
        pd.DataFrame
            Genes ranked by mean GH specificity for the cell type
        """
        spec_col = f"{cell_type}_specificity"
        
        if spec_col not in self.specificity_df.columns:
            raise ValueError(f"Cell type '{cell_type}' not found in specificity matrix")
        
        # Get all unique genes
        unique_genes = self.gh_score['symbol'].unique()
        
        print(f"Analyzing {len(unique_genes)} genes for cell type '{cell_type}'...")
        
        results = []
        for i, gene in enumerate(unique_genes):
            if (i + 1) % 1000 == 0:
                print(f"  Processed {i+1}/{len(unique_genes)} genes...")
            
            gene_spec = self.get_specificity_for_gene(gene, filter_elite, include_missing_as_zeros=include_missing_as_zeros)
            
            if len(gene_spec) == 0:
                continue
            
            mean_spec = gene_spec[spec_col].mean()
            
            if mean_spec >= min_specificity:
                results.append({
                    'gene': gene,
                    'mean_specificity': mean_spec,
                    'median_specificity': gene_spec[spec_col].median(),
                    'max_specificity': gene_spec[spec_col].max(),
                    'n_gh_elements': len(gene_spec)
                })
        
        result_df = pd.DataFrame(results)
        result_df = result_df.sort_values('mean_specificity', ascending=False)
        
        if top_n is not None:
            result_df = result_df.head(top_n)
        
        return result_df
    
    def create_gene_specificity_comparison_table(self,
                                                  gene_list: List[str],
                                                  cell_type: str,
                                                  metric: str = 'specificity',
                                                  conserved_associations_path: str = None,
                                                  aggregation: str = 'mean') -> pd.DataFrame:
        """
        Create comprehensive comparison table with multiple filtering strategies
        
        This function mimics the R script approach by calculating metrics under different conditions:
        1. All GH elements (no filtering)
        2. Elite GH elements only (is_elite == 1)
        3. Conserved associations only (from conserved_associations.csv)
        
        Parameters:
        -----------
        gene_list : List[str]
            List of gene symbols to analyze
        cell_type : str
            Cell type name (sanitized format, e.g., 'CD4pos_T_cells')
        metric : str
            Metric to calculate (default: 'specificity')
        conserved_associations_path : str, optional
            Path to conserved_associations.csv file
            If None, defaults to 'TMPResults/10X_multiome/associations/conserved_associations.csv'
        aggregation : str
            Aggregation method (default: 'mean')
            
        Returns:
        --------
        pd.DataFrame
            Table with columns: gene, All_GH, Elite_GH, Conserved_GH, n_gh_all, n_gh_elite, n_gh_conserved
        """
        print(f"\n{'='*70}")
        print(f"Creating specificity comparison table for {cell_type}")
        print(f"Metric: {metric}, Aggregation: {aggregation}")
        print(f"{'='*70}\n")
        
        # Load cross-supported associations if path provided
        conserved_associations = None
        if conserved_associations_path:
            print(f"Loading cross-supported associations from: {conserved_associations_path}")
            conserved_associations = pd.read_csv(conserved_associations_path)
            
            # Create association ID if not present (GHid_symbol)
            if 'association' not in conserved_associations.columns:
                conserved_associations['association'] = (
                    conserved_associations['GHid'].astype(str) + '_' + 
                    conserved_associations['symbol'].astype(str)
                )
            
            conserved_assoc_set = set(conserved_associations['association'].unique())
            print(f"  ✓ Loaded {len(conserved_assoc_set)} unique cross-supported associations\n")
        
        # Create association column in gh_score if not present
        if 'association' not in self.gh_score.columns:
            self.gh_score['association'] = (
                self.gh_score['GHid'].astype(str) + '_' + 
                self.gh_score['symbol'].astype(str)
            )
        
        metric_col = f"{cell_type}_{metric}"
        
        if metric_col not in self.specificity_df.columns:
            available_cols = [col for col in self.specificity_df.columns if cell_type in col]
            raise ValueError(f"Column '{metric_col}' not found. Available columns for '{cell_type}': {available_cols}")
        
        results = []
        
        for gene in gene_list:
            print(f"Processing gene: {gene}")
            result_row = {'gene': gene}
            
            # 1. ALL GH elements (no filtering)
            gene_spec_all = self.get_specificity_for_gene(
                gene, 
                filter_elite=False, 
                include_missing_as_zeros=True
            )
            
            if len(gene_spec_all) > 0:
                if aggregation == 'mean':
                    result_row['All_GH'] = gene_spec_all[metric_col].mean()
                elif aggregation == 'median':
                    result_row['All_GH'] = gene_spec_all[metric_col].median()
                elif aggregation == 'max':
                    result_row['All_GH'] = gene_spec_all[metric_col].max()
                result_row['n_gh_all'] = len(gene_spec_all)
            else:
                result_row['All_GH'] = np.nan
                result_row['n_gh_all'] = 0
            
            # 2. ELITE GH elements only
            gene_spec_elite = self.get_specificity_for_gene(
                gene,
                filter_elite=True,
                include_missing_as_zeros=True
            )
            
            if len(gene_spec_elite) > 0:
                if aggregation == 'mean':
                    result_row['Elite_GH'] = gene_spec_elite[metric_col].mean()
                elif aggregation == 'median':
                    result_row['Elite_GH'] = gene_spec_elite[metric_col].median()
                elif aggregation == 'max':
                    result_row['Elite_GH'] = gene_spec_elite[metric_col].max()
                result_row['n_gh_elite'] = len(gene_spec_elite)
            else:
                result_row['Elite_GH'] = np.nan
                result_row['n_gh_elite'] = 0
            
            # 3. Overlapping GH elements only
            gene_spec_overlapping = self.get_specificity_for_gene(
                gene,
                filter_elite=False,
                include_missing_as_zeros=False
            )
            
            if len(gene_spec_overlapping) > 0:
                if aggregation == 'mean':
                    result_row['Overlapping_GH'] = gene_spec_overlapping[metric_col].mean()
                elif aggregation == 'median':
                    result_row['Overlapping_GH'] = gene_spec_overlapping[metric_col].median()
                elif aggregation == 'max':
                    result_row['Overlapping_GH'] = gene_spec_overlapping[metric_col].max()
                result_row['n_gh_overlapping'] = len(gene_spec_overlapping)
            else:
                result_row['Overlapping_GH'] = np.nan
                result_row['n_gh_overlapping'] = 0

            # 3. CONSERVED associations only
            if conserved_associations is not None:
                # Get all GH associations for this gene
                gene_assoc = self.gh_score[self.gh_score['symbol'] == gene].copy()
                
                # Filter to only cross-supported associations
                gene_assoc_conserved = gene_assoc[
                    gene_assoc['association'].isin(conserved_assoc_set)
                ]
                
                if len(gene_assoc_conserved) > 0:
                    # Get GH IDs
                    conserved_gh_ids = gene_assoc_conserved['GHid'].unique()
                    
                    # Subset specificity matrix
                    available_gh = [gh for gh in conserved_gh_ids if gh in self.specificity_df.index]
                    
                    if len(available_gh) > 0:
                        gene_spec_conserved = self.specificity_df.loc[available_gh]
                        
                        if aggregation == 'mean':
                            result_row['Conserved_GH'] = gene_spec_conserved[metric_col].mean()
                        elif aggregation == 'median':
                            result_row['Conserved_GH'] = gene_spec_conserved[metric_col].median()
                        elif aggregation == 'max':
                            result_row['Conserved_GH'] = gene_spec_conserved[metric_col].max()
                        result_row['n_gh_conserved'] = len(available_gh)
                    else:
                        result_row['Conserved_GH'] = np.nan
                        result_row['n_gh_conserved'] = 0
                else:
                    result_row['Conserved_GH'] = np.nan
                    result_row['n_gh_conserved'] = 0
            else:
                result_row['Conserved_GH'] = np.nan
                result_row['n_gh_conserved'] = 0
            
            print(f"  All: {result_row.get('All_GH', 'N/A'):.3f} ({result_row['n_gh_all']} GH), "
                  f"Elite: {result_row.get('Elite_GH', 'N/A'):.3f} ({result_row['n_gh_elite']} GH), "
                  f"Overlapping: {result_row.get('Overlapping_GH', 'N/A'):.3f} ({result_row['n_gh_overlapping']} GH), "
                  f"Conserved: {result_row.get('Conserved_GH', 'N/A'):.3f} ({result_row['n_gh_conserved']} GH)")
            
            results.append(result_row)
        
        result_df = pd.DataFrame(results)
        
        # Reorder columns for clarity
        col_order = ['gene', 'All_GH', 'Elite_GH', 'Overlapping_GH', 'Conserved_GH',
                     'n_gh_all', 'n_gh_elite', 'n_gh_overlapping', 'n_gh_conserved']
        result_df = result_df[col_order]
        
        print(f"\n{'='*70}")
        print(f"Comparison table complete!")
        print(f"{'='*70}\n")
        
        return result_df


# ============================================================================
# CONVENIENCE FUNCTIONS
# ============================================================================

def analyze_single_gene(analyzer: GeneGHSpecificityAnalyzer,
                        gene_symbol: str,
                        filter_elite: bool = True,
                        min_score: float = None) -> None:
    """
    Print comprehensive analysis for a single gene
    """
    print("\n" + "=" * 70)
    print(f"Gene: {gene_symbol}")
    print("=" * 70)
    
    # Get GH associations
    gh_assoc = analyzer.get_gh_for_gene(gene_symbol, filter_elite, min_score)
    print(f"\nGH-Gene Associations:")
    print(f"  Total associations: {len(gh_assoc)}")
    if filter_elite:
        print(f"  (Elite associations only)")
    
    if len(gh_assoc) == 0:
        print(f"  No associations found for '{gene_symbol}'")
        return
    
    print(f"  Unique GH elements: {gh_assoc['GHid'].nunique()}")
    print(f"  Score range: {gh_assoc['combined_score'].min():.3f} - {gh_assoc['combined_score'].max():.3f}")
    
    # Get specificity data
    gene_spec = analyzer.get_specificity_for_gene(gene_symbol, filter_elite, min_score)
    
    if len(gene_spec) == 0:
        print(f"\n  No specificity data available")
        return
    
    print(f"\nSpecificity Data:")
    print(f"  GH elements with data: {len(gene_spec)}")
    
    # Cell type profile
    print(f"\nCell Type Specificity Profile:")
    profile = analyzer.analyze_gene_celltype_profile(gene_symbol, filter_elite, min_score)
    print(profile.to_string(index=False))
    
    # Aggregate metrics
    print(f"\nAggregate Metrics (mean across all GH elements):")
    aggregated = analyzer.calculate_gene_aggregate_metrics(gene_symbol, filter_elite, min_score)
    
    # Show first few columns (most interesting)
    important_cols = ['gene', 'n_gh_elements', 'n_cells_total', 'n_cells_gh_positive']
    for col in important_cols:
        if col in aggregated.columns:
            print(f"  {col}: {aggregated[col].values[0]}")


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
            'dataset': snakemake.params.get('dataset', '10X_multiome'),
            'genehancer_path': snakemake.params.get('genehancer_path', None),
            'conserved_associations_path': snakemake.input.conserved_associations,
            'marker_genes_csv': snakemake.input.get('marker_genes', ''),
        }
        
    except NameError:
        # Standalone mode - use argparse
        import argparse
        parser = argparse.ArgumentParser(
            description='Analyze GH element specificity for marker genes'
        )
        parser.add_argument(
            '--input',
            required=True,
            help='Input GH specificity matrix CSV file'
        )
        parser.add_argument(
            '--output',
            required=True,
            help='Output comparison table CSV file'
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

        args = parser.parse_args()

        conserved_path = args.conserved_associations
        if conserved_path is None:
            conserved_path = f'TMPResults/{args.dataset}/associations/conserved_associations.csv'

        params = {
            'input_file': args.input,
            'output_file': args.output,
            'dataset': args.dataset,
            'genehancer_path': args.genehancer_path,
            'conserved_associations_path': conserved_path,
            'marker_genes_csv': args.marker_genes_csv,
        }
    
    return params


def main(input_file, output_file, dataset='10X_multiome',
         genehancer_path=None, conserved_associations_path=None,
         marker_genes_csv=''):
    """
    Main analysis function
    
    Parameters:
    -----------
    input_file : str
        Path to GH specificity matrix CSV
    output_file : str
        Path to output comparison table CSV
    dataset : str
        Dataset name
    genehancer_path : str, optional
        Path to GeneHancer reference directory
    conserved_associations_path : str, optional
        Path to cross-supported associations CSV
    """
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
    print("GENE-GH SPECIFICITY ANALYSIS")
    print("=" * 70)
    print(f"Input file: {input_file}")
    print(f"Output file: {output_file}")
    print(f"Dataset: {dataset}")
    print(f"GeneHancer path: {genehancer_path}")
    print(f"GH score file: {gh_score_file}")
    print(f"Cross-supported associations: {conserved_associations_path}")
    print("=" * 70)
    
    # Initialize analyzer
    analyzer = GeneGHSpecificityAnalyzer(
        specificity_matrix_path=input_file,
        gh_score_path=str(gh_score_file)
    )
    
    cd4_t_cell_markers = [
    'CD4',      # Primary marker
    'CD3D',     # T cell receptor
    'CD3E',     # T cell receptor  
    'CCR7',     # Naive/central memory
    'IL7R',     # Naive/memory
    'TCF7',     # T cell development
    'LEF1',     # T cell development
    'SELL',     # L-selectin
    'LCK',      # T cell kinase
    'IL2RA'     # Activated T cells
    ]

    cd8_t_cell_markers = [
    'CD8A',     # Primary marker
    'CD8B',     # CD8 beta chain
    'CD3D',     # T cell receptor
    'CD3E',     # T cell receptor
    'GZMA',     # Cytotoxic effector
    'GZMB',     # Cytotoxic effector
    'GZMK',     # Cytotoxic effector
    'PRF1',     # Perforin
    'GNLY',     # Granulysin (also in NK)
    'NKG7',     # Effector marker
    'CCR7',     # Naive marker
    'IL7R',     # Naive/memory
    'IFNG',     # Effector cytokine
    'EOMES',    # Memory/effector TF
    'PDCD1'     # Exhaustion/activation
    ]
    b_cell_markers_simple = [
    'CD19',     # Pan-B cell
    'MS4A1',    # CD20 - mature B
    'CD79A',    # BCR component
    'CD27',     # Memory B cells
    'CD38',     # Plasmablasts/activated
    'IGHM',     # IgM
    'IGHD',     # IgD
    'SDC1',     # Plasma cells
    'MZB1'      # Plasma/marginal zone
]
    monocyte_markers_simple = [
    'CD14',      # Classical monocytes (primary)
    'FCGR3A',    # CD16 - non-classical (CD16+ monocytes)
    'LYZ',       # Pan-monocyte
    'S100A8',    # Classical enriched
    'S100A9',    # Classical enriched
    'MS4A7',     # Non-classical/CD16+ marker
    'HLA-DRA',   # Intermediate monocytes
    'CD68',      # Pan-monocyte
    'CSF1R'      # Monocyte development
]
    
    
    # Define marker genes for different cell types
    cd4_t_cell_markers = ['CD4', 'CD3D', 'CD3E', 'CCR7', 'IL7R']
    cd8_t_cell_markers = ['CD8A', 'CD8B', 'GZMA', 'GZMB', 'PRF1']
    b_cell_markers = ['CD19', 'MS4A1', 'CD79A', 'CD27']
    monocyte_markers = ['CD14', 'FCGR3A', 'LYZ', 'S100A8', 'S100A9']
    nk_markers = ['NCAM1', 'NKG7', 'GNLY','PRF1']

    pbmc_marker_genes = {
        'CD4+ T cells': cd4_t_cell_markers,
        'CD8+ T cells': cd8_t_cell_markers,
        'Monocytes': monocyte_markers,
        'B cells': b_cell_markers,
        'NK cells': nk_markers
    }

    # Decide which cell types and genes to use:
    # - PBMC mode: at least one PBMC-named cell type column exists in the matrix
    # - RNA-cluster mode: columns are numeric leiden clusters → use DE marker genes
    pbmc_ct_sanitized = [k.replace('+', 'pos').replace(' ', '_') for k in pbmc_marker_genes]
    has_pbmc_columns = any(ct in analyzer.cell_types for ct in pbmc_ct_sanitized)

    if has_pbmc_columns:
        print("\nPBMC-mode: using named cell types with curated marker genes.")
        task_list = [
            (ct_name, genes, ct_name.replace('+', 'pos').replace(' ', '_'))
            for ct_name, genes in pbmc_marker_genes.items()
            if ct_name.replace('+', 'pos').replace(' ', '_') in analyzer.cell_types
        ]
    elif marker_genes_csv and Path(marker_genes_csv).exists():
        print(f"\nRNA-cluster mode: using DE marker genes from {marker_genes_csv}")
        mk_df = pd.read_csv(marker_genes_csv)
        task_list = []
        for cluster in sorted(mk_df['cluster'].unique(), key=lambda x: str(x)):
            genes = mk_df[mk_df['cluster'] == cluster]['gene'].tolist()
            cl_str = str(cluster)
            if cl_str in analyzer.cell_types:
                task_list.append((f"cluster_{cl_str}", genes, cl_str))
        if not task_list:
            print("  Warning: no cluster names from marker CSV matched the specificity matrix columns.")
    else:
        print("\nGeneric fallback: no marker genes CSV found — writing empty output.")
        pd.DataFrame(columns=['cell_type', 'gene', 'All_GH', 'Elite_GH', 'Conserved_GH',
                               'n_gh_all', 'n_gh_elite', 'n_gh_conserved']).to_csv(output_file, index=False)
        return

    # Create comparison tables for each cell type
    all_comparison_tables = []

    for cell_type_name, genes, cell_type_sanitized in task_list:
        print(f"\n{'='*70}")
        print(f"Analyzing {cell_type_name} markers")
        print(f"{'='*70}")

        comparison_table = analyzer.create_gene_specificity_comparison_table(
            gene_list=genes,
            cell_type=cell_type_sanitized,
            metric='specificity',
            conserved_associations_path=conserved_associations_path,
            aggregation='mean'
        )

        # Add cell type column
        comparison_table.insert(0, 'cell_type', cell_type_name)

        print(f"\n{cell_type_name} - Specificity Comparison:")
        print(comparison_table.to_string(index=False))

        all_comparison_tables.append(comparison_table)

    # Combine all tables
    final_comparison_table = pd.concat(all_comparison_tables, ignore_index=True)
    
    # Save to file
    final_comparison_table.to_csv(output_file, index=False)
    print(f"\n{'='*70}")
    print(f"Final comparison table saved to: {output_file}")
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
