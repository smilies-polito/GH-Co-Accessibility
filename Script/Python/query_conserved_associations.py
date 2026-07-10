#!/usr/bin/env python3
"""
query_conserved_associations.py
Query cross-supported associations file for specific genes

This script reads the conserved_associations.csv file and allows filtering by gene
"""

import pandas as pd
import sys


def query_gene_associations(conserved_file: str, gene_symbol: str) -> pd.DataFrame:
    """
    Read cross-supported associations and filter by gene
    
    Parameters:
    -----------
    conserved_file : str
        Path to conserved_associations.csv file
    gene_symbol : str
        Gene symbol to filter for (e.g., 'CD4', 'CD8A')
        
    Returns:
    --------
    pd.DataFrame
        Filtered dataframe with only associations for the specified gene
    """
    # Read the cross-supported associations file
    print(f"Reading cross-supported associations from: {conserved_file}")
    df = pd.read_csv(conserved_file)
    print(f"  ✓ Loaded {len(df)} total cross-supported associations")
    
    # Check if symbol column exists (could be 'symbol' or 'gene')
    gene_col = None
    if 'symbol' in df.columns:
        gene_col = 'symbol'
    elif 'Gene' in df.columns:
        gene_col = 'Gene'
    else:
        print(f"Error: Could not find gene column. Available columns: {df.columns.tolist()}")
        return pd.DataFrame()
    
    # Filter for the specific gene
    gene_df = df[df[gene_col] == gene_symbol].copy()
    
    if len(gene_df) == 0:
        print(f"\n⚠️  No cross-supported associations found for gene '{gene_symbol}'")
        print(f"\nTip: Available genes (first 20):")
        unique_genes = df[gene_col].unique()[:20]
        for g in unique_genes:
            print(f"  - {g}")
        if len(df[gene_col].unique()) > 20:
            print(f"  ... and {len(df[gene_col].unique()) - 20} more")
    else:
        print(f"\n✓ Found {len(gene_df)} cross-supported associations for '{gene_symbol}'")
        
        # Print summary statistics
        if 'GHid' in gene_df.columns:
            print(f"  - Unique GH elements: {gene_df['GHid'].nunique()}")
        
        if 'coaccess' in gene_df.columns:
            print(f"  - Co-accessibility range: {gene_df['coaccess'].min():.4f} - {gene_df['coaccess'].max():.4f}")
            print(f"  - Mean co-accessibility: {gene_df['coaccess'].mean():.4f}")
        
        # Print column info
        print(f"\n  Available columns: {gene_df.columns.tolist()}")
    
    return gene_df


def query_multiple_genes(conserved_file: str, gene_list: list) -> pd.DataFrame:
    """
    Query multiple genes at once
    
    Parameters:
    -----------
    conserved_file : str
        Path to conserved_associations.csv file
    gene_list : list
        List of gene symbols to filter for
        
    Returns:
    --------
    pd.DataFrame
        Filtered dataframe with associations for all specified genes
    """
    # Read the cross-supported associations file
    print(f"Reading cross-supported associations from: {conserved_file}")
    df = pd.read_csv(conserved_file)
    print(f"  ✓ Loaded {len(df)} total cross-supported associations")
    
    # Check for gene column
    gene_col = 'symbol' if 'symbol' in df.columns else 'gene' if 'gene' in df.columns else None
    
    if gene_col is None:
        print(f"Error: Could not find gene column. Available columns: {df.columns.tolist()}")
        return pd.DataFrame()
    
    # Filter for the gene list
    gene_df = df[df[gene_col].isin(gene_list)].copy()
    
    print(f"\n✓ Found {len(gene_df)} cross-supported associations for {len(gene_list)} genes")
    
    # Print per-gene breakdown
    for gene in gene_list:
        gene_subset = gene_df[gene_df[gene_col] == gene]
        count = len(gene_subset)
        if count > 0 and 'coaccess' in gene_subset.columns:
            mean_coacc = gene_subset['coaccess'].mean()
            print(f"  - {gene}: {count} associations (mean co-accessibility: {mean_coacc:.4f})")
        else:
            print(f"  - {gene}: {count} associations")
    
    # Overall statistics
    if 'coaccess' in gene_df.columns and len(gene_df) > 0:
        print(f"\n  Overall co-accessibility statistics:")
        print(f"    - Range: {gene_df['coaccess'].min():.4f} - {gene_df['coaccess'].max():.4f}")
        print(f"    - Mean: {gene_df['coaccess'].mean():.4f}")
    
    return gene_df


# ============================================================================
# MAIN EXECUTION
# ============================================================================

if __name__ == "__main__":
    
    # Default path
    conserved_file = 'TMPResults/10X_multiome/associations/conserved_associations.csv'
    
    # Example 1: Query single gene
    print("=" * 70)
    print("EXAMPLE 1: Query associations for CD4 gene")
    print("=" * 70)
    
    cd4_associations = query_gene_associations(conserved_file, 'GNLY')
    
    if len(cd4_associations) > 0:
        print("\nFirst 10 associations:")
        print(cd4_associations.head(10).to_string(index=False))
        
        # Save to file
        output_path = 'TMPResults/10X_multiome/associations/CD4_conserved_associations.csv'
        cd4_associations.to_csv(output_path, index=False)
        print(f"\n✓ Saved to: {output_path}")
    
    
    print("\n" + "=" * 70)
    print("Query complete!")
    print("=" * 70)
    print("\nUsage:")
    print("  python query_conserved_associations.py <gene_symbol> [conserved_file.csv]")
    print("\nExample:")
    print("  python query_conserved_associations.py CD8A")
    print("  python query_conserved_associations.py GZMB TMPResults/10X_multiome/associations/conserved_associations.csv")
