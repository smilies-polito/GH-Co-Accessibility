#!/usr/bin/env python3
"""
plot_gene_metrics_comparison.py
Create bar plots comparing GH metrics (Specificity, Jaccard Index, AMI) across different filtering strategies

This script:
1. Loads specificity and correlation/similarity comparison tables
2. Creates grouped bar plots by gene showing All_GH, Elite_GH, and Conserved_GH metrics
3. Supports multiple cell types and metrics
4. Generates publication-quality figures
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path
from typing import List, Dict, Optional
import warnings
warnings.filterwarnings('ignore')

# Custom color palette (matching GH_adaptability.py)
CUSTOM_COLORS = ['#931D39', '#F20152', '#FE4684', '#FE90B5', '#FFB5CE']

# Set style
sns.set_style("whitegrid")
plt.rcParams['font.size'] = 10
plt.rcParams['axes.labelsize'] = 12
plt.rcParams['axes.titlesize'] = 14
plt.rcParams['legend.fontsize'] = 10
plt.rcParams['figure.dpi'] = 150


def plot_gene_metrics_barplot(df: pd.DataFrame,
                              metric_name: str,
                              output_path: str,
                              title: str = None,
                              ylabel: str = None,
                              figsize: tuple = (12, 6),
                              colors: List[str] = None,
                              show_values: bool = True) -> None:
    """
    Create grouped bar plot comparing All_GH, Elite_GH, Conserved_GH, and optionally Conserved_GH_75 for each gene
    
    Parameters:
    -----------
    df : pd.DataFrame
        DataFrame with columns: gene, All_GH, Elite_GH, Conserved_GH, optionally Conserved_GH_75
    metric_name : str
        Name of the metric being plotted (for labeling)
    output_path : str
        Path to save the figure
    title : str, optional
        Plot title
    ylabel : str, optional
        Y-axis label
    figsize : tuple
        Figure size (width, height)
    colors : List[str], optional
        List of colors for the categories
    show_values : bool
        If True, show values on top of bars (default: True)
    """
    # Check if we have 75th percentile data
    has_75th = 'Conserved_GH_75' in df.columns
    n_bars = 4 if has_75th else 3
    
    if colors is None:
        # Colors from light pink to dark pink
        colors = [CUSTOM_COLORS[4], CUSTOM_COLORS[3], CUSTOM_COLORS[2], CUSTOM_COLORS[0]]  # Light to dark
    
    # Prepare data
    genes = df['gene'].tolist()
    all_gh = df['All_GH'].tolist()
    elite_gh = df['Elite_GH'].tolist()
    conserved_gh = df['Conserved_GH'].tolist()
    conserved_gh_75 = df['Conserved_GH_75'].tolist() if has_75th else None
    
    # Set up bar positions
    x = np.arange(len(genes))
    width = 0.8 / n_bars  # Adjust width based on number of bars
    
    # Create figure
    fig, ax = plt.subplots(figsize=figsize)
    
    # Create bars
    if has_75th:
        bars1 = ax.bar(x - 1.5*width, all_gh, width, label='All GH', color=colors[0], alpha=0.8)
        bars2 = ax.bar(x - 0.5*width, elite_gh, width, label='Elite GH', color=colors[1], alpha=0.8)
        bars3 = ax.bar(x + 0.5*width, conserved_gh, width, label='Cross-Supported GH', color=colors[2], alpha=0.8)
        bars4 = ax.bar(x + 1.5*width, conserved_gh_75, width, label='Cross-Supported GH (>Q3)', color=colors[3], alpha=0.8)
        all_bars = [bars1, bars2, bars3, bars4]
    else:
        bars1 = ax.bar(x - width, all_gh, width, label='All GH', color=colors[0], alpha=0.8)
        bars2 = ax.bar(x, elite_gh, width, label='Elite GH', color=colors[1], alpha=0.8)
        bars3 = ax.bar(x + width, conserved_gh, width, label='Cross-Supported GH', color=colors[2], alpha=0.8)
        all_bars = [bars1, bars2, bars3]
    
    # Customize plot
    ax.set_xlabel('Gene', fontsize=12, fontweight='bold')
    ax.set_ylabel(ylabel if ylabel else metric_name, fontsize=12, fontweight='bold')
    ax.set_title(title if title else f'{metric_name} by Gene and GH Filtering Strategy', 
                 fontsize=14, fontweight='bold', pad=20)
    ax.set_xticks(x)
    ax.set_xticklabels(genes, rotation=45, ha='right')
    ax.legend(loc='upper right', frameon=True, fancybox=True, shadow=True)
    ax.grid(axis='y', alpha=0.3)
    
    # Add value labels on bars if requested
    if show_values:
        for bars in all_bars:
            for bar in bars:
                height = bar.get_height()
                if not np.isnan(height):
                    ax.text(bar.get_x() + bar.get_width()/2., height,
                           f'{height:.2f}',
                           ha='center', va='bottom', fontsize=8)
    
    plt.tight_layout()
    plt.savefig(output_path, dpi=150, bbox_inches='tight')
    plt.close()
    
    print(f"  ✓ Saved: {output_path}")


def plot_celltype_comparison(df: pd.DataFrame,
                             metric_name: str,
                             output_path: str,
                             title: str = None,
                             figsize: tuple = (14, 8),
                             colors: List[str] = None) -> None:
    """
    Create faceted bar plots for multiple cell types
    
    Parameters:
    -----------
    df : pd.DataFrame
        DataFrame with columns: cell_type, gene, All_GH, Elite_GH, Conserved_GH
    metric_name : str
        Name of the metric being plotted
    output_path : str
        Path to save the figure
    title : str, optional
        Overall plot title
    figsize : tuple
        Figure size
    colors : List[str], optional
        List of colors for the three categories
    """
    if colors is None:
        colors = [CUSTOM_COLORS[0], CUSTOM_COLORS[2], CUSTOM_COLORS[4]]
    
    # Get unique cell types
    cell_types = df['cell_type'].unique()
    n_cell_types = len(cell_types)
    
    # Create subplots
    fig, axes = plt.subplots(n_cell_types, 1, figsize=figsize, squeeze=False)
    axes = axes.flatten()
    
    for idx, cell_type in enumerate(cell_types):
        ax = axes[idx]
        
        # Filter data for this cell type
        df_ct = df[df['cell_type'] == cell_type].copy()
        
        genes = df_ct['gene'].tolist()
        all_gh = df_ct['All_GH'].tolist()
        elite_gh = df_ct['Elite_GH'].tolist()
        conserved_gh = df_ct['Conserved_GH'].tolist()
        
        # Set up bar positions
        x = np.arange(len(genes))
        width = 0.25
        
        # Create bars
        ax.bar(x - width, all_gh, width, label='All GH', color=colors[0], alpha=0.8)
        ax.bar(x, elite_gh, width, label='Elite GH', color=colors[1], alpha=0.8)
        ax.bar(x + width, conserved_gh, width, label='Cross-Supported GH', color=colors[2], alpha=0.8)
        
        # Customize subplot
        ax.set_ylabel(metric_name, fontsize=10, fontweight='bold')
        ax.set_title(f'{cell_type}', fontsize=12, fontweight='bold')
        ax.set_xticks(x)
        ax.set_xticklabels(genes, rotation=45, ha='right', fontsize=9)
        ax.grid(axis='y', alpha=0.3)
        
        # Add legend only to first subplot
        if idx == 0:
            ax.legend(loc='upper right', frameon=True, fontsize=9)
    
    # Overall title
    if title:
        fig.suptitle(title, fontsize=16, fontweight='bold', y=0.995)
    
    plt.tight_layout()
    plt.savefig(output_path, dpi=150, bbox_inches='tight')
    plt.close()
    
    print(f"  ✓ Saved: {output_path}")


def plot_heatmap_comparison(df: pd.DataFrame,
                            metric_name: str,
                            output_path: str,
                            title: str = None,
                            figsize: tuple = (14, 6),
                            vmin: float = 0,
                            vmax: float = 1) -> None:
    """
    Create heatmap showing metric values across genes and filtering strategies
    
    Parameters:
    -----------
    df : pd.DataFrame
        DataFrame with columns: gene, All_GH, Elite_GH, Conserved_GH, optionally cell_type
    metric_name : str
        Name of the metric
    output_path : str
        Path to save the figure
    title : str, optional
        Plot title
    figsize : tuple
        Figure size (default: 14, 6 for horizontal layout)
    vmin : float
        Minimum value for color scale (default: 0)
    vmax : float
        Maximum value for color scale (default: 1)
    """
    # Check if cell_type column exists
    has_celltype = 'cell_type' in df.columns
    has_75th = 'Conserved_GH_75' in df.columns
    
    # Store cell type info for later use
    celltype_info = None
    if has_celltype:
        celltype_info = df[['cell_type', 'gene']].copy()
    
    # Prepare data for heatmap - TRANSPOSE for horizontal layout
    cols_to_include = ['gene', 'All_GH', 'Elite_GH', 'Conserved_GH']
    col_labels = ['All GH', 'Elite GH', 'Cross-Supported GH']
    
    if has_75th:
        cols_to_include.append('Conserved_GH_75')
        col_labels.append('Cross-Supported GH (>Q3)')
    
    heatmap_data = df[cols_to_include].set_index('gene')
    heatmap_data.columns = col_labels
    
    # Transpose the data to make it horizontal (genes as columns, metrics as rows)
    heatmap_data = heatmap_data.T
    
    # Adjust figure size if we have cell types - now width adjusts instead of height
    if has_celltype:
        n_genes = len(df)
        figsize = (max(14, n_genes * 0.6), 6)
    
    # Create figure with space for legend at bottom
    fig, ax = plt.subplots(figsize=figsize)
    
    # Create heatmap with horizontal colorbar at bottom, more space for labels
    sns.heatmap(heatmap_data, annot=True, fmt='.3f', cmap='RdPu', 
                cbar_kws={'label': metric_name, 'orientation': 'horizontal', 
                         'pad': 0.15, 'aspect': 30, 'shrink': 0.8}, 
                linewidths=0.5, linecolor='white',
                ax=ax, vmin=vmin, vmax=vmax,
                annot_kws={'fontsize': 11})
    
    # If we have cell types, add visual separation lines and labels
    if has_celltype and celltype_info is not None:
        # Get cell type boundaries and positions (now for columns instead of rows)
        cell_types = df['cell_type'].unique()
        boundaries = []
        x_positions = []
        cumsum = 0
        
        for ct in cell_types:
            count = len(df[df['cell_type'] == ct])
            x_positions.append(cumsum + count/2)  # Middle position for label
            cumsum += count
            boundaries.append(cumsum)
        
        # Draw VERTICAL lines to separate cell types (since genes are now columns)
        for boundary in boundaries[:-1]:  # Don't draw after last group
            ax.axvline(x=boundary, color='black', linewidth=2.5)
        
        # Add colored background regions for each cell type
        cumsum = 0
        colors_bg = [CUSTOM_COLORS[4], CUSTOM_COLORS[3]]  # Light pink alternating
        for idx, ct in enumerate(cell_types):
            count = len(df[df['cell_type'] == ct])
            # Add subtle background color (vertical spans now)
            ax.axvspan(cumsum, cumsum + count, facecolor=colors_bg[idx % 2], 
                      alpha=0.1, zorder=0)
            
            # Add cell type label at the TOP (above the plot)
            ax.text(cumsum + count/2, 1.02, ct, 
                   fontsize=12, fontweight='bold', 
                   style='italic', color=CUSTOM_COLORS[0],
                   ha='center', va='bottom', rotation=0,
                   transform=ax.get_xaxis_transform())
            cumsum += count
    
    # Customize - swap axis labels since data is transposed
    ax.set_xlabel('Gene', fontsize=14, fontweight='bold', labelpad=10)
    ax.set_ylabel('', fontsize=14, fontweight='bold')  # Remove y-axis label
    ax.set_title(title if title else f'{metric_name} Heatmap', 
                fontsize=16, fontweight='bold', pad=30 if has_celltype else 20)
    
    # Increase tick label sizes
    ax.tick_params(axis='x', labelsize=11)
    ax.tick_params(axis='y', labelsize=12)
    
    # Adjust colorbar label size
    cbar = ax.collections[0].colorbar
    cbar.ax.tick_params(labelsize=10)
    cbar.set_label(metric_name, fontsize=12, fontweight='bold')
    
    plt.tight_layout()
    plt.savefig(output_path, dpi=150, bbox_inches='tight')
    plt.close()
    
    print(f"  ✓ Saved: {output_path}")


def plot_metric_counts(df: pd.DataFrame,
                      output_path: str,
                      title: str = None,
                      figsize: tuple = (12, 6)) -> None:
    """
    Create bar plot showing the number of GH elements for each gene and filtering strategy
    
    Parameters:
    -----------
    df : pd.DataFrame
        DataFrame with columns: gene, n_gh_all, n_gh_elite, n_gh_conserved
    output_path : str
        Path to save the figure
    title : str, optional
        Plot title
    figsize : tuple
        Figure size
    """
    genes = df['gene'].tolist()
    n_all = df['n_gh_all'].tolist()
    n_elite = df['n_gh_elite'].tolist()
    n_conserved = df['n_gh_conserved'].tolist()
    
    # Set up bar positions
    x = np.arange(len(genes))
    width = 0.25
    
    # Create figure
    fig, ax = plt.subplots(figsize=figsize)
    
    # Create bars with different shades
    bars1 = ax.bar(x - width, n_all, width, label='All GH', color=CUSTOM_COLORS[0], alpha=0.8)
    bars2 = ax.bar(x, n_elite, width, label='Elite GH', color=CUSTOM_COLORS[2], alpha=0.8)
    bars3 = ax.bar(x + width, n_conserved, width, label='Cross-Supported GH', color=CUSTOM_COLORS[4], alpha=0.8)
    
    # Customize plot
    ax.set_xlabel('Gene', fontsize=12, fontweight='bold')
    ax.set_ylabel('Number of GH Elements', fontsize=12, fontweight='bold')
    ax.set_title(title if title else 'Number of GH Elements by Gene and Filtering Strategy', 
                fontsize=14, fontweight='bold', pad=20)
    ax.set_xticks(x)
    ax.set_xticklabels(genes, rotation=45, ha='right')
    ax.legend(loc='upper right', frameon=True, fancybox=True, shadow=True)
    ax.grid(axis='y', alpha=0.3)
    
    # Add value labels on bars
    for bars in [bars1, bars2, bars3]:
        for bar in bars:
            height = bar.get_height()
            if not np.isnan(height) and height > 0:
                ax.text(bar.get_x() + bar.get_width()/2., height,
                       f'{int(height)}',
                       ha='center', va='bottom', fontsize=8)
    
    plt.tight_layout()
    plt.savefig(output_path, dpi=150, bbox_inches='tight')
    plt.close()
    
    print(f"  ✓ Saved: {output_path}")


def create_all_plots(specificity_path: str = None,
                    jaccard_path: str = None,
                    ami_path: str = None,
                    output_dir: str = 'TMPResults/IMAGES',
                    plot_by_celltype: bool = False) -> None:
    """
    Create all comparison plots for available metrics
    
    Parameters:
    -----------
    specificity_path : str, optional
        Path to specificity comparison CSV
    jaccard_path : str, optional
        Path to Jaccard Index comparison CSV
    ami_path : str, optional
        Path to AMI comparison CSV
    output_dir : str
        Directory to save plots
    plot_by_celltype : bool
        If True and data has cell_type column, create faceted plots by cell type
    """
    # Create output directory if needed
    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)
    
    print("=" * 70)
    print("Gene Metrics Comparison Plotting")
    print("=" * 70)
    
    # Plot Specificity
    if specificity_path and Path(specificity_path).exists():
        print(f"\nProcessing Specificity data from: {specificity_path}")
        df_spec = pd.read_csv(specificity_path)
        
        # Try to load 75th percentile data and merge if available
        spec_75_path = specificity_path.replace('specificity_comparison.csv', 'specificity_comparison_75.csv')
        if not Path(spec_75_path).exists():
            # Try alternative path based on cross-supported associations
            spec_75_path = specificity_path.replace('marker_genes_specificity_comparison.csv', 
                                                   'marker_genes_specificity_comparison_75.csv')
        
        if Path(spec_75_path).exists():
            print(f"  ✓ Loading 75th percentile data from: {spec_75_path}")
            df_spec_75 = pd.read_csv(spec_75_path)
            # Merge the Conserved_GH column from 75th percentile as Conserved_GH_75
            if 'Conserved_GH' in df_spec_75.columns:
                df_spec_75_conserved = df_spec_75[['gene', 'Conserved_GH']].rename(
                    columns={'Conserved_GH': 'Conserved_GH_75'}
                )
                df_spec = df_spec.merge(df_spec_75_conserved, on='gene', how='left')
                print(f"  ✓ Added Conserved_GH_75 column with 75th percentile data")
        
        # Single plot (no cell type division)
        plot_gene_metrics_barplot(
            df_spec,
            metric_name='Specificity',
            output_path=str(output_path / 'specificity_comparison.png'),
            ylabel='Specificity Score',
            title='GH Element Specificity by Gene'
        )
        
        # Heatmap
        plot_heatmap_comparison(
            df_spec,
            metric_name='Specificity',
            output_path=str(output_path / 'specificity_heatmap.png'),
            title='GH Element Specificity Heatmap'
        )
        
        # Count plot
        if all(col in df_spec.columns for col in ['n_gh_all', 'n_gh_elite', 'n_gh_conserved']):
            plot_metric_counts(
                df_spec,
                output_path=str(output_path / 'gh_element_counts.png'),
                title='Number of GH Elements per Gene'
            )
    
    # Plot Jaccard Index
    if jaccard_path and Path(jaccard_path).exists():
        print(f"\nProcessing Jaccard Index data from: {jaccard_path}")
        df_jaccard = pd.read_csv(jaccard_path)
        
        # Try to load 75th percentile data and merge if available
        jaccard_75_path = jaccard_path.replace('jaccard_comparison.csv', 'jaccard_comparison_75.csv')
        if not Path(jaccard_75_path).exists():
            # Try alternative path based on cross-supported associations
            jaccard_75_path = jaccard_path.replace('marker_genes_jaccard_comparison.csv', 
                                                   'marker_genes_jaccard_comparison_75.csv')
        
        if Path(jaccard_75_path).exists():
            print(f"  ✓ Loading 75th percentile data from: {jaccard_75_path}")
            df_jaccard_75 = pd.read_csv(jaccard_75_path)
            # Merge the Conserved_GH column from 75th percentile as Conserved_GH_75
            if 'Conserved_GH' in df_jaccard_75.columns:
                df_jaccard_75_conserved = df_jaccard_75[['gene', 'Conserved_GH']].rename(
                    columns={'Conserved_GH': 'Conserved_GH_75'}
                )
                df_jaccard = df_jaccard.merge(df_jaccard_75_conserved, on='gene', how='left')
                print(f"  ✓ Added Conserved_GH_75 column with 75th percentile data")
        
        plot_gene_metrics_barplot(
            df_jaccard,
            metric_name='Jaccard Index',
            output_path=str(output_path / 'jaccard_comparison.png'),
            ylabel='Jaccard Index',
            title='Jaccard Index by Gene',
            show_values=False
        )
        
        plot_heatmap_comparison(
            df_jaccard,
            metric_name='Jaccard Index',
            output_path=str(output_path / 'jaccard_heatmap.png'),
            title='Jaccard Index Heatmap',
            vmin=0,
            vmax=0.55
        )
    
    # Plot AMI
    if ami_path and Path(ami_path).exists():
        print(f"\nProcessing AMI data from: {ami_path}")
        df_ami = pd.read_csv(ami_path)
        
        plot_gene_metrics_barplot(
            df_ami,
            metric_name='AMI',
            output_path=str(output_path / 'ami_comparison.png'),
            ylabel='Adjusted Mutual Information',
            title='AMI by Gene'
        )
        
        plot_heatmap_comparison(
            df_ami,
            metric_name='AMI',
            output_path=str(output_path / 'ami_heatmap.png'),
            title='AMI Heatmap'
        )
    
    print("\n" + "=" * 70)
    print("Plotting complete!")
    print("=" * 70)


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
            'specificity_path': snakemake.input.specificity,
            'jaccard_path': snakemake.input.jaccard,
            'heatmap_spec_path': snakemake.output.heatmap_spec,
            'heatmap_jaccard_path': snakemake.output.heatmap_jaccard,
            'barplot_spec_path': snakemake.output.barplot_spec,
            'barplot_jaccard_path': snakemake.output.barplot_jaccard,
            'dataset': snakemake.params.get('dataset', '10X_multiome'),
            'plot_by_celltype': snakemake.params.get('plot_by_celltype', False)
        }
        
    except NameError:
        # Standalone mode - use argparse
        import argparse
        parser = argparse.ArgumentParser(
            description='Create visualization plots for GH metrics comparison'
        )
        parser.add_argument(
            '--specificity',
            required=True,
            help='Input specificity comparison CSV file'
        )
        parser.add_argument(
            '--jaccard',
            required=True,
            help='Input Jaccard comparison CSV file'
        )
        parser.add_argument(
            '--output-dir',
            required=True,
            help='Output directory for plots'
        )
        parser.add_argument(
            '--dataset',
            default='10X_multiome',
            help='Dataset name (default: 10X_multiome)'
        )
        parser.add_argument(
            '--plot-by-celltype',
            action='store_true',
            help='Create separate plots per cell type (default: False)'
        )
        
        args = parser.parse_args()
        
        # Construct output paths
        output_dir = Path(args.output_dir)
        
        params = {
            'specificity_path': args.specificity,
            'jaccard_path': args.jaccard,
            'heatmap_spec_path': str(output_dir / 'specificity_heatmap.png'),
            'heatmap_jaccard_path': str(output_dir / 'jaccard_heatmap.png'),
            'barplot_spec_path': str(output_dir / 'specificity_comparison.png'),
            'barplot_jaccard_path': str(output_dir / 'jaccard_comparison.png'),
            'dataset': args.dataset,
            'plot_by_celltype': args.plot_by_celltype
        }
    
    return params


def main(specificity_path, jaccard_path, heatmap_spec_path, heatmap_jaccard_path,
         barplot_spec_path, barplot_jaccard_path, dataset='10X_multiome', 
         plot_by_celltype=False):
    """
    Main plotting function
    
    Parameters:
    -----------
    specificity_path : str
        Path to specificity comparison CSV
    jaccard_path : str
        Path to Jaccard comparison CSV
    heatmap_spec_path : str
        Path to save specificity heatmap
    heatmap_jaccard_path : str
        Path to save Jaccard heatmap
    barplot_spec_path : str
        Path to save specificity barplot
    barplot_jaccard_path : str
        Path to save Jaccard barplot
    dataset : str
        Dataset name
    plot_by_celltype : bool
        Whether to create separate plots per cell type
    """
    print("=" * 70)
    print("PLOT GENE METRICS COMPARISON")
    print("=" * 70)
    print(f"Specificity data: {specificity_path}")
    print(f"Jaccard data: {jaccard_path}")
    print(f"Dataset: {dataset}")
    print(f"Plot by cell type: {plot_by_celltype}")
    print("=" * 70)
    
    # Determine output directory from one of the output paths
    output_dir = str(Path(heatmap_spec_path).parent)
    
    # Create output directory if it doesn't exist
    Path(output_dir).mkdir(parents=True, exist_ok=True)
    
    # Create all plots
    create_all_plots(
        specificity_path=specificity_path if Path(specificity_path).exists() else None,
        jaccard_path=jaccard_path if Path(jaccard_path).exists() else None,
        ami_path=None,  # AMI not currently tracked in workflow
        output_dir=output_dir,
        plot_by_celltype=plot_by_celltype
    )
    
    print("\n" + "=" * 70)
    print(f"Generated plots saved to: {output_dir}")
    print("=" * 70)
    
    # List generated files
    print("\nGenerated files:")
    for path in [heatmap_spec_path, heatmap_jaccard_path, barplot_spec_path, barplot_jaccard_path]:
        if Path(path).exists():
            print(f"  ✓ {path}")
        else:
            print(f"  ✗ {path} (not created)")


# ============================================================================
# ENTRY POINT
# ============================================================================

if __name__ == "__main__":
    params = get_parameters()
    main(**params)
