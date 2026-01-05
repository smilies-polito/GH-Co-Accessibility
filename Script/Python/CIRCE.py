#!/usr/bin/env python3
"""
CIRCE.py
Co-accessibility network analysis with optional metacells
Works both with Snakemake and standalone
"""

import numpy as np
import circe as ci
import scanpy as sc
import scipy as sp
import muon as mu
from pathlib import Path
import matplotlib.pyplot as plt
import argparse


def get_parameters():
    """Get parameters from either Snakemake or command line"""
    
    try:
        # Running via Snakemake script: directive
        params = {
            'input_file': snakemake.input.input_file,
            'output_file': snakemake.output.output_file,
            'metacells': snakemake.config.get('METACELLS', True),
            'njobs': snakemake.threads if hasattr(snakemake, 'threads') else 4,
        }
        print("🐍 Running via Snakemake")
        return params
        
    except NameError:
        # Running standalone from command line
        parser = argparse.ArgumentParser(
            description='CIRCE: Co-accessibility network analysis'
        )
        parser.add_argument('--input', '-i', 
                          default=None,
                          help='Input h5mu file with ATAC data (optional, uses default path if not provided)')
        parser.add_argument('--output', '-o',
                          default=None,
                          help='Output CSV file for co-accessibility network (optional, auto-named based on mode)')
        parser.add_argument('--metacells', action='store_true',
                          help='Use metacells instead of single cells')
        parser.add_argument('--njobs', '-j', type=int, default=4,
                          help='Number of parallel jobs (default: 4)')
        
        args = parser.parse_args()
        
        params = {
            'input_file': args.input,
            'output_file': args.output,
            'metacells': args.metacells,
            'njobs': args.njobs,
        }
        print("💻 Running standalone")
        return params


def run_circe(input_file=None, output_file=None, metacells=True, njobs=4):
    """
    Main CIRCE analysis function
    
    Parameters:
    -----------
    input_file : str, optional
        Path to input h5mu file. If None, uses default path.
    output_file : str, optional
        Path to output CSV file. If None, auto-generates based on metacells mode.
    metacells : bool
        Whether to use metacells (default: True)
    njobs : int
        Number of parallel jobs (default: 4)
    """
    
    print(f"\n{'='*70}")
    print("CIRCE - Co-accessibility Network Analysis")
    print(f"{'='*70}")
    print(f"METACELLS mode: {metacells}")
    print(f"Parallel jobs: {njobs}")
    
    # Setup paths
    TMPDATA = Path(__file__).resolve().parents[4] / 'smilies/Bio'
    RESULTS = 'TMPResults/10X/'
    IMAGES = RESULTS + '/IMAGES'
    TABLES = RESULTS + '/Tables'
    
    # Create output directories if they don't exist
    Path(RESULTS).mkdir(parents=True, exist_ok=True)
    Path(IMAGES).mkdir(parents=True, exist_ok=True)
    Path(TABLES).mkdir(parents=True, exist_ok=True)
    
    # Determine input file
    if input_file is None:
        print(f"Using default input path from: {TMPDATA}")
        h5_path = TMPDATA / 'single_cell/10X/10X_multiome/10k_PBMC_Multiome_nextgem_Chromium_X_filtered_feature_bc_matrix.h5'
    else:
        h5_path = Path(input_file)
        print(f"Using provided input: {h5_path}")
    
    # Determine output file
    if output_file is None:
        if metacells:
            output_file = "TMPResults/circe_network_metacells.csv"
        else:
            output_file = "TMPResults/circe_network.csv"
    print(f"Output will be saved to: {output_file}")
    
    # Load data
    print("\nLoading data...")
    data = mu.read_10x_h5(h5_path)
    atac = data["atac"]
    atac.var_names = atac.var_names.str.replace('-', '_')
    atac = ci.add_region_infos(atac, sep=(':', '_'))
    
    # Compute co-accessibility network
    print(f"\nComputing co-accessibility network...")
    if metacells:
        print("  Using metacells mode")
        metacells_obj = ci.metacells.compute_metacells(atac)
        ci.compute_atac_network(metacells_obj, njobs=njobs)
        circe_network = ci.extract_atac_links(metacells_obj)
        adata_processed = metacells_obj  # Store for later plotting
    else:
        print("  Using single-cell mode")
        ci.compute_atac_network(atac, njobs=njobs)
        circe_network = ci.extract_atac_links(atac)
        adata_processed = atac  # Store for later plotting
    
    # Rename score column to coaccess
    circe_network = circe_network.rename(columns={"score": "coaccess"})
    
    # Save circe_network
    print(f"\nSaving co-accessibility network to: {output_file}")
    circe_network.to_csv(output_file, index=False)
    
    # Calculate threshold
    threshold = circe_network.coaccess.quantile(0.75)  # Top 5% of connections
    print(f"Co-accessibility threshold (75th percentile): {threshold:.4f}")

    # Plot co-accessibility distribution
    print("\nGenerating plots...")
    fig, ax = plt.subplots(1, figsize=(10, 6))
    circe_network.coaccess.plot.hist(ax=ax, bins=50, label="DNA co-accessibility scores")
    ax.vlines(threshold, 0, ax.get_ylim()[1], colors="green", 
             label="DNA co-accessibility scores - top 5%")
    ax.vlines(0.25, 0, ax.get_ylim()[1], colors="red", 
             label="DNA co-accessibility scores - above 0.25")
    plt.legend()
    plt.xlabel('Co-accessibility Score')
    plt.ylabel('Frequency')
    plt.title('Co-accessibility Score Distribution')
    coaccess_plot = f"{IMAGES}/co-accessibility.png"
    plt.savefig(coaccess_plot, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  Saved co-accessibility plot to: {coaccess_plot}")
    
    if False:
        # Find CCANs (Co-accessible Chromatin Accessibility Networks)
        print("\nFinding CCANs...")
        ccans = ci.find_ccans(circe_network, seed=0)
        ccans_output = output_file.replace('.csv', '_ccans.csv')
        ccans.to_csv(ccans_output, index=False)
        print(f"  Saved CCANs to: {ccans_output}")
        # Plot CCAN example
        print("\nPlotting CCAN example...")
        fig, ax = plt.subplots(1, figsize=(15, 5))
        ci.draw.plot_ccan(
            adata_processed,
            ccan_module=adata_processed.var['CCAN'].value_counts().index[1],
            sep=(':', '_'),
            abs_threshold=0,
            figsize=(15, 5),
            only_positive=False
        )
        
        if metacells:
            ccan_plot = f"{IMAGES}/ccan_metacells.png"
        else:
            ccan_plot = f"{IMAGES}/ccan.png"
        plt.savefig(ccan_plot, dpi=150, bbox_inches='tight')
        plt.close()
        print(f"  Saved CCAN plot to: {ccan_plot}")
        
    print(f"\n{'='*70}")
    print("✓ CIRCE analysis complete!")
    print(f"{'='*70}\n")


if __name__ == '__main__':
    # Get parameters from Snakemake or command line
    params = get_parameters()
    
    # Run analysis
    run_circe(**params)
