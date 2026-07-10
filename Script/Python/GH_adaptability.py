#!/usr/bin/env python3
"""
GH_adaptability.py
Conversion of GH_adaptability.R to Python
Genomic analysis of GeneHancer elements and their associations with genes

This script can be run in two modes:
1. Snakemake mode: Use with `script:` directive in Snakemake rule
2. Standalone mode: Run directly from command line with arguments

Usage (standalone):
    python3 GH_adaptability.py --input circe_network.csv --output analysis_metadata.log
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path
import pickle
import gzip
import os
import argparse
from typing import Tuple, List, Dict
import warnings
import pyranges as pr
from matplotlib_venn import venn2, venn2_circles

warnings.filterwarnings('ignore')

# Define custom color palette
CUSTOM_COLORS = ['#931D39', '#F20152', '#FE4684', '#FE90B5', '#FFB5CE']

# ============================================================================
# ANALYSIS PARAMETERS
# ============================================================================

# Co-accessibility threshold for filtering connections
# Change this value to adjust the minimum co-accessibility required
COACCESS_THRESHOLD = 0


# ============================================================================
# PARAMETER HANDLING (Snakemake + Standalone)
# ============================================================================

def get_parameters():
    """
    Get parameters from either Snakemake or command line arguments.
    
    Returns:
        dict: Parameters including input_file, output_file, and genehancer_path
    """
    try:
        # Snakemake mode - access snakemake object
        params = {
            'input_file': snakemake.input.input_file,
            'output_file': snakemake.output.output_file,
            'genehancer_path': snakemake.params.get('genehancer_path', None),
        }
        print("Running in Snakemake mode")
        return params
    except NameError:
        # Standalone mode - parse command line arguments
        parser = argparse.ArgumentParser(
            description='GH Adaptability Analysis Pipeline'
        )
        parser.add_argument(
            '--input',
            type=str,
            default='TMPResults/circe_network_metacells.csv',
            help='Path to input CIRCE network CSV file (default: TMPResults/circe_network_metacells.csv)'
        )
        parser.add_argument(
            '--output',
            type=str,
            default='TMPResults/analysis_metadata.log',
            help='Path to output metadata log file (default: TMPResults/analysis_metadata.log)'
        )
        parser.add_argument(
            '--genehancer-path',
            type=str,
            default=None,
            help='Path to GeneHancer reference directory (default: auto-detect from script location)'
        )
        
        args = parser.parse_args()
        params = {
            'input_file': args.input,
            'output_file': args.output,
            'genehancer_path': args.genehancer_path,
        }
        print("Running in standalone mode")
        return params


# ============================================================================
# GENOMIC RANGE UTILITIES
# ============================================================================

# Using PyRanges for efficient genomic range operations


def read_gff(filepath: str) -> pd.DataFrame:
    """Read GFF/GTF file with genomic annotations"""
    gff = pd.read_csv(filepath, sep='\t', comment='#', header=None,
                      names=['seqid', 'source', 'type', 'start', 'end', 'score', 'strand', 'frame', 'attributes'])
    parsed_attrs = gff['attributes'].apply(parse_gff_attributes)
    attrs_df = pd.json_normalize(parsed_attrs)
    # Merge parsed attributes back to GFF dataframe
    gff = pd.concat([gff, attrs_df], axis=1)
    return gff


def parse_gff_attributes(attr_str: str) -> Dict[str, str]:
    """Parse GFF/GTF attributes column
    
    Handles both formats:
    - GFF3 format: key=value;key=value
    - GTF format: key "value"; key "value";
    """
    attrs = {}
    if pd.isna(attr_str):
        return attrs
    
    # Split by semicolon and process each attribute
    for item in attr_str.split(';'):
        item = item.strip()
        if not item:
            continue
        
        # GTF format: key "value"
        if '"' in item:
            parts = item.split(None, 1)  # Split on first whitespace
            if len(parts) == 2:
                key = parts[0].strip()
                val = parts[1].strip().strip('"')
                attrs[key] = val
        # GFF3 format: key=value
        elif '=' in item:
            key, val = item.split('=', 1)
            attrs[key.strip()] = val.strip('"').strip()
    
    return attrs


# ============================================================================
# DATA LOADING
# ============================================================================


def load_data(input_file: str = None, genehancer_path: str = None, dataset_name: str = "10X_multiome"):
    """
    Load all required data files
    
    Args:
        input_file: Path to CIRCE network CSV file (if None, uses default path)
        genehancer_path: Path to GeneHancer reference directory (if None, auto-detects)
        dataset_name: Name of the dataset (default: "10X_multiome")
    
    Returns:
        tuple: (conns, gff, GH_element, GH_score, TMPDATA)
    """
    
    # Determine GeneHancer reference path
    if genehancer_path is None:
        # Auto-detect based on script location (legacy behavior)
        TMPDATA = Path(__file__).resolve().parents[4] / 'smilies/Bio'
        print(f"Using auto-detected TMPDATA: {TMPDATA}")
    else:
        # Use provided path
        TMPDATA = Path(genehancer_path)
        print(f"Using configured TMPDATA: {TMPDATA}")
    
    print(f"TMPDATA exists: {os.path.exists(TMPDATA)}")
    
    if not os.path.exists(TMPDATA):
        raise FileNotFoundError(
            f"GeneHancer reference directory not found: {TMPDATA}\n"
            "Please check the path or set GENEHANCER_PATH in config.yaml"
        )
    
    # Use provided input_file or default path
    if input_file is None:
        input_file = Path("TMPResults") / "circe_network_metacells.csv"
    
    print(f"Loading connection data from: {input_file}")
    conns = pd.read_csv(input_file)

    print("Loading GeneHancer data...")
    genehancer_dir = TMPDATA / "Genehancer"
    
    if not genehancer_dir.exists():
        raise FileNotFoundError(
            f"GeneHancer subdirectory not found: {genehancer_dir}\n"
            "Expected structure: {TMPDATA}/Genehancer/"
        )
    
    gff = read_gff(str(genehancer_dir / "GeneHancer_v5.15.gff"))

    GH_element = pd.read_csv(
        str(genehancer_dir / "GeneHancer_AnnotSV_elements_v5.15.txt"),
        sep="\t"
    )
    
    GH_score = pd.read_csv(
        str(genehancer_dir / "GeneHancer_AnnotSV_gene_association_scores_v5.15.txt"),
        sep="\t"
    )
    
    return conns, gff, GH_element, GH_score, TMPDATA


# ============================================================================
# DATA VALIDATION AND QC
# ============================================================================

def create_log_file(log_filepath: str) -> None:
    """Create a log file object for writing metadata"""
    Path(log_filepath).parent.mkdir(parents=True, exist_ok=True)
    return open(log_filepath, 'w')


def write_to_log(log_file, message: str, print_console: bool = True) -> None:
    """Write message to log file and optionally to console"""
    log_file.write(message + '\n')
    if print_console:
        print(message)


def write_debug_log(log_file, message: str, df: pd.DataFrame = None) -> None:
    """Write debug messages and dataframe heads to debug log file"""
    log_file.write(message + '\n')
    if df is not None:
        log_file.write(df.head().to_string())
        log_file.write('\n\n')


def analyze_element_positions(conns: pd.DataFrame, gff: pd.DataFrame, GH_element: pd.DataFrame,
                              images_dir=None, output_folder=None):
    """Analyze positions of genomic elements

    Considers bidirectional relationships: peaks can be either enhancers or promoters
    in either Peak1 or Peak2 columns
    """
    if images_dir is None:
        images_dir = Path("TMPResults/IMAGES")
    images_dir = Path(images_dir)
    images_dir.mkdir(parents=True, exist_ok=True)
    
    print("\n=== PART 1: Element Position Analysis ===")
    
    # Create position identifiers for elements
    elements_coordinates = gff[['seqid', 'start', 'end', 'genehancer_id', 'connected_gene']].copy()
    elements_coordinates['position'] = (
        elements_coordinates['seqid'].astype(str) + '_' +
        elements_coordinates['start'].astype(str) + '_' +
        elements_coordinates['end'].astype(str)
    )
    
    # Combine all peaks from both Peak1 and Peak2 columns
    all_peaks = pd.concat([
        conns[['Peak1']].rename(columns={'Peak1': 'Peak'}),
        conns[['Peak2']].rename(columns={'Peak2': 'Peak'})
    ]).drop_duplicates().reset_index(drop=True)
    
    # Parse all peaks - split by both _ and :
    all_peaks[['Chromosome', 'Start', 'End']] = all_peaks['Peak'].str.split(r'[_:]', n=2, expand=True)
    all_peaks['Start'] = pd.to_numeric(all_peaks['Start'])
    all_peaks['End'] = pd.to_numeric(all_peaks['End'])


    
    print(f"\nParsed peaks (first few):")
    print(all_peaks.head())
    
    # Create PyRanges object for all peaks
    all_peaks_ranges = pr.PyRanges(all_peaks[['Chromosome', 'Start', 'End', 'Peak']])
    
    # Prepare GFF as PyRanges
    gff_pr = gff[['seqid', 'start', 'end', 'genehancer_id']].copy()
    gff_pr = gff_pr.rename(columns={'seqid': 'Chromosome', 'end': 'End', 'start': 'Start'})
    GH_ranges = pr.PyRanges(gff_pr)
    
    # Find overlaps between all peaks and GeneHancer elements
    overlap_peaks_gh = all_peaks_ranges.join(GH_ranges)
    
    # Extract overlaps information
    overlaps_df = overlap_peaks_gh.as_df()[['Peak', 'genehancer_id']].copy()
    overlaps_df.columns = ['peak', 'GH']
    overlaps_df = overlaps_df.drop_duplicates().reset_index(drop=True)

    # Save full many-to-many peak→GH mapping for downstream activity analysis
    if output_folder is not None:
        assoc_dir = Path(output_folder) / "associations"
        assoc_dir.mkdir(parents=True, exist_ok=True)
        overlaps_df.to_csv(assoc_dir / "peak_gh_mapping.csv", index=False)

    # Get unique peaks with GH overlaps (one GH per peak, keeping first occurrence)
    peak_GH_df = overlaps_df.drop_duplicates(subset=['peak'], keep='first').reset_index(drop=True)
    
    # Count elements per GH
    element_counts_df = overlaps_df.groupby('GH').size().reset_index(name='count')
    
    # Plot
    plt.figure(figsize=(10, 6))
    plt.hist(element_counts_df['count'], bins=30, density=True, alpha=0.7, 
             color=CUSTOM_COLORS[0], edgecolor=CUSTOM_COLORS[1], linewidth=1.5)
    plt.xlabel('Count', fontsize=12, fontweight='bold')
    plt.ylabel('Density', fontsize=12, fontweight='bold')
    plt.title('Distribution of Element Counts per GH', fontsize=14, fontweight='bold')
    plt.tight_layout()
    plt.savefig(str(images_dir / 'element_counts_distribution.png'), dpi=300)
    plt.close()
    
    print(f"\nFound {len(overlaps_df)} total peak-GH overlaps")
    print(f"Unique peaks with GH: {len(peak_GH_df)}")
    print(f"Unique GeneHancer elements hit: {overlaps_df['GH'].nunique()}")
    
    # Return peak_GH_df instead of enh_GH_df for downstream analysis
    return peak_GH_df, element_counts_df, all_peaks_ranges, all_peaks_ranges, GH_ranges


# ============================================================================
# PART 2: TSS AND GENE ANNOTATION ANALYSIS
# ============================================================================

def analyze_gene_tss(gff: pd.DataFrame, GH_element: pd.DataFrame, GH_score: pd.DataFrame,
                     peak_prom_ranges: pr.PyRanges, GH_ranges: pr.PyRanges,
                     TMPDATA: Path, output_folder=None):
    """Analyze TSS (Transcription Start Sites) and gene associations"""
    
    print("\n=== PART 2: TSS and Gene Annotation Analysis ===")
    
    # Load RefSeq annotations
    print("Loading RefSeq annotations...")
    try:
        refseq_anno = read_gff(str(TMPDATA / "genome_reference" / "hg38" / "GCF_000001405.39_GRCh38.p13_genomic.gtf.gz"))
    except:
        print("Warning: Could not load RefSeq annotation file. Skipping TSS analysis.")


    chr2acc = pd.read_csv(str(TMPDATA / "genome_reference" / "hg38" / "chr2acc.txt"), sep="\t")

    # Filter for genes
    refseq_gene_anno = refseq_anno[refseq_anno['type'] == 'gene'].copy()
    
    # Map accession to chromosome
    acc_to_chr = dict(zip(chr2acc['Accession.version'], chr2acc['#Chromosome']))
    refseq_gene_anno['seqid_mapped'] = refseq_gene_anno['seqid'].map(acc_to_chr)
    refseq_gene_anno['seqid_mapped'] = 'chr' + refseq_gene_anno['seqid_mapped'].astype(str)
    
    # Filter genes present in GH_score
    if 'gene_id' in refseq_gene_anno.columns:
        refseq_gene_anno = refseq_gene_anno[refseq_gene_anno['gene_id'].isin(GH_score['symbol'])]
    
    # Create TSS (Transcription Start Site) - single position at gene start
    gene_df = refseq_gene_anno[['seqid_mapped', 'start', 'end', 'gene_id', 'strand']].copy()
    gene_df = gene_df.rename(columns={'seqid_mapped': 'Chromosome', 'end': 'End', 'start': 'Start'})
    gene_ranges = pr.PyRanges(gene_df)
    
    # Create TSS ranges (single point at gene start/end depending on strand)
    tss_df = gene_df.copy()
    # For forward strand (+): TSS at start, for reverse strand (-): TSS at end
    tss_df.loc[tss_df['strand'] == '+', 'End'] = tss_df.loc[tss_df['strand'] == '+', 'Start'] + 1
    tss_df.loc[tss_df['strand'] == '-', 'Start'] = tss_df.loc[tss_df['strand'] == '-', 'End'] - 1
    TSS_ranges = pr.PyRanges(tss_df)
    
    # Enlarged promoter regions accounting for strand
    # Forward strand (+): 2kb upstream (negative direction), 1bp downstream
    # Reverse strand (-): 2kb downstream (positive direction), 1bp upstream
    tss_enlarged_df = gene_df.copy()
    
    # Forward strand: extend upstream (left) by 2kb
    forward_mask = tss_enlarged_df['strand'] == '+'
    tss_enlarged_df.loc[forward_mask, 'Start'] = np.maximum(1, tss_enlarged_df.loc[forward_mask, 'Start'] - 2000)
    tss_enlarged_df.loc[forward_mask, 'End'] = tss_enlarged_df.loc[forward_mask, 'End'] + 1
    
    # Reverse strand: extend downstream (right) by 2kb
    reverse_mask = tss_enlarged_df['strand'] == '-'
    tss_enlarged_df.loc[reverse_mask, 'End'] = tss_enlarged_df.loc[reverse_mask, 'End'] + 2000
    tss_enlarged_df.loc[reverse_mask, 'Start'] = tss_enlarged_df.loc[reverse_mask, 'Start'] - 1
    
    TSS_enlarged_ranges = pr.PyRanges(tss_enlarged_df)
    
    # Find overlaps with peaks using PyRanges
    gene_tss_overlap = TSS_enlarged_ranges.join(peak_prom_ranges)
    
    # Extract overlap information
    # The peak_prom_ranges has 'Peak' column from the original all_peaks_ranges
    gene_tss_df = gene_tss_overlap.as_df()[['gene_id', 'Peak']].copy()
    gene_tss_df.columns = ['Gene', 'prom_peaks']

    # Save full many-to-many gene→peak mapping before deduplication
    if output_folder is not None:
        assoc_dir = Path(output_folder) / "associations"
        assoc_dir.mkdir(parents=True, exist_ok=True)
        gene_tss_df.drop_duplicates().reset_index(drop=True).to_csv(
            assoc_dir / "peak_tss_mapping.csv", index=False
        )

    gene_tss_df = gene_tss_df.drop_duplicates(subset=['prom_peaks']).reset_index(drop=True)
    
    # Metadata for Part 2
    metadata_part2 = {
        'total_genes_in_annotation': len(refseq_gene_anno),
        'genes_on_forward_strand': (refseq_gene_anno['strand'] == '+').sum(),
        'genes_on_reverse_strand': (refseq_gene_anno['strand'] == '-').sum(),
        'chromosomes_with_genes': refseq_gene_anno['seqid_mapped'].nunique(),
        'unique_chromosomes': sorted(refseq_gene_anno['seqid_mapped'].unique()),
        'gene_peak_associations': len(gene_tss_df),
        'unique_genes_with_peaks': gene_tss_df['Gene'].nunique(),
        'unique_peaks_linked_to_genes': gene_tss_df['prom_peaks'].nunique(),
    }
    
    print("\n--- PART 2 METADATA ---")
    print(f"Total genes in annotation: {metadata_part2['total_genes_in_annotation']}")
    print(f"Genes on forward strand (+): {metadata_part2['genes_on_forward_strand']}")
    print(f"Genes on reverse strand (-): {metadata_part2['genes_on_reverse_strand']}")
    print(f"Unique chromosomes with genes: {metadata_part2['chromosomes_with_genes']}")
    print(f"Gene-peak associations found: {metadata_part2['gene_peak_associations']}")
    print(f"Unique genes with peaks: {metadata_part2['unique_genes_with_peaks']}")
    print(f"Unique peaks linked to genes: {metadata_part2['unique_peaks_linked_to_genes']}")
    
    return gene_tss_df, refseq_gene_anno, TSS_ranges, metadata_part2


# ============================================================================
# PART 3: CONSERVED ASSOCIATIONS ANALYSIS
# ============================================================================

def analyze_conserved_associations(conns: pd.DataFrame, GH_score: pd.DataFrame,
                                    peak_GH_df: pd.DataFrame, gene_tss_df: pd.DataFrame,
                                    peak_gh_list: list = None,
                                    debug_log=None, output_folder: str = "TMPResults/10X_multiome/"):
    """Analyze cross-supported associations between peaks, genes, and GeneHancer elements"""

    print("\n=== PART 3: Cross-Supported Associations Analysis ===")
    # Filter co-accessibility using threshold
    conns_filt = conns[conns['coaccess'] > COACCESS_THRESHOLD].copy()
    if debug_log:
        write_debug_log(debug_log, f"=== PART 3 DEBUG: Filtered connections (coaccess > {COACCESS_THRESHOLD}) ===", conns_filt)
    
    # Translate peaks to genes and GH elements
    conns_translated = conns_filt.copy()
    
    # Merge Peak1 with GH information (bidirectional: Peak1 could have GH)
    peak_gh_peak1 = peak_GH_df.rename(columns={'peak': 'Peak1_id', 'GH': 'GH_from_peak1'})
    conns_translated = conns_translated.merge(
        peak_gh_peak1,
        left_on='Peak1', right_on='Peak1_id', how='left'
    )
    if debug_log:
        write_debug_log(debug_log, "--- After merging Peak1 with GH information ---", conns_translated)
    
    # Merge Peak2 with GH information (bidirectional: Peak2 could have GH)
    peak_gh_peak2 = peak_GH_df.rename(columns={'peak': 'Peak2_id', 'GH': 'GH_from_peak2'})
    conns_translated = conns_translated.merge(
        peak_gh_peak2,
        left_on='Peak2', right_on='Peak2_id', how='left'
    )
    if debug_log:
        write_debug_log(debug_log, "--- After merging Peak2 with GH information ---", conns_translated)
    
    # For each connection, get GH from either Peak1 or Peak2 (Peak1 takes precedence)
    conns_translated['GH'] = conns_translated['GH_from_peak1'].fillna(conns_translated['GH_from_peak2'])
    if debug_log:
        write_debug_log(debug_log, "--- After combining GH from Peak1 and Peak2 ---", conns_translated)
    
    # Merge Peak1 with gene information (bidirectional: Peak1 could have gene)
    gene_tss_peak1 = gene_tss_df.rename(columns={'prom_peaks': 'Peak1_id', 'Gene': 'Gene_from_peak1'})
    conns_translated = conns_translated.merge(
        gene_tss_peak1,
        left_on='Peak1', right_on='Peak1_id', how='left'
    )
    if debug_log:
        write_debug_log(debug_log, "--- After merging Peak1 with gene information ---", conns_translated)
    
    # Merge Peak2 with gene information (bidirectional: Peak2 could have gene)
    gene_tss_peak2 = gene_tss_df.rename(columns={'prom_peaks': 'Peak2_id', 'Gene': 'Gene_from_peak2'})
    conns_translated = conns_translated.merge(
        gene_tss_peak2,
        left_on='Peak2', right_on='Peak2_id', how='left'
    )
    if debug_log:
        write_debug_log(debug_log, "--- After merging Peak2 with gene information ---", conns_translated)
    
    # For each connection, get Gene from either Peak1 or Peak2 (Peak1 takes precedence)
    conns_translated['Gene'] = conns_translated['Gene_from_peak1'].fillna(conns_translated['Gene_from_peak2'])
    
    # Clean up temporary columns
    conns_translated = conns_translated.drop(columns=['Peak1_id', 'Peak2_id', 'GH_from_peak1', 'GH_from_peak2', 
                                                       'Gene_from_peak1', 'Gene_from_peak2'], errors='ignore')
    if debug_log:
        write_debug_log(debug_log, "--- After cleanup of temporary columns ---", conns_translated)
    
    # Create association IDs for ALL connections (before filtering out NaN)
    # This allows us to compare total connections with GH reference
    conns_translated['association'] = conns_translated['GH'].astype(str) + '_' + conns_translated['Gene'].astype(str)
    
    # Store all associations before filtering (for Venn diagram)
    all_conns_associations = conns_translated.dropna(subset=['association']).copy()
    
    # Remove rows without both Gene and GH for the main analysis
    conns_translated = conns_translated.dropna(subset=['Gene', 'GH'])
    if debug_log:
        write_debug_log(debug_log, "--- After dropping rows without Gene and GH ---", conns_translated)
    
    if debug_log:
        write_debug_log(debug_log, "--- After creating unique conns identifier ---", conns_translated)

    # Create GH_score associations
    GH_score['association'] = GH_score['GHid'].astype(str) + '_' + GH_score['symbol'].astype(str)
    
    if debug_log:
        write_debug_log(debug_log, "--- After creating unique conns identifier ---", conns_translated)
        write_debug_log(debug_log, "--- GH_score identifier ---", GH_score)
    # Find cross-supported associations
    conserved_associations = conns_translated[conns_translated['association'].isin(GH_score['association'])].copy()

    if debug_log:
        write_debug_log(debug_log, "--- After finding cross-supported associations ---", conserved_associations)

    unique_conserved_associations = GH_score[GH_score['association'].isin(conns_translated['association'])].copy()
    if debug_log:
        write_debug_log(debug_log, "--- Unique conserved associations ---", unique_conserved_associations)

    # Calculate information per association
    information_per_association = conserved_associations.groupby('association').agg({
        'coaccess': 'mean'
    }).reset_index()

    information_per_association.rename(columns={'coaccess': 'mean_coaccess'}, inplace=True)
    if debug_log:
        write_debug_log(debug_log, "--- Information per association ---", information_per_association)
       
    # Merge with GH_score information
    information_per_association = information_per_association.merge(
        unique_conserved_associations[['association', 'GHid', 'symbol', 'is_elite','combined_score']],
        on='association', how='left'
    )
    if debug_log:
        write_debug_log(debug_log, "--- After merging with GH_score information ---", information_per_association)
    
    # Save results
    Path(output_folder).mkdir(parents=True, exist_ok=True)
    Path(output_folder + "associations/").mkdir(parents=True, exist_ok=True)
    
    conserved_associations.to_csv(output_folder + "associations/conserved_associations.csv", index=False)
    unique_conserved_associations.to_csv(output_folder + "associations/unique_conserved_associations.csv", index=False)
    information_per_association.to_csv(output_folder + "associations/information_per_association.csv", index=False)
    
    print(f"Found {len(conserved_associations)} cross-supported associations")
    print(f"Unique genes involved: {unique_conserved_associations['symbol'].nunique()}")
    
    # Plot distributions
    fig, axes = plt.subplots(1, 2, figsize=(14, 5))
    
    # Distribution of mean co-accessibility of aggregated mean co-accessibility per association
    axes[0].hist(information_per_association['mean_coaccess'], bins=30, alpha=0.7, 
                 color=CUSTOM_COLORS[2], edgecolor=CUSTOM_COLORS[1], linewidth=1.5)
    axes[0].set_xlabel('Mean Co-accessibility', fontsize=12, fontweight='bold')
    axes[0].set_ylabel('Frequency', fontsize=12, fontweight='bold')
    axes[0].set_title('Distribution of Mean Co-accessibility per Association', fontsize=13, fontweight='bold')
    
    # Distribution of co-accessibility across all connections
    axes[1].hist(conserved_associations['coaccess'], bins=30, alpha=0.7, 
                 color=CUSTOM_COLORS[3], edgecolor=CUSTOM_COLORS[1], linewidth=1.5)
    axes[1].set_xlabel('Co-accessibility', fontsize=12, fontweight='bold')
    axes[1].set_ylabel('Frequency', fontsize=12, fontweight='bold')
    axes[1].set_title('Distribution of cross-supported Co-accessibility', fontsize=13, fontweight='bold')
    
    plt.tight_layout()
    images_dir = Path(output_folder) / "IMAGES"
    images_dir.mkdir(parents=True, exist_ok=True)
    plt.savefig(str(images_dir / 'conserved_associations_distribution.png'), dpi=300)
    plt.close()
    
    # Create Venn diagram showing overlap between TRANSLATED connections and GH_score associations
    fig, ax = plt.subplots(figsize=(10, 8))
    
    # Get unique associations from TRANSLATED connections (those with both Gene and GH)
    translated_associations = set(conns_translated['association'].unique())
    gh_score_associations = set(GH_score['association'].unique())
    
    # Calculate set sizes for Venn diagram
    only_translated = len(translated_associations - gh_score_associations)
    only_gh = len(gh_score_associations - translated_associations)
    intersection = len(translated_associations & gh_score_associations)  # This is the conserved associations count
    
    # Create Venn diagram
    venn = venn2(subsets=(only_translated, only_gh, intersection), 
                 set_labels=('Unique Translated\nConnections', 'GH Reference\nDatabase'),
                 ax=ax)
    
    # Customize colors using custom palette
    if venn.get_patch_by_id('10'):
        venn.get_patch_by_id('10').set_color(CUSTOM_COLORS[3])  # Connections only - light pink
        venn.get_patch_by_id('10').set_alpha(0.7)
    if venn.get_patch_by_id('01'):
        venn.get_patch_by_id('01').set_color(CUSTOM_COLORS[1])  # GH Reference only - red
        venn.get_patch_by_id('01').set_alpha(0.7)
    if venn.get_patch_by_id('11'):
        venn.get_patch_by_id('11').set_color(CUSTOM_COLORS[0])  # Intersection - dark red
        venn.get_patch_by_id('11').set_alpha(0.7)
    
    # Add circles for better visualization
    venn2_circles(subsets=(only_translated, only_gh, intersection), ax=ax, linewidth=2)
    
    # Customize set label font sizes (the circle names)
    for text in venn.set_labels:
        if text:
            text.set_fontsize(13)
            text.set_fontweight('bold')
    
    # Customize subset label font sizes and positioning for better visibility
    for text in venn.subset_labels:
        if text:
            text.set_fontsize(14)  # Increased from 13 to 14 for better visibility
            text.set_fontweight('bold')
    
    # Adjust position of left circle number (only_translated) for better visibility
    if venn.get_label_by_id('10'):
        label = venn.get_label_by_id('10')
        x, y = label.get_position()
        # Move more to the left and slightly up for better spacing
        label.set_position((x - 0.08, y + 0.02))
    
    # Add title
    ax.set_title('Association Overlap: Unique Translated Connections vs GH Reference Database', 
                 fontsize=16, fontweight='bold', pad=20)
    
    # Add summary text
    total_gh = len(gh_score_associations)
    overlap_pct_translated = (intersection / len(translated_associations) * 100) if len(translated_associations) > 0 else 0
    overlap_pct_gh = (intersection / total_gh * 100) if total_gh > 0 else 0
    
    summary_text = f'Unique Translated Connections: {len(translated_associations):,}\n'
    summary_text += f'GH Reference: {total_gh:,}\n\n'
    summary_text += f'Cross-Supported (Overlap):\n'
    summary_text += f'  • {intersection:,} unique associations\n'
    summary_text += f'  • {overlap_pct_translated:.1f}% of Translated\n'
    summary_text += f'  • {overlap_pct_gh:.1f}% of GH Reference'
    
    ax.text(0.02, 0.02, summary_text, transform=ax.transAxes,
            fontsize=11, verticalalignment='bottom',
            bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.8, pad=1))
    
    plt.tight_layout()
    plt.savefig(str(images_dir / 'association_intersection.png'), dpi=300, bbox_inches='tight')
    plt.close()
    
    print(f"\nVenn Diagram (Translated Connections vs GH Reference):")
    print(f"  Translated-only associations: {only_translated:,}")
    print(f"  GH reference-only associations: {only_gh:,}")
    print(f"  Cross-supported (intersection): {intersection:,}")
    print(f"  Overlap rate (of translated): {overlap_pct_translated:.1f}%")
    print(f"  Overlap rate (of GH reference): {overlap_pct_gh:.1f}%")
    
    # Get unique GH elements from translated connections (needed for cascade plots)
    translated_gh_list = sorted(conns_translated['GH'].unique())
    
    # Create comprehensive filtering cascade visualization with THREE subplots
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(24, 8))
    
    # Calculate all connection counts
    total_original_conns = len(conns)
    total_nonzero_conns = len(conns_filt)
    total_translated_conns = len(conns_translated)
    total_conserved_conns = len(conserved_associations)
    total_unique_conserved = len(information_per_association)
    
    # LEFT PLOT: Cascading bar chart showing filtering progression
    categories = ['Original\nConnections', 
                  'Co-accessibility\n> 0', 
                  'Translated\n(Gene+GH)', 
                  'Cross-Supported\nAssociations',
                  'Unique\nCross-Supported']
    counts = [total_original_conns, total_nonzero_conns, total_translated_conns, 
              total_conserved_conns, total_unique_conserved]
    colors = CUSTOM_COLORS[::-1]  # Reverse color palette: light to dark pink
    
    bars1 = ax1.bar(categories, counts, color=colors, alpha=0.7, edgecolor='black', linewidth=2)
    
    # Add value labels on bars
    for i, (bar, count) in enumerate(zip(bars1, counts)):
        height = bar.get_height()
        percentage = (count / total_original_conns * 100) if total_original_conns > 0 else 0
        ax1.text(bar.get_x() + bar.get_width()/2., height,
                f'{count:,}\n({percentage:.1f}%)',
                ha='center', va='bottom', fontweight='bold', fontsize=18)
        
        # Add retention percentage arrows between bars (except for last bar)
        if i < len(bars1) - 1:
            retention = (counts[i+1] / counts[i] * 100) if counts[i] > 0 else 0
            ax1.annotate('', xy=(i+1, counts[i+1]/2), xytext=(i, counts[i]/2),
                        arrowprops=dict(arrowstyle='->', lw=3, color='gray', alpha=0.6))
            ax1.text((i + i+1)/2, max(counts[i], counts[i+1])/2, 
                    f'{retention:.1f}%\nretained',
                    ha='center', va='center', fontsize=14, 
                    bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))
    
    ax1.set_ylabel('Number of Connections', fontsize=20, fontweight='bold')
    ax1.set_title('Co-accessibility Connections Filtering Cascade', fontsize=22, fontweight='bold', pad=15)
    ax1.grid(axis='y', alpha=0.3, linestyle='--')
    ax1.set_axisbelow(True)
    ax1.tick_params(axis='x', labelsize=16, rotation=15)  # Rotate x-axis labels
    ax1.tick_params(axis='y', labelsize=13)  # Keep y-axis labels same
    
    # Adjust y-axis limits to prevent label overlap at the top
    ax1.set_ylim(0, max(counts) * 1.1)
    
    # Format y-axis with compact notation (K for thousands, M for millions)
    def format_compact(x, p):
        if x >= 1000000:
            return f'{x/1000000:.1f}M'
        elif x >= 1000:
            return f'{x/1000:.0f}K'
        else:
            return f'{int(x)}'
    ax1.yaxis.set_major_formatter(plt.FuncFormatter(format_compact))
    
    # MIDDLE PLOT: Associations filtering cascade
    # Calculate association counts at each stage
    total_associations_reference = len(GH_score['association'].unique())
    
    # Associations where GH overlaps a peak (from peak_GH_df)
    gh_with_peaks = set(peak_gh_list) if peak_gh_list is not None else set(peak_GH_df['GH'].unique())
    associations_with_gh_peaks = GH_score[GH_score['GHid'].isin(gh_with_peaks)]['association'].nunique()
    
    # Cross-supported associations (intersection between translated and reference)
    total_associations_conserved = len(unique_conserved_associations['association'].unique())
    
    categories_assoc = ['Total Associations\n(GH Reference)', 
                        'Associations with\nGH from Peaks', 
                        'Cross-Supported\nAssociations']
    counts_assoc = [total_associations_reference, associations_with_gh_peaks, 
                    total_associations_conserved]
    colors_assoc = [CUSTOM_COLORS[4], CUSTOM_COLORS[2], CUSTOM_COLORS[0]]  # Use custom palette
    
    bars2 = ax2.bar(categories_assoc, counts_assoc, color=colors_assoc, alpha=0.7, edgecolor='black', linewidth=2)
    
    # Add value labels on bars
    for i, (bar, count) in enumerate(zip(bars2, counts_assoc)):
        height = bar.get_height()
        percentage = (count / total_associations_reference * 100) if total_associations_reference > 0 else 0
        ax2.text(bar.get_x() + bar.get_width()/2., height,
                f'{count:,}\n({percentage:.1f}%)',
                ha='center', va='bottom', fontweight='bold', fontsize=18)
        
        # Add retention percentage arrows between bars
        if i > 0 and i < len(bars2):
            retention = (counts_assoc[i] / counts_assoc[i-1] * 100) if counts_assoc[i-1] > 0 else 0
            ax2.annotate('', xy=(i, counts_assoc[i]/2), xytext=(i-1, counts_assoc[i-1]/2),
                        arrowprops=dict(arrowstyle='->', lw=3, color='gray', alpha=0.6))
            ax2.text((i + i-1)/2, max(counts_assoc[i], counts_assoc[i-1])/2, 
                    f'{retention:.1f}%\nretained',
                    ha='center', va='center', fontsize=14, 
                    bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))
    
    ax2.set_ylabel('Number of Associations (Gene-GH pairs)', fontsize=20, fontweight='bold')
    ax2.set_title('GeneHancer Associations Filtering Cascade', fontsize=22, fontweight='bold', pad=15)
    ax2.grid(axis='y', alpha=0.3, linestyle='--')
    ax2.set_axisbelow(True)
    ax2.tick_params(axis='x', labelsize=16, rotation=15)  # Rotate x-axis labels
    ax2.tick_params(axis='y', labelsize=13)  # Keep y-axis labels same
    
    # Adjust y-axis limits to prevent label overlap at the top
    ax2.set_ylim(0, max(counts_assoc) * 1.1)
    
    # Format y-axis with compact notation (K for thousands, M for millions)
    ax2.yaxis.set_major_formatter(plt.FuncFormatter(format_compact))
    
    # RIGHT PLOT: GH Elements filtering cascade
    # Calculate GH element counts at each stage
    total_gh_in_reference = len(GH_score['GHid'].unique())
    total_gh_from_peaks = len(peak_gh_list) if peak_gh_list is not None else peak_GH_df['GH'].nunique()
    total_gh_in_translated = len(translated_gh_list)
    total_gh_conserved = len(unique_conserved_associations['GHid'].unique())
    
    categories_gh = ['Total GH\nReference', 
                     'GH from\nPeaks', 
                     'GH in Translated\nConnections', 
                     'Cross-Supported\nGH Elements']
    counts_gh = [total_gh_in_reference, total_gh_from_peaks, total_gh_in_translated, total_gh_conserved]
    colors_gh = [CUSTOM_COLORS[4], CUSTOM_COLORS[3], CUSTOM_COLORS[2], CUSTOM_COLORS[0]]  # Use custom palette
    
    bars3 = ax3.bar(categories_gh, counts_gh, color=colors_gh, alpha=0.7, edgecolor='black', linewidth=2)
    
    # Add value labels on bars
    for i, (bar, count) in enumerate(zip(bars3, counts_gh)):
        height = bar.get_height()
        ax3.text(bar.get_x() + bar.get_width()/2., height,
                f'{count:,}',
                ha='center', va='bottom', fontweight='bold', fontsize=18)
        
        # Add retention percentage arrows between ALL bars (including first arrow)
        if i > 0 and i < len(bars3):
            retention = (counts_gh[i] / counts_gh[i-1] * 100) if counts_gh[i-1] > 0 else 0
            ax3.annotate('', xy=(i, counts_gh[i]/2), xytext=(i-1, counts_gh[i-1]/2),
                        arrowprops=dict(arrowstyle='->', lw=3, color='gray', alpha=0.6))
            ax3.text((i + i-1)/2, max(counts_gh[i], counts_gh[i-1])/2, 
                    f'{retention:.1f}%\nretained',
                    ha='center', va='center', fontsize=14, 
                    bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))
    
    ax3.set_ylabel('Number of GH Elements', fontsize=20, fontweight='bold')
    ax3.set_title('GH Elements Filtering Cascade', fontsize=22, fontweight='bold', pad=15)
    ax3.grid(axis='y', alpha=0.3, linestyle='--')
    ax3.set_axisbelow(True)
    ax3.tick_params(axis='x', labelsize=16, rotation=15)  # Rotate x-axis labels
    ax3.tick_params(axis='y', labelsize=13)  # Keep y-axis labels same
    
    # Format y-axis with compact notation (K for thousands, M for millions)
    ax3.yaxis.set_major_formatter(plt.FuncFormatter(format_compact))
    
    plt.tight_layout()
    plt.savefig(str(images_dir / 'connection_filtering_overview.png'), dpi=300, bbox_inches='tight')
    plt.close()
    
    print(f"\nConnection Filtering Summary:")
    print(f"  1. Original connections: {total_original_conns:,}")
    print(f"  2. Co-accessibility > 0: {total_nonzero_conns:,} ({total_nonzero_conns/total_original_conns*100:.1f}%)")
    print(f"  3. Translated (Gene+GH): {total_translated_conns:,} ({total_translated_conns/total_original_conns*100:.1f}%)")
    print(f"  4. Cross-supported associations: {total_conserved_conns:,} ({total_conserved_conns/total_original_conns*100:.1f}%)")
    print(f"  5. Unique cross-supported: {total_unique_conserved:,} ({total_unique_conserved/total_original_conns*100:.1f}%)")
    print(f"\nVenn Diagram Analysis (Translated vs GH Reference):")
    print(f"  Translated-only associations: {only_translated:,}")
    print(f"  GH reference-only associations: {only_gh:,}")
    print(f"  Cross-supported (intersection): {intersection:,}")
    print(f"  Overlap rate (of translated): {overlap_pct_translated:.1f}%")
    print(f"  Overlap rate (of GH reference): {overlap_pct_gh:.1f}%")
    
    # Calculate GH element counts for printing summary (using already defined variables)
    total_gh_in_reference = len(GH_score['GHid'].unique())
    total_gh_from_peaks = len(peak_gh_list) if peak_gh_list is not None else peak_GH_df['GH'].nunique()
    total_gh_in_translated = len(translated_gh_list)
    total_gh_conserved = len(unique_conserved_associations['GHid'].unique())
    
    print(f"\nGH Elements Filtering Summary:")
    print(f"  1. Total GH in reference: {total_gh_in_reference:,}")
    print(f"  2. GH from peaks: {total_gh_from_peaks:,}")
    print(f"  3. GH in translated connections: {total_gh_in_translated:,}")
    print(f"  4. Cross-supported GH elements: {total_gh_conserved:,}")
    print(f"  Coverage of reference database: {(total_gh_conserved/total_gh_in_reference*100):.1f}%")
    
    # Print associations filtering summary (now included in combined plot)
    total_associations_reference = len(GH_score['association'].unique())
    gh_with_peaks = set(peak_gh_list) if peak_gh_list is not None else set(peak_GH_df['GH'].unique())
    associations_with_gh_peaks = GH_score[GH_score['GHid'].isin(gh_with_peaks)]['association'].nunique()
    total_associations_conserved = len(unique_conserved_associations['association'].unique())
    
    print(f"\nAssociations Filtering Summary:")
    print(f"  1. Total associations in reference: {total_associations_reference:,}")
    print(f"  2. Associations with GH from peaks: {associations_with_gh_peaks:,} ({associations_with_gh_peaks/total_associations_reference*100:.1f}%)")
    print(f"  3. Cross-supported associations: {total_associations_conserved:,} ({total_associations_conserved/total_associations_reference*100:.1f}%)")
    
    return conserved_associations, unique_conserved_associations, information_per_association, conns_translated, translated_gh_list


# ============================================================================
# MAIN EXECUTION
# ============================================================================

def main(input_file: str = None, output_file: str = None, genehancer_path: str = None):
    """
    Main analysis pipeline
    
    Args:
        input_file: Path to CIRCE network CSV file
        output_file: Path to output metadata log file
        genehancer_path: Path to GeneHancer reference directory
    """
    
    print("=" * 70)
    print("GH_adaptability: Genomic Analysis Pipeline")
    print("=" * 70)
    
    # Set default output file if not provided
    if output_file is None:
        output_file = "TMPResults/analysis_metadata.log"
    
    # Derive dataset-specific output directory from output_file
    output_dir = Path(output_file).parent
    images_dir = output_dir / "IMAGES"
    images_dir.mkdir(parents=True, exist_ok=True)

    # Load data
    conns, gff, GH_element, GH_score, TMPDATA = load_data(
        input_file=input_file,
        genehancer_path=genehancer_path
    )
    print(GH_score[GH_score['is_elite'] == 0].head())
    # Example: Select rows where Peak1 equals a specific value
    # Validate peak couples
    #validation_report = check_peak_couples(conns)

    # Part 1: Element position analysis
    peak_GH_df, element_counts_df, peak_enh_ranges, peak_prom_ranges, GH_ranges = \
        analyze_element_positions(conns, gff, GH_element, images_dir=images_dir,
                                  output_folder=str(output_dir))

    # Get unique GH elements that overlap with peaks (from Part 1)
    peak_gh_list = sorted(peak_GH_df['GH'].unique())

    # Part 2: TSS analysis
    result = analyze_gene_tss(gff, GH_element, GH_score, peak_prom_ranges, GH_ranges, TMPDATA,
                              output_folder=str(output_dir))
    
    if result[0] is not None:
        gene_tss_df, refseq_gene_anno, TSS_ranges, metadata_part2 = result

        # Save genes with accessible TSS (used by cross-dataset analysis)
        assoc_dir = output_dir / "associations"
        assoc_dir.mkdir(parents=True, exist_ok=True)
        gene_tss_df[['Gene']].drop_duplicates().to_csv(
            assoc_dir / "genes_with_accessible_tss.csv", index=False
        )

        # Create debug log file (use same directory as output_file)
        debug_log_filepath = output_dir / "analysis_debug.log"
        debug_log = create_log_file(str(debug_log_filepath))

        # Part 3: Cross-supported associations
        conserved_associations, unique_conserved_associations, information_per_association, conns_translated, translated_gh_list = \
            analyze_conserved_associations(conns, GH_score, peak_GH_df, gene_tss_df, peak_gh_list, debug_log,
                                           output_folder=str(output_dir) + "/")
        
        # Create log file
        log_filepath = output_file
        log_file = create_log_file(log_filepath)
        
        # Compile comprehensive metadata
        write_to_log(log_file, "\n" + "=" * 70)
        write_to_log(log_file, "COMPREHENSIVE ANALYSIS METADATA")
        write_to_log(log_file, f"Generated: {pd.Timestamp.now()}")
        write_to_log(log_file, "=" * 70)
        
        # Part 1 Metadata
        write_to_log(log_file, "\n--- PART 1: Element Position Analysis ---")
        write_to_log(log_file, f"Total GeneHancer elements: {len(gff)}")
        write_to_log(log_file, f"Peaks analyzed: {len(peak_prom_ranges.as_df())}")
        write_to_log(log_file, f"Unique peaks with GH: {len(peak_GH_df)}")
        write_to_log(log_file, f"Mean elements per GH: {element_counts_df['count'].mean():.2f}")
        write_to_log(log_file, f"Median elements per GH: {element_counts_df['count'].median():.0f}")
        write_to_log(log_file, f"Max elements per GH: {element_counts_df['count'].max()}")
        
        # List of unique GH elements from peak overlaps (Part 1)
        write_to_log(log_file, f"\nList of GH elements overlapping with peaks ({len(peak_gh_list)}):")
        write_to_log(log_file, "(GH elements mapped from peaks, regardless of gene associations)")
        
        # Part 2 Metadata (from returned metadata)
        write_to_log(log_file, "\n--- PART 2: TSS and Gene Annotation Analysis ---")
        for key, value in metadata_part2.items():
            if isinstance(value, (int, float)):
                write_to_log(log_file, f"{key.replace('_', ' ').title()}: {value}")
        
        

        # Part 3 Metadata
        write_to_log(log_file, "\n--- PART 3: Cross-Supported Associations Analysis ---")
        write_to_log(log_file, f"Connections translated (with Gene and GH): {len(conns_translated)}")
        write_to_log(log_file, f"Unique associations in translated connections: {conns_translated['association'].nunique()}")
        write_to_log(log_file, f"Total cross-supported associations: {len(conserved_associations)}")
        write_to_log(log_file, f"Unique cross-supported associations: {len(information_per_association)}")
        write_to_log(log_file, f"Unique cross-supported genes: {unique_conserved_associations['symbol'].nunique()}")
        write_to_log(log_file, f"Unique cross-supported GH elements: {unique_conserved_associations['GHid'].nunique()}")

        # Cross-supported associations co-accessibility statistics with quartiles
        write_to_log(log_file, f"\nCross-Supported Associations Co-accessibility Statistics:")
        write_to_log(log_file, f"  Mean: {conserved_associations['coaccess'].mean():.4f}")
        write_to_log(log_file, f"  Median: {conserved_associations['coaccess'].median():.4f}")
        write_to_log(log_file, f"  Min: {conserved_associations['coaccess'].min():.4f}")
        write_to_log(log_file, f"  Max: {conserved_associations['coaccess'].max():.4f}")
        write_to_log(log_file, f"  Q1 (25th percentile): {conserved_associations['coaccess'].quantile(0.25):.4f}")
        write_to_log(log_file, f"  Q2 (50th percentile/Median): {conserved_associations['coaccess'].quantile(0.50):.4f}")
        write_to_log(log_file, f"  Q3 (75th percentile): {conserved_associations['coaccess'].quantile(0.75):.4f}")
        
        # List of unique GH elements from translated connections (after peak-to-GH mapping)
        write_to_log(log_file, f"\nList of GH elements from translated connections ({len(translated_gh_list)}):")
        write_to_log(log_file, "(GH elements mapped from peaks with both Gene and GH annotations)")

        
        # List of unique GH elements in cross-supported associations
        unique_gh_list = sorted(unique_conserved_associations['GHid'].unique())
        write_to_log(log_file, f"\nList of unique cross-supported GH elements ({len(unique_gh_list)}):")
        write_to_log(log_file, "(GH elements present in both experimental data and GH reference database)")

        
        # Input data summary
        write_to_log(log_file, "\n--- INPUT DATA SUMMARY ---")
        write_to_log(log_file, f"Input connections file: TMPResults/circe_network.csv")
        write_to_log(log_file, f"Total connections in file: {len(conns)}")
        write_to_log(log_file, f"Unique peaks in Peak1 (enhancers): {conns['Peak1'].nunique()}")
        write_to_log(log_file, f"Unique peaks in Peak2 (promoters): {conns['Peak2'].nunique()}")
        write_to_log(log_file, f"Total unique peaks: {len(set(conns['Peak1'].unique()) | set(conns['Peak2'].unique()))}")
        write_to_log(log_file, f"Connections with co-accessibility > {COACCESS_THRESHOLD}: {len(conns[conns['coaccess'] > COACCESS_THRESHOLD])}")
        write_to_log(log_file, f"Co-accessibility threshold used: {COACCESS_THRESHOLD}")
        
        # Co-accessibility statistics for initial connections (all connections)
        write_to_log(log_file, f"\nInitial Co-accessibility Statistics (all connections):")
        write_to_log(log_file, f"  Mean: {conns['coaccess'].mean():.4f}")
        write_to_log(log_file, f"  Median: {conns['coaccess'].median():.4f}")
        write_to_log(log_file, f"  Min: {conns['coaccess'].min():.4f}")
        write_to_log(log_file, f"  Max: {conns['coaccess'].max():.4f}")
        write_to_log(log_file, f"  Q1 (25th percentile): {conns['coaccess'].quantile(0.25):.4f}")
        write_to_log(log_file, f"  Q2 (50th percentile/Median): {conns['coaccess'].quantile(0.50):.4f}")
        write_to_log(log_file, f"  Q3 (75th percentile): {conns['coaccess'].quantile(0.75):.4f}")
        
        write_to_log(log_file, f"\nGeneHancer elements in reference: {len(GH_element)}")
        write_to_log(log_file, f"GeneHancer gene associations in reference: {len(GH_score)}")
        
        write_to_log(log_file, "\n" + "=" * 70)
        write_to_log(log_file, "Analysis Complete!")
        write_to_log(log_file, "=" * 70)
        write_to_log(log_file, f"Output saved to: Results/ and TMPResults/10X_multiome/")
        write_to_log(log_file, f"Log file saved to: {log_filepath}")
        
        # Close log files
        log_file.close()
        debug_log.close()
        print(f"\n✓ Metadata log file saved to: {log_filepath}")
        print(f"✓ Debug log file saved to: {debug_log_filepath}")
    else:
        print("\nWarning: Gene TSS analysis was skipped. Some results may be missing.")


if __name__ == "__main__":
    # Get parameters from Snakemake or command line
    params = get_parameters()
    
    # Run analysis
    main(**params)
