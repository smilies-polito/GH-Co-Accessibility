# GH adaptability



## Getting started

To make it easy for you to get started with GitLab, here's a list of recommended next steps.

Already a pro? Just edit this # GH Adaptability Analysis Pipeline

A Snakemake-based workflow for analyzing GeneHancer (GH) regulatory elements and their cell-type-specific adaptability using single-cell multiome (scATAC-seq + scRNA-seq) data.

## Overview

This pipeline performs comprehensive analysis of GeneHancer regulatory elements to identify:
- **Co-accessibility networks** between regulatory elements and genes using CIRCE
- **GeneHancer-gene associations** (conserved vs. cell-type-specific)
- **Cell-type specificity** of regulatory elements
- **Gene-GH correlation patterns** across cell types

The workflow integrates chromatin accessibility and gene expression data to understand how regulatory elements function across different cell types.

## Features

- **Automated workflow** using Snakemake for reproducibility
- **Metacell support** for robust co-accessibility analysis
- **Parallel processing** for efficient computation
- **Singularity container** support for reproducible environments
- **Multiple dataset processing** with configurable parameters
- **Comprehensive visualizations** (heatmaps, correlation plots)

## Complete Workflow Structure

```
┌─────────────────────────────────────────────────────────────────┐
│                      INPUT DATA (H5 file)                        │
└────────────────────────┬────────────────────────────────────────┘
                         │
         ┌───────────────┴───────────────┐
         ↓                               ↓
┌─────────────────┐             ┌─────────────────┐
│   run_circe     │             │   run_graigh    │
│  (CIRCE.py)     │             │   (GRAIGH.py)   │
└────────┬────────┘             └────────┬────────┘
         │                               │
         ↓                               ↓
┌──────────────────────┐      ┌──────────────────────────────┐
│ run_gh_adaptability  │      │ run_gh_specificity_analysis_ │
│(GH_adaptability.py)  │      │         parallel             │
└──────────┬───────────┘      │(GH_specificity_analysis_     │
           │                  │      parallel.py)            │
           ↓                  └──────────┬───────────────────┘
    conserved_                           │
    associations.csv                     ↓
           │                   gh_celltype_specificity_
           │                   matrix_parallel_remapped.csv
           │                             │
           └──────────┬──────────────────┘
                      │
         ┌────────────┴──────────────┐
         ↓                           ↓
┌──────────────────────────┐  ┌──────────────────────────┐
│run_gene_gh_specificity_  │  │ run_gene_gh_correlation  │
│      analysis            │  │ (gene_gh_correlation_    │
│(gene_gh_specificity_     │  │    analysis.py)          │
│    analysis.py)          │  │                          │
└──────────┬───────────────┘  └──────────┬───────────────┘
           │                             │
           ↓                             ↓
    marker_genes_               marker_genes_
    specificity_comparison.csv  jaccard_comparison.csv
           │                             │
           └──────────┬──────────────────┘
                      ↓
           ┌─────────────────────┐
           │ run_plot_gene_metrics│
           │(plot_gene_metrics_   │
           │  comparison.py)      │
           └──────────┬───────────┘
                      ↓
              ┌───────────────┐
              │  4 PNG Plots  │
              │  in IMAGES/   │
              └───────────────┘
```




## Requirements

### Software Dependencies
- Python 3.8+
- Snakemake 7.0+
- Singularity/Apptainer (optional, for containerized execution)

### Python Packages
See `Script/Python/requirements.txt` for the complete list:
```
numpy
pandas
scipy
matplotlib
seaborn
scikit-learn
scanpy
anndata
umap-learn
pyranges
circe
muon
```

## Installation

1. **Clone the repository:**
```bash
git clone <repository-url>
cd gh-adaptability
```

2. **Install Python dependencies:**
```bash
pip install -r Script/Python/requirements.txt
```

3. **Build Singularity container (optional):**
```bash
singularity build GH_CIRCE.sif CIRCE.def
```

## Configuration

Edit `config.yaml` to customize your analysis:

### Key Parameters

- **`INPUT_FILE`**: Path to your input `.h5` multiome data file
- **`GENEHANCER_PATH`**: Directory containing GeneHancer reference data
- **`DATASETS`**: List of dataset names to process
- **`METACELLS`**: Use metacells (`true`) or single-cell resolution (`false`)
- **`THREADS`**: Number of CPU threads for parallel processing

### Example Configuration
```yaml
INPUT_FILE: "/path/to/your/multiome_data.h5"
GENEHANCER_PATH: "/path/to/genehancer/data"
DATASETS:
  - "10X_multiome"
  - "your_dataset"
METACELLS: true
THREADS: 4
```

## Usage

### Basic Execution

Run the complete pipeline:
```bash
snakemake --cores 8
```

### With Singularity Container

For reproducible execution using containers:
```bash
snakemake --use-singularity --cores 8
```

### Dry Run

Preview the workflow without executing:
```bash
snakemake -n
```

### Specific Rules

Run individual analysis steps:
```bash
# Run only CIRCE co-accessibility analysis
snakemake --cores 4 TMPResults/10X_multiome/circe_network_metacells.csv

# Run GH adaptability analysis
snakemake --cores 4 TMPResults/10X_multiome/analysis_metadata.log
```

### Run in Background (Screen)

For long-running analyses:
```bash
screen -S gh_analysis
snakemake --cores 8
# Detach with Ctrl+A, D
# Reattach with: screen -r gh_analysis
```

## Pipeline Steps

1. **CIRCE** (`run_circe`): Computes co-accessibility networks from scATAC-seq data
2. **GRAIGH** (`run_graigh`): Links GeneHancer elements to cells
3. **GH Adaptability** (`run_gh_adaptability`): Identifies conserved and unique GH-gene associations
4. **GH Specificity** (`run_gh_specificity_analysis_parallel`): Calculates cell-type specificity scores
5. **Gene-GH Correlation** (`run_gene_gh_correlation`): Computes Jaccard similarity between gene and GH patterns
6. **Visualization** (`run_plot_gene_metrics`): Generates heatmaps and comparison plots

## Output Structure

```
TMPResults/{dataset}/
├── circe_network_metacells.csv          # Co-accessibility network
├── GH_cells.h5mu                        # GH-linked cell data
├── analysis_metadata.log                # Analysis summary
├── associations/
│   ├── conserved_associations.csv       # Conserved GH-gene pairs
│   └── unique_conserved_associations.csv
├── Tables/
│   ├── gh_celltype_specificity_matrix_parallel_remapped.csv
│   ├── marker_genes_specificity_comparison.csv
│   └── marker_genes_jaccard_comparison.csv
└── IMAGES/
    ├── specificity_heatmap.png
    ├── jaccard_heatmap.png
    ├── specificity_comparison.png
    └── jaccard_comparison.png
```

## Standalone Script Usage

Individual scripts can also be run standalone:

```bash
# CIRCE analysis
python3 Script/Python/CIRCE.py --input data.h5 --output network.csv --metacells

# GH adaptability analysis
python3 Script/Python/GH_adaptability.py --input network.csv --output metadata.log

# Check script-specific help
python3 Script/Python/CIRCE.py --help
```

## Troubleshooting

### Common Issues

1. **Memory errors**: Reduce `THREADS` or enable `METACELLS: true`
2. **Missing GeneHancer data**: Verify `GENEHANCER_PATH` points to correct directory
3. **Container issues**: Ensure `SINGULARITY_BIND_PATH` includes all data directories

### Logging

Check workflow logs in the `logs/` directory:
```bash
tail -f logs/{dataset}/run_circe.log
```

## Citation

If you use this pipeline, please cite:
- **CIRCE**: [Citation for CIRCE tool]
- **GeneHancer**: [GeneHancer database citation]
- **Snakemake**: Mölder et al., 2021

## License

[Specify your license here]

## Contact

For questions or issues, please contact [your contact information] or open an issue on GitHub. and make it your own. Want to make it easy? [Use the template at the bottom](#editing-this-readme)!
