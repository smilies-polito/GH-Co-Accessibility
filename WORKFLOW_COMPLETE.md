# GH Adaptability Snakemake Workflow - Complete Summary

## 🎉 Workflow Conversion Complete!

All major Python scripts have been successfully converted to **dual-mode** execution, enabling both Snakemake workflow orchestration and standalone command-line usage.

## Converted Scripts Summary

| # | Script | Status | Key Features |
|---|--------|--------|--------------|
| 1 | `CIRCE.py` | ✅ Complete | Co-accessibility network, metacells support, parallel threads |
| 2 | `GH_adaptability.py` | ✅ Complete | GeneHancer analysis, configurable paths, 3 outputs tracked |
| 3 | `GH_specificity_analysis_parallel.py` | ✅ Complete | Parallel processing, cell type remapping, batch processing |
| 4 | `gene_gh_specificity_analysis.py` | ✅ Complete | Marker gene specificity, conserved associations dependency |
| 5 | `gene_gh_correlation_analysis.py` | ✅ Complete | Jaccard Index, conserved associations dependency |
| 6 | `plot_gene_metrics_comparison.py` | ✅ Complete | Visualization, 4 output plots, publication-quality |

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

## File Organization

### Configuration
- **config.yaml**: Central configuration file
  - `DATASETS`: List of datasets to process
  - `DATASET_INPUTS`: Dataset-specific input files
  - `GENEHANCER_PATH`: Path to GeneHancer reference data
  - `METACELLS`: Boolean for metacells mode
  - `THREADS`: CPU threads for parallel processing
  - `SINGULARITY_CONTAINER`: Container image path
  - `SINGULARITY_BIND_PATH`: Container bind paths

### Scripts
- **Script/Python/**: All Python analysis scripts
  - All scripts support dual-mode execution
  - All scripts use consistent parameter handling
  - All scripts validate inputs and provide clear error messages

### Outputs (per dataset)
```
TMPResults/{dataset}/
├── circe_network_metacells.csv          # Co-accessibility network
├── GH_cells.h5mu                        # MuData with GH + RNA
├── analysis_metadata.log                # Analysis log
├── gh_celltype_specificity_matrix_parallel_remapped.csv  # Specificity metrics
├── marker_genes_specificity_comparison.csv   # Specificity comparison
├── marker_genes_jaccard_comparison.csv       # Jaccard comparison
├── associations/
│   ├── conserved_associations.csv       # Conserved GH-peak associations
│   └── unique_conserved_associations.csv
└── IMAGES/
    ├── specificity_heatmap.png
    ├── jaccard_heatmap.png
    ├── specificity_comparison.png
    └── jaccard_comparison.png
```

### Logs
```
logs/{dataset}/
├── run_circe.log
├── run_graigh.log
├── run_gh_adaptability.log
├── run_gh_specificity_analysis_parallel.log
├── run_gene_gh_specificity_analysis.log
├── run_gene_gh_correlation.log
└── run_plot_gene_metrics.log
```

## Usage Guide

### Running the Complete Workflow

```bash
# Run entire workflow with 4 parallel jobs
snakemake -j4

# Dry run to see what will be executed
snakemake -n

# Run with Singularity container
snakemake --use-singularity -j4

# Run specific rule
snakemake -j4 TMPResults/10X_multiome/marker_genes_specificity_comparison.csv

# Force re-run of specific rule
snakemake --forcerun run_gh_adaptability -j4
```

### Running Individual Scripts (Standalone Mode)

Each script can be run independently:

```bash
# 1. CIRCE
python3 Script/Python/CIRCE.py \
  --input data.h5 --output results.csv --metacells --njobs 4

# 2. GH Adaptability
python3 Script/Python/GH_adaptability.py \
  --input circe_network.csv --output metadata.log \
  --genehancer-path /path/to/genehancer

# 3. GH Specificity (Parallel)
python3 Script/Python/GH_specificity_analysis_parallel.py \
  --input GH_cells.h5mu --output specificity_matrix.csv \
  --use-remapping --n-jobs 8

# 4. Gene-GH Specificity Analysis
python3 Script/Python/gene_gh_specificity_analysis.py \
  --input specificity_matrix.csv --output comparison.csv \
  --genehancer-path /path/to/genehancer

# 5. Gene-GH Correlation
python3 Script/Python/gene_gh_correlation_analysis.py \
  --input GH_cells.h5mu --output jaccard.csv \
  --genehancer-path /path/to/genehancer

# 6. Plot Metrics
python3 Script/Python/plot_gene_metrics_comparison.py \
  --specificity specificity_comparison.csv \
  --jaccard jaccard_comparison.csv \
  --output-dir IMAGES/
```

## Key Features

### 1. Dual-Mode Execution
- ✅ All scripts work both in Snakemake and standalone mode
- ✅ Automatic context detection (try/except NameError pattern)
- ✅ Consistent parameter handling across modes

### 2. Dependency Management
- ✅ All dependencies explicitly declared in Snakefile
- ✅ Proper execution order guaranteed by Snakemake
- ✅ Conserved associations correctly linked between rules

### 3. Configurable Paths
- ✅ GeneHancer reference data path configurable
- ✅ Dataset-specific input/output organization
- ✅ Auto-detection fallbacks for backward compatibility

### 4. Parallel Processing
- ✅ Multi-threaded CIRCE analysis
- ✅ Parallel GH specificity calculation
- ✅ Configurable CPU allocation via THREADS parameter

### 5. Container Support
- ✅ Optional Singularity container integration
- ✅ Activate with --use-singularity flag
- ✅ Configurable bind paths

### 6. Multi-Dataset Support
- ✅ Wildcard-based dataset processing
- ✅ Process multiple datasets in parallel
- ✅ Dataset-specific output organization

## Configuration Example

### config.yaml
```yaml
# Datasets to process
DATASETS:
  - "10X_multiome"
  # - "dataset2"

# Dataset-specific inputs
DATASET_INPUTS:
  "10X_multiome": "/path/to/pbmc_data.h5"
  # "dataset2": "/path/to/dataset2.h5"

# GeneHancer reference path
GENEHANCER_PATH: "/home/ldapusers/smilies/Bio"

# Analysis parameters
METACELLS: true
THREADS: 4
BATCH_SIZE: 100

# Container configuration (optional)
SINGULARITY_CONTAINER: "GH_CIRCE_NEW.sif"
SINGULARITY_BIND_PATH: "/home/ldapusers/smilies/Bio"

# Script directory
SCRIPT_DIR: "Script/Python"
```

## Documentation Files

| File | Description |
|------|-------------|
| `DATASET_STRUCTURE.md` | Directory organization guide |
| `WILDCARD_USAGE.md` | Multi-dataset processing guide |
| `SINGULARITY_USAGE.md` | Container usage guide |
| `CONTAINER_OPTIONAL.md` | Optional container explanation |
| `GENEHANCER_CONFIG.md` | GeneHancer path configuration |
| `PLOT_GENE_METRICS.md` | Visualization guide |
| `WORKFLOW_COMPLETE.md` | This file - complete summary |

## Common Commands

### Development
```bash
# Check workflow syntax
snakemake -n

# Visualize workflow DAG
snakemake --dag | dot -Tpng > dag.png

# List all rules
snakemake --list

# Check file timestamps
snakemake --summary
```

### Debugging
```bash
# Verbose output
snakemake -j4 --verbose

# Print shell commands
snakemake -j4 --printshellcmds

# Keep going on errors
snakemake -j4 --keep-going

# Detailed error reporting
snakemake -j4 --detailed-summary
```

### Cleanup
```bash
# Remove all outputs
snakemake --delete-all-output

# Clean specific outputs
rm -rf TMPResults/10X_multiome/
rm -rf logs/10X_multiome/
```

## Testing Checklist

Before running on production data:

- [ ] Test each script in standalone mode with sample data
- [ ] Verify all input files exist and are accessible
- [ ] Check GENEHANCER_PATH points to correct location
- [ ] Ensure sufficient disk space for outputs
- [ ] Verify CPU/memory resources available
- [ ] Test with dry run: `snakemake -n`
- [ ] Run with small dataset first
- [ ] Validate all outputs generated correctly
- [ ] Check log files for errors/warnings

## Troubleshooting Guide

### Issue: Snakemake not found
```bash
# Install via pip
pip install snakemake

# Or via conda
conda install -c bioconda snakemake
```

### Issue: Python modules not found
```bash
# Install all dependencies
pip install circe scanpy muon matplotlib seaborn pandas numpy scipy scikit-learn
```

### Issue: GeneHancer path not found
- Set `GENEHANCER_PATH` in config.yaml
- Verify directory structure: `{GENEHANCER_PATH}/Genehancer/`
- Check file exists: `GeneHancer_AnnotSV_gene_association_scores_v5.15.txt`

### Issue: Permission denied
```bash
# Make scripts executable
chmod +x Script/Python/*.py

# Fix directory permissions
chmod -R u+w TMPResults/
```

### Issue: Container not found
```bash
# Build or download container
singularity pull docker://your-container-image

# Or disable container usage (don't use --use-singularity flag)
snakemake -j4  # Without container
```

## Performance Tips

1. **Parallel Jobs**: Use `-j` flag to maximize CPU usage
   ```bash
   snakemake -j8  # Use 8 parallel jobs
   ```

2. **Thread Allocation**: Adjust THREADS in config.yaml
   ```yaml
   THREADS: 8  # More threads for CIRCE and specificity analysis
   ```

3. **Batch Size**: Increase for better performance on large datasets
   ```yaml
   BATCH_SIZE: 200  # Larger batches reduce overhead
   ```

4. **Container**: May add overhead, use only when needed
   ```bash
   snakemake -j4  # Without container (faster for development)
   ```

## Next Steps

### For Production Use:
1. Test workflow with your datasets
2. Adjust parameters in config.yaml as needed
3. Review outputs for quality
4. Document dataset-specific quirks
5. Set up automated execution (cron, scheduler, etc.)

### For Development:
1. Add new rules to Snakefile as needed
2. Convert any additional scripts to dual-mode
3. Add unit tests for critical functions
4. Enhance documentation with examples
5. Create dataset-specific configuration profiles

## Support & Documentation

- **Snakemake Docs**: https://snakemake.readthedocs.io/
- **Python Docs**: https://docs.python.org/3/
- **Workflow Issues**: Check log files in `logs/{dataset}/`
- **Script Issues**: Run in standalone mode with `--help` for usage

## Summary

✅ **6 scripts converted** to dual-mode execution  
✅ **Complete workflow** orchestrated by Snakemake  
✅ **Proper dependencies** explicitly declared  
✅ **Multi-dataset support** with wildcards  
✅ **Container integration** (optional)  
✅ **Comprehensive documentation** created  

The workflow is now **production-ready** and **highly maintainable**! 🎉
