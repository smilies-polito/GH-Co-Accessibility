configfile: 'config.yaml'

# Optional Singularity container support (only used with --use-singularity flag)
container: config.get('SINGULARITY_CONTAINER', 'GH_CIRCE.sif')

# Bind paths for Singularity container
singularity: config.get('SINGULARITY_BIND_PATH', '/home/ldapusers/smilies/Bio/')

# Get dataset names from config (can be a list)
DATASETS = config.get('DATASETS', ['10X_multiome'])
if isinstance(DATASETS, str):
    DATASETS = [DATASETS]

# Determine the mode based on config
METACELLS = config.get('METACELLS', True)
CIRCE_OUTPUT = "circe_network_metacells.csv" if METACELLS else "circe_network_singlecell.csv"

# Helper function to get input file for a dataset
def get_input_file(wildcards):
    """Get input file path for a specific dataset"""
    dataset_inputs = config.get('DATASET_INPUTS', {})
    if wildcards.dataset in dataset_inputs:
        return dataset_inputs[wildcards.dataset]
    # Fallback to default INPUT_FILE
    return config.get('INPUT_FILE', '')

rule all:
    input:
        # Generate all outputs for all datasets
        expand("TMPResults/{dataset}/{circe_output}", 
               dataset=DATASETS, circe_output=CIRCE_OUTPUT),
        expand("TMPResults/{dataset}/GH_cells.h5mu", 
               dataset=DATASETS),
        expand("TMPResults/{dataset}/analysis_metadata.log", 
               dataset=DATASETS),
        expand("TMPResults/{dataset}/Tables/gh_celltype_specificity_matrix_parallel_remapped.csv", 
               dataset=DATASETS),
        expand("TMPResults/{dataset}/Tables/marker_genes_specificity_comparison.csv", 
               dataset=DATASETS),
        expand("TMPResults/{dataset}/Tables/marker_genes_jaccard_comparison.csv", 
               dataset=DATASETS),
        expand("TMPResults/{dataset}/IMAGES/specificity_heatmap.png", 
               dataset=DATASETS),
        expand("TMPResults/{dataset}/IMAGES/jaccard_heatmap.png", 
               dataset=DATASETS)

HG38 = "TMPDATA/hg38/hg38.p13.chrom.sizes.txt"

rule run_circe:
    input:
        input_file=get_input_file
    output:
        output_file="TMPResults/{dataset}/" + CIRCE_OUTPUT
    params:
        dataset="{dataset}"
    threads: config.get('THREADS', 4)
    log:
        "logs/{dataset}/run_circe.log"
    script:
        "Script/Python/CIRCE.py"

rule run_graigh:
    input:
        input_file=get_input_file
    output:
        output_file="TMPResults/{dataset}/GH_cells.h5mu"
    params:
        dataset="{dataset}"
    log:
        "logs/{dataset}/run_graigh.log"
    shell:
        "python3 {config['SCRIPT_DIR']}/GRAIGH.py"

rule run_gh_adaptability:
    input:
        input_file="TMPResults/{dataset}/" + CIRCE_OUTPUT
    output:
        output_file="TMPResults/{dataset}/analysis_metadata.log",
        conserved="TMPResults/{dataset}/associations/conserved_associations.csv",
        unique_conserved="TMPResults/{dataset}/associations/unique_conserved_associations.csv"
    params:
        genehancer_path=config.get('GENEHANCER_PATH', None)
    log:
        "logs/{dataset}/run_gh_adaptability.log"
    script:
        "Script/Python/GH_adaptability.py"

rule run_gh_specificity_analysis_parallel:
    input:
        input_file="TMPResults/{dataset}/GH_cells.h5mu"
    output:
        output_file="TMPResults/{dataset}/Tables/gh_celltype_specificity_matrix_parallel_remapped.csv"
    params:
        use_remapping=True,
        batch_size=config.get('BATCH_SIZE', 100)
    threads: config.get('THREADS', 4)
    log:
        "logs/{dataset}/run_gh_specificity_analysis_parallel.log"
    script:
        "{config['SCRIPT_DIR']}/GH_specificity_analysis_parallel.py"

rule run_gene_gh_specificity_analysis:
    input:
        input_file="TMPResults/{dataset}/Tables/gh_celltype_specificity_matrix_parallel_remapped.csv",
        conserved_associations="TMPResults/{dataset}/associations/conserved_associations.csv"
    output:
        output_file="TMPResults/{dataset}/Tables/marker_genes_specificity_comparison.csv"
    params:
        dataset="{dataset}",
        genehancer_path=config.get('GENEHANCER_PATH', None)
    log:
        "logs/{dataset}/run_gene_gh_specificity_analysis.log"
    script:
        "{config['SCRIPT_DIR']}/gene_gh_specificity_analysis.py"

rule run_gene_gh_correlation:
    input:
        input_file="TMPResults/{dataset}/GH_cells.h5mu",
        conserved_associations="TMPResults/{dataset}/associations/conserved_associations.csv"
    output:
        output_file="TMPResults/{dataset}/Tables/marker_genes_jaccard_comparison.csv"
    params:
        dataset="{dataset}",
        genehancer_path=config.get('GENEHANCER_PATH', None)
    log:
        "logs/{dataset}/run_gene_gh_correlation.log"
    script:
        "{config['SCRIPT_DIR']}/gene_gh_correlation_analysis.py"

rule run_plot_gene_metrics:
    input:
        specificity="TMPResults/{dataset}/Tables/marker_genes_specificity_comparison.csv",
        jaccard="TMPResults/{dataset}/Tables/marker_genes_jaccard_comparison.csv"
    output:
        heatmap_spec="TMPResults/{dataset}/IMAGES/specificity_heatmap.png",
        heatmap_jaccard="TMPResults/{dataset}/IMAGES/jaccard_heatmap.png",
        barplot_spec="TMPResults/{dataset}/IMAGES/specificity_comparison.png",
        barplot_jaccard="TMPResults/{dataset}/IMAGES/jaccard_comparison.png"
    params:
        dataset="{dataset}"
    log:
        "logs/{dataset}/run_plot_gene_metrics.log"
    script:
        "{config['SCRIPT_DIR']}/plot_gene_metrics_comparison.py"