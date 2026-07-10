import glob
import os

configfile: 'config.yaml'

# Optional Singularity container support (only used with --use-singularity flag)
container: config.get('SINGULARITY_CONTAINER', 'GH_CIRCE.sif')

# Bind paths for Singularity container
singularity: config.get('SINGULARITY_BIND_PATH', '/home/ldapusers/smilies/Bio/')

# Get dataset names from config (can be a list)
DATASETS = config.get('DATASETS', ['10X_multiome'])
if isinstance(DATASETS, str):
    DATASETS = [DATASETS]

# Both CIRCE modes are always computed
MODES = ["metacells", "singlecell"]

# Resolve *filtered_feature_bc_matrix.h5 for every dataset at parse time
_base_dir = config.get('DATA_BASE_DIR', '.')
DATASET_H5 = {}
for _ds in DATASETS:
    _pattern = os.path.join(_base_dir, _ds, '*filtered_feature_bc_matrix.h5')
    _matches = glob.glob(_pattern)
    if len(_matches) == 0:
        raise ValueError(f"No *filtered_feature_bc_matrix.h5 found for dataset '{_ds}' (searched: {_pattern})")
    if len(_matches) > 1:
        raise ValueError(f"Multiple *filtered_feature_bc_matrix.h5 files found for dataset '{_ds}': {_matches}")
    DATASET_H5[_ds] = _matches[0]

# Cross-dataset analyses use only one PBMC dataset — the annotated one.
# Any PBMC dataset lacking cell_type_table.csv is excluded from cross-dataset comparisons.
_PBMC_without_ct = [
    d for d in DATASETS
    if "PBMC" in d.upper()
    and not os.path.exists(os.path.join(_base_dir, d, "cell_type_table.csv"))
]
CROSS_DATASETS = [d for d in DATASETS if d not in _PBMC_without_ct]

rule all:
    input:
        # Generate all outputs for all datasets × both modes
        expand("TMPResults/{dataset}/circe_network_{mode}.csv",
                dataset=DATASETS, mode=MODES),
        expand("TMPResults/{dataset}/GH_cells.h5mu",
                dataset=DATASETS),
        expand("TMPResults/{dataset}/{mode}/analysis_metadata.log",
                dataset=DATASETS, mode=MODES),
        expand("TMPResults/{dataset}/Tables/gh_celltype_specificity_matrix_parallel_remapped.csv",
                dataset=DATASETS),
        expand("TMPResults/{dataset}/{mode}/Tables/marker_genes_specificity_comparison.csv",
                dataset=DATASETS, mode=MODES),
        expand("TMPResults/{dataset}/{mode}/Tables/marker_genes_jaccard_comparison.csv",
                dataset=DATASETS, mode=MODES),
        expand("TMPResults/{dataset}/{mode}/IMAGES/specificity_heatmap.png",
                dataset=DATASETS, mode=MODES),
        expand("TMPResults/{dataset}/{mode}/IMAGES/jaccard_heatmap.png",
                dataset=DATASETS, mode=MODES),
        expand("TMPResults/{dataset}/IMAGES/umap_rna.png",
                dataset=DATASETS),
        expand("TMPResults/{dataset}/IMAGES/qc_rna.png",
                dataset=DATASETS),
        expand("TMPResults/cross_dataset/upset_{mode}.png", mode=MODES),
        expand("TMPResults/cross_dataset/upset_assoc_{mode}.png", mode=MODES),
        expand("TMPResults/cross_dataset/upset_core_assoc_{mode}.png", mode=MODES),
        expand("TMPResults/cross_dataset/upset_expressed_assoc_{mode}.png", mode=MODES),
        expand("TMPResults/cross_dataset/{dataset}_gene_overlap.png", dataset=CROSS_DATASETS),
        "TMPResults/cross_dataset/gene_overlap_summary.png",
        expand("TMPResults/cross_dataset/differential_regulation/conserved/{mode}_scores.csv",   mode=MODES),
        expand("TMPResults/cross_dataset/differential_regulation/conserved/{mode}_scatter.png",  mode=MODES),
        expand("TMPResults/cross_dataset/differential_regulation/conserved/{mode}_heatmap.png",  mode=MODES),
        expand("TMPResults/cross_dataset/differential_regulation/conserved/{mode}_top_genes.png", mode=MODES),
        expand("TMPResults/cross_dataset/differential_regulation/core_genes/{mode}_scores.csv",   mode=MODES),
        expand("TMPResults/cross_dataset/differential_regulation/core_genes/{mode}_scatter.png",  mode=MODES),
        expand("TMPResults/cross_dataset/differential_regulation/core_genes/{mode}_heatmap.png",  mode=MODES),
        expand("TMPResults/cross_dataset/differential_regulation/core_genes/{mode}_top_genes.png", mode=MODES),
        expand("TMPResults/cross_dataset/differential_regulation/expressed_genes/{mode}_scores.csv",   mode=MODES),
        expand("TMPResults/cross_dataset/differential_regulation/expressed_genes/{mode}_scatter.png",  mode=MODES),
        expand("TMPResults/cross_dataset/differential_regulation/expressed_genes/{mode}_heatmap.png",  mode=MODES),
        expand("TMPResults/cross_dataset/differential_regulation/expressed_genes/{mode}_top_genes.png", mode=MODES),
        expand("TMPResults/cross_dataset/differential_regulation/expressed_shared/{mode}_scores.csv",   mode=MODES),
        expand("TMPResults/cross_dataset/differential_regulation/expressed_shared/{mode}_scatter.png",  mode=MODES),
        expand("TMPResults/cross_dataset/differential_regulation/expressed_shared/{mode}_heatmap.png",  mode=MODES),
        expand("TMPResults/cross_dataset/differential_regulation/expressed_shared/{mode}_top_genes.png", mode=MODES),
        "TMPResults/cross_dataset/metacell_singlecell_comparison/summary_overlap.csv",
        "TMPResults/cross_dataset/metacell_singlecell_comparison/summary_overlap.png",
        "TMPResults/cross_dataset/metacell_singlecell_comparison/gene_consistency_violin.png",
        "TMPResults/cross_dataset/metacell_singlecell_comparison/consistency_scatter.png",
        "TMPResults/cross_dataset/metacell_singlecell_comparison/mode_specificity_heatmap.png",
        "TMPResults/cross_dataset/metacell_singlecell_comparison/gene_consistency.csv",
        expand("TMPResults/{dataset}/Tables/rna_leiden_clusters.csv",
               dataset=DATASETS),
        expand("TMPResults/{dataset}/Tables/rna_marker_genes.csv",
               dataset=DATASETS),
        expand("TMPResults/{dataset}/{mode}/association_activity.h5ad",
               dataset=DATASETS, mode=MODES),
        expand("TMPResults/{dataset}/{mode}/IMAGES/activity_umap_clusters.png",
               dataset=DATASETS, mode=MODES),
        expand("TMPResults/{dataset}/{mode}/Tables/cluster_comparison_ari_ami.csv",
               dataset=DATASETS, mode=MODES),
        expand("TMPResults/{dataset}/{mode}/IMAGES/cluster_comparison_heatmap.png",
               dataset=DATASETS, mode=MODES),
        expand("TMPResults/{dataset}/{mode}/IMAGES/da_umap_rna.png",
               dataset=DATASETS, mode=MODES),
        expand("TMPResults/{dataset}/{mode}/IMAGES/da_umap_activity.png",
               dataset=DATASETS, mode=MODES),
        expand("TMPResults/{dataset}/{mode}/IMAGES/da_heatmap_rna.png",
               dataset=DATASETS, mode=MODES),
        expand("TMPResults/{dataset}/{mode}/IMAGES/da_heatmap_activity.png",
               dataset=DATASETS, mode=MODES),
        expand("TMPResults/{dataset}/{mode}/IMAGES/da_umap_rna_expr.png",
               dataset=DATASETS, mode=MODES),
        expand("TMPResults/{dataset}/{mode}/IMAGES/da_umap_activity_expr.png",
               dataset=DATASETS, mode=MODES),
        expand("TMPResults/{dataset}/{mode}/IMAGES/da_heatmap_rna_expr.png",
               dataset=DATASETS, mode=MODES),
        expand("TMPResults/{dataset}/{mode}/IMAGES/da_heatmap_activity_expr.png",
               dataset=DATASETS, mode=MODES),
        expand("TMPResults/{dataset}/{mode}/IMAGES/da_umap_celltype.png",
               dataset=DATASETS, mode=MODES),
        expand("TMPResults/{dataset}/{mode}/IMAGES/da_heatmap_celltype.png",
               dataset=DATASETS, mode=MODES),
        expand("TMPResults/{dataset}/{mode}/IMAGES/da_umap_celltype_expr.png",
               dataset=DATASETS, mode=MODES),
        expand("TMPResults/{dataset}/{mode}/IMAGES/da_heatmap_celltype_expr.png",
               dataset=DATASETS, mode=MODES),
        expand("TMPResults/{dataset}/{mode}/IMAGES/umap_pbmc_spotlight.png",
               dataset=DATASETS, mode=MODES)

HG38 = "TMPDATA/hg38/hg38.p13.chrom.sizes.txt"

rule run_circe:
    input:
        input_file=lambda wc: DATASET_H5[wc.dataset]
    output:
        output_file="TMPResults/{dataset}/circe_network_{mode}.csv"
    params:
        dataset="{dataset}",
        metacells=lambda wc: wc.mode == "metacells"
    threads: config.get('THREADS', 4)
    log:
        "logs/{dataset}/run_circe_{mode}.log"
    script:
        "Script/Python/CIRCE.py"

rule run_graigh:
    input:
        input_file=lambda wc: DATASET_H5[wc.dataset]
    output:
        output_file="TMPResults/{dataset}/GH_cells.h5mu"
    params:
        dataset="{dataset}",
        genehancer_path=config.get('GENEHANCER_PATH', None)
    log:
        "logs/{dataset}/run_graigh.log"
    script:
        "Script/Python/GRAIGH.py"

rule run_gh_adaptability:
    input:
        input_file="TMPResults/{dataset}/circe_network_{mode}.csv"
    output:
        output_file="TMPResults/{dataset}/{mode}/analysis_metadata.log",
        conserved="TMPResults/{dataset}/{mode}/associations/conserved_associations.csv",
        unique_conserved="TMPResults/{dataset}/{mode}/associations/unique_conserved_associations.csv",
        tss_genes="TMPResults/{dataset}/{mode}/associations/genes_with_accessible_tss.csv",
        peak_gh_mapping="TMPResults/{dataset}/{mode}/associations/peak_gh_mapping.csv",
        peak_tss_mapping="TMPResults/{dataset}/{mode}/associations/peak_tss_mapping.csv"
    params:
        genehancer_path=config.get('GENEHANCER_PATH', None)
    threads: config.get('THREADS', 4)
    log:
        "logs/{dataset}/run_gh_adaptability_{mode}.log"
    script:
        "Script/Python/GH_adaptability.py"

rule run_gh_specificity_analysis_parallel:
    input:
        input_file="TMPResults/{dataset}/GH_cells.h5mu",
        rna_leiden="TMPResults/{dataset}/Tables/rna_leiden_clusters.csv"
    output:
        output_file="TMPResults/{dataset}/Tables/gh_celltype_specificity_matrix_parallel_remapped.csv"
    params:
        use_remapping=True,
        batch_size=config.get('BATCH_SIZE', 100)
    threads: config.get('THREADS', 4)
    log:
        "logs/{dataset}/run_gh_specificity_analysis_parallel.log"
    script:
        "Script/Python/GH_specificity_analysis_parallel.py"

rule run_gene_gh_specificity_analysis:
    input:
        input_file           ="TMPResults/{dataset}/Tables/gh_celltype_specificity_matrix_parallel_remapped.csv",
        conserved_associations="TMPResults/{dataset}/{mode}/associations/conserved_associations.csv",
        marker_genes         ="TMPResults/{dataset}/Tables/rna_marker_genes.csv"
    output:
        output_file="TMPResults/{dataset}/{mode}/Tables/marker_genes_specificity_comparison.csv"
    params:
        dataset        = "{dataset}",
        genehancer_path= config.get('GENEHANCER_PATH', None)
    log:
        "logs/{dataset}/run_gene_gh_specificity_analysis_{mode}.log"
    script:
        "Script/Python/gene_gh_specificity_analysis.py"

rule run_gene_gh_correlation:
    input:
        input_file            ="TMPResults/{dataset}/GH_cells.h5mu",
        conserved_associations="TMPResults/{dataset}/{mode}/associations/conserved_associations.csv",
        marker_genes          ="TMPResults/{dataset}/Tables/rna_marker_genes.csv",
        circe_network         ="TMPResults/{dataset}/circe_network_{mode}.csv"
    output:
        output_file="TMPResults/{dataset}/{mode}/Tables/marker_genes_jaccard_comparison.csv"
    params:
        dataset        = "{dataset}",
        genehancer_path= config.get('GENEHANCER_PATH', None)
    log:
        "logs/{dataset}/run_gene_gh_correlation_{mode}.log"
    script:
        "Script/Python/gene_gh_correlation_analysis.py"

rule run_plot_gene_metrics:
    input:
        specificity="TMPResults/{dataset}/{mode}/Tables/marker_genes_specificity_comparison.csv",
        jaccard="TMPResults/{dataset}/{mode}/Tables/marker_genes_jaccard_comparison.csv"
    output:
        heatmap_spec="TMPResults/{dataset}/{mode}/IMAGES/specificity_heatmap.png",
        heatmap_jaccard="TMPResults/{dataset}/{mode}/IMAGES/jaccard_heatmap.png",
        barplot_spec="TMPResults/{dataset}/{mode}/IMAGES/specificity_comparison.png",
        barplot_jaccard="TMPResults/{dataset}/{mode}/IMAGES/jaccard_comparison.png"
    params:
        dataset="{dataset}"
    log:
        "logs/{dataset}/run_plot_gene_metrics_{mode}.log"
    script:
        "Script/Python/plot_gene_metrics_comparison.py"

rule run_rna_analysis:
    input:
        input_file="TMPResults/{dataset}/GH_cells.h5mu"
    output:
        umap_png        ="TMPResults/{dataset}/IMAGES/umap_rna.png",
        qc_png          ="TMPResults/{dataset}/IMAGES/qc_rna.png",
        leiden_csv      ="TMPResults/{dataset}/Tables/rna_leiden_clusters.csv",
        marker_genes_csv="TMPResults/{dataset}/Tables/rna_marker_genes.csv"
    params:
        dataset        = "{dataset}",
        n_top_genes    = config.get('RNA_N_TOP_GENES', 2000),
        resolution     = config.get('RNA_LEIDEN_RESOLUTION', 0.5),
        cell_type_file = lambda wc: os.path.join(
            config.get('DATA_BASE_DIR', '.'), wc.dataset, 'cell_type_table.csv')
    threads: config.get('THREADS', 4)
    log:
        "logs/{dataset}/run_rna_analysis.log"
    script:
        "Script/Python/rna_analysis.py"

rule run_differential_regulation:
    input:
        conserved=lambda wc: expand(
            "TMPResults/{dataset}/{mode}/associations/unique_conserved_associations.csv",
            dataset=CROSS_DATASETS, mode=wc.mode
        ),
        h5mu=expand("TMPResults/{dataset}/GH_cells.h5mu", dataset=CROSS_DATASETS)
    output:
        conserved_scores        = "TMPResults/cross_dataset/differential_regulation/conserved/{mode}_scores.csv",
        conserved_scatter       = "TMPResults/cross_dataset/differential_regulation/conserved/{mode}_scatter.png",
        conserved_heatmap       = "TMPResults/cross_dataset/differential_regulation/conserved/{mode}_heatmap.png",
        conserved_top           = "TMPResults/cross_dataset/differential_regulation/conserved/{mode}_top_genes.png",
        core_scores             = "TMPResults/cross_dataset/differential_regulation/core_genes/{mode}_scores.csv",
        core_scatter            = "TMPResults/cross_dataset/differential_regulation/core_genes/{mode}_scatter.png",
        core_heatmap            = "TMPResults/cross_dataset/differential_regulation/core_genes/{mode}_heatmap.png",
        core_top                = "TMPResults/cross_dataset/differential_regulation/core_genes/{mode}_top_genes.png",
        expressed_scores        = "TMPResults/cross_dataset/differential_regulation/expressed_genes/{mode}_scores.csv",
        expressed_scatter       = "TMPResults/cross_dataset/differential_regulation/expressed_genes/{mode}_scatter.png",
        expressed_heatmap       = "TMPResults/cross_dataset/differential_regulation/expressed_genes/{mode}_heatmap.png",
        expressed_top           = "TMPResults/cross_dataset/differential_regulation/expressed_genes/{mode}_top_genes.png",
        expressed_shared_scores = "TMPResults/cross_dataset/differential_regulation/expressed_shared/{mode}_scores.csv",
        expressed_shared_scatter= "TMPResults/cross_dataset/differential_regulation/expressed_shared/{mode}_scatter.png",
        expressed_shared_heatmap= "TMPResults/cross_dataset/differential_regulation/expressed_shared/{mode}_heatmap.png",
        expressed_shared_top    = "TMPResults/cross_dataset/differential_regulation/expressed_shared/{mode}_top_genes.png"
    params:
        datasets=CROSS_DATASETS,
        mode="{mode}"
    log:
        "logs/diff_regulation_{mode}.log"
    script:
        "Script/Python/differential_regulation_analysis.py"

rule run_metacell_singlecell_comparison:
    input:
        metacells=expand("TMPResults/{dataset}/metacells/associations/unique_conserved_associations.csv",
                         dataset=DATASETS),
        singlecell=expand("TMPResults/{dataset}/singlecell/associations/unique_conserved_associations.csv",
                          dataset=DATASETS)
    output:
        summary_csv  = "TMPResults/cross_dataset/metacell_singlecell_comparison/summary_overlap.csv",
        summary_bar  = "TMPResults/cross_dataset/metacell_singlecell_comparison/summary_overlap.png",
        violin       = "TMPResults/cross_dataset/metacell_singlecell_comparison/gene_consistency_violin.png",
        scatter      = "TMPResults/cross_dataset/metacell_singlecell_comparison/consistency_scatter.png",
        specificity  = "TMPResults/cross_dataset/metacell_singlecell_comparison/mode_specificity_heatmap.png",
        gene_table   = "TMPResults/cross_dataset/metacell_singlecell_comparison/gene_consistency.csv"
    params:
        datasets=DATASETS
    log:
        "logs/metacell_singlecell_comparison.log"
    script:
        "Script/Python/metacell_singlecell_comparison.py"

rule run_cross_dataset_analysis:
    input:
        conserved=expand("TMPResults/{dataset}/{mode}/associations/unique_conserved_associations.csv",
                         dataset=CROSS_DATASETS, mode=MODES),
        h5mu=expand("TMPResults/{dataset}/GH_cells.h5mu",
                    dataset=CROSS_DATASETS),
        tss=expand("TMPResults/{dataset}/{mode}/associations/genes_with_accessible_tss.csv",
                   dataset=CROSS_DATASETS, mode=MODES)
    output:
        upset=expand("TMPResults/cross_dataset/upset_{mode}.png", mode=MODES),
        upset_assoc=expand("TMPResults/cross_dataset/upset_assoc_{mode}.png", mode=MODES),
        upset_core_assoc=expand("TMPResults/cross_dataset/upset_core_assoc_{mode}.png", mode=MODES),
        upset_expressed_assoc=expand("TMPResults/cross_dataset/upset_expressed_assoc_{mode}.png", mode=MODES),
        per_dataset=expand("TMPResults/cross_dataset/{dataset}_gene_overlap.png", dataset=CROSS_DATASETS),
        summary="TMPResults/cross_dataset/gene_overlap_summary.png"
    params:
        datasets=CROSS_DATASETS,
        modes=MODES,
        results_dir="TMPResults/cross_dataset/"
    log:
        "logs/cross_dataset_analysis.log"
    script:
        "Script/Python/cross_dataset_analysis.py"

rule run_association_activity:
    input:
        h5mu            = "TMPResults/{dataset}/GH_cells.h5mu",
        conserved       = "TMPResults/{dataset}/{mode}/associations/conserved_associations.csv",
        peak_gh_mapping = "TMPResults/{dataset}/{mode}/associations/peak_gh_mapping.csv",
        peak_tss_mapping= "TMPResults/{dataset}/{mode}/associations/peak_tss_mapping.csv",
        rna_leiden      = "TMPResults/{dataset}/Tables/rna_leiden_clusters.csv"
    output:
        h5ad             = "TMPResults/{dataset}/{mode}/association_activity.h5ad",
        umap_png         = "TMPResults/{dataset}/{mode}/IMAGES/activity_umap_clusters.png",
        ari_ami_csv      = "TMPResults/{dataset}/{mode}/Tables/cluster_comparison_ari_ami.csv",
        heatmap_png      = "TMPResults/{dataset}/{mode}/IMAGES/cluster_comparison_heatmap.png",
        da_umap_rna              = "TMPResults/{dataset}/{mode}/IMAGES/da_umap_rna.png",
        da_umap_activity         = "TMPResults/{dataset}/{mode}/IMAGES/da_umap_activity.png",
        da_heatmap_rna           = "TMPResults/{dataset}/{mode}/IMAGES/da_heatmap_rna.png",
        da_heatmap_activity      = "TMPResults/{dataset}/{mode}/IMAGES/da_heatmap_activity.png",
        da_umap_rna_expr         = "TMPResults/{dataset}/{mode}/IMAGES/da_umap_rna_expr.png",
        da_umap_activity_expr    = "TMPResults/{dataset}/{mode}/IMAGES/da_umap_activity_expr.png",
        da_heatmap_rna_expr      = "TMPResults/{dataset}/{mode}/IMAGES/da_heatmap_rna_expr.png",
        da_heatmap_activity_expr = "TMPResults/{dataset}/{mode}/IMAGES/da_heatmap_activity_expr.png",
        da_umap_celltype         = "TMPResults/{dataset}/{mode}/IMAGES/da_umap_celltype.png",
        da_heatmap_celltype      = "TMPResults/{dataset}/{mode}/IMAGES/da_heatmap_celltype.png",
        da_umap_celltype_expr    = "TMPResults/{dataset}/{mode}/IMAGES/da_umap_celltype_expr.png",
        da_heatmap_celltype_expr = "TMPResults/{dataset}/{mode}/IMAGES/da_heatmap_celltype_expr.png",
        umap_pbmc_spotlight      = "TMPResults/{dataset}/{mode}/IMAGES/umap_pbmc_spotlight.png"
    params:
        dataset = "{dataset}",
        mode    = "{mode}"
    threads: config.get('THREADS', 4)
    log:
        "logs/{dataset}/run_association_activity_{mode}.log"
    script:
        "Script/Python/association_activity.py"