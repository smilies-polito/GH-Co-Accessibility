# GH Adaptability

A Snakemake workflow for studying how **GeneHancer (GH) regulatory elements** are used adaptably across human tissues, by integrating chromatin co-accessibility (CIRCE) with the curated GeneHancer catalogue on 10X Multiome (scATAC-seq + scRNA-seq) data.

The pipeline refines the broad GeneHancer annotations into a dataset-specific set of **conserved associations (CA)** — enhancer–gene links that are both curated *and* supported by the data — and then compares them across four tissues (Brain, PBMC, Kidney, Jejunum).

---

## Reproducing the results

Everything runs through **one Singularity/Apptainer container** (which bundles Python, the scverse stack, CIRCE and Snakemake itself) and **one Snakemake workflow**. There is no separate environment to configure — if you can build the container and run Snakemake inside it, you can reproduce every table and figure.

### 1. Get the code

```bash
git clone <repository-url>
cd gh-adaptability
```

### 2. Build the container

The container is defined by [`GH_container.def`](GH_container.def). Build it once (requires root or `--fakeroot`):

```bash
sudo singularity build GH_CIRCE_NEW.sif GH_container.def
# or, rootless:
apptainer build --fakeroot GH_CIRCE_NEW.sif GH_container.def
```

This produces `GH_CIRCE_NEW.sif` — the image name expected by `config.yaml` and `submit_slurm.sh`.

### 3. Provide the input data

The workflow reads three things from `data/` (paths set in `config.yaml`):

```
data/
├── <dataset>/                              # one folder per dataset, e.g. 10X_multiome_PBMC
│   └── *filtered_feature_bc_matrix.h5      # 10X Multiome filtered matrix (ATAC + RNA)
├── Genehancer/                             # GeneHancer v5.15 reference
│   ├── GeneHancer_v5.15.gff
│   ├── GeneHancer_AnnotSV_elements_v5.15.txt
│   └── GeneHancer_AnnotSV_gene_association_scores_v5.15.txt
└── genome_reference/hg38/                  # RefSeq GTF + chr2acc for TSS annotation
```

Each dataset folder name must match an entry in the `DATASETS` list in `config.yaml`, and must contain a `*filtered_feature_bc_matrix.h5` file.

### 4. Configure the run

Edit [`config.yaml`](config.yaml):

- **`DATASETS`** — the datasets to process (folder names under `data/`).
- **`GENEHANCER_PATH`** / **`DATA_BASE_DIR`** — where the reference and datasets live (defaults point to `data/`).
- **`THREADS`** — CPU threads per CIRCE job.

Both co-accessibility modes (`metacells` and `singlecell`) are always computed for every dataset.

### 5. Run the workflow

Snakemake lives *inside* the container, so you run it via `apptainer exec`. This one command builds every output declared in `rule all`:

```bash
apptainer exec GH_CIRCE_NEW.sif bash -c "snakemake --cores 8"
```

**On a SLURM cluster**, use the provided batch script (adjust `--chdir`, partition and resources for your site):

```bash
sbatch submit_slurm.sh
```

**Preview** what will run without executing anything:

```bash
apptainer exec GH_CIRCE_NEW.sif bash -c "snakemake -n"
```

If a previous run was interrupted, unlock the working directory first:

```bash
apptainer exec GH_CIRCE_NEW.sif bash -c "snakemake --unlock"
```

---

## What the workflow does

For **each dataset**, independently:

| Step | Rule | Output |
|------|------|--------|
| Co-accessibility (CIRCE, both modes) | `run_circe` | `circe_network_{mode}.csv` |
| GH-cell matrix + clustering (GRAIGH) | `run_graigh` | `GH_cells.h5mu` |
| GH ↔ GeneHancer intersection | `run_gh_adaptability` | `conserved_associations.csv` |
| Cell-type specificity of GH elements | `run_gh_specificity_analysis_parallel` | specificity matrix |
| Specificity & Jaccard vs. marker genes | `run_gene_gh_specificity_analysis`, `run_gene_gh_correlation` | comparison tables |
| RNA clustering & QC | `run_rna_analysis` | UMAP, marker genes |
| Per-metric plots | `run_plot_gene_metrics` | heatmaps, barplots |

Then, **across all datasets** (the journal extension):

| Analysis | Rule | Output |
|----------|------|--------|
| Cross-dataset overlaps (UpSet, Venn) | `run_cross_dataset_analysis` | `cross_dataset/upset_*.png` |
| Differential regulation across tissues | `run_differential_regulation` | `differential_regulation/*` |
| Metacell vs. single-cell robustness | `run_metacell_singlecell_comparison` | `metacell_singlecell_comparison/*` |
| Association activity & cell-identity | `run_association_activity` | activity UMAPs, ARI/AMI |

---

## Output layout

```
TMPResults/
├── <dataset>/
│   ├── circe_network_{metacells,singlecell}.csv
│   ├── GH_cells.h5mu
│   ├── {mode}/associations/           # conserved & unique CA, TSS genes, peak maps
│   ├── {mode}/Tables/                 # specificity & Jaccard comparisons
│   ├── {mode}/IMAGES/                 # per-dataset heatmaps & barplots
│   └── Tables/                        # RNA clusters, marker genes
└── cross_dataset/                     # all cross-tissue results & figures
```

---

## Running a single step

To rebuild just one target (Snakemake resolves upstream dependencies automatically):

```bash
# e.g. only the PBMC co-accessibility network (metacells)
apptainer exec GH_CIRCE_NEW.sif bash -c \
  "snakemake --cores 4 TMPResults/10X_multiome_PBMC/circe_network_metacells.csv"
```

---

## Requirements

- **Singularity ≥ 3.7** or **Apptainer** (the container provides everything else: Python 3, scanpy, muon, pyranges, CIRCE, Snakemake).
- Enough disk for the outputs and the ~5 GB image. CIRCE on large datasets benefits from ≥ 32 GB RAM.

No local Python setup is required — all execution happens inside the container.

---

## Citation

If you use this pipeline, please cite the accompanying paper, together with **CIRCE** (Trimbour et al.), **GeneHancer** (Fishilevich et al., 2017), **GRAIGH** (Martini et al.), and **Snakemake** (Mölder et al., 2021).
