library(data.table)
library(Matrix)
library(monocle3)
library(cicero)
library(Seurat)
library(Signac)
library(EnsDb.Hsapiens.v86)
library(BSgenome.Hsapiens.UCSC.hg38)
library(aricode)
library(dplyr)
library(tidyr)
library(ggplot2)


dataset_name = "10X_multiome"
refrence_dataset = "TMPDATA/reference/pbmc_10k_v3.rds"

input_folder = paste0("TMPDATA/",dataset_name,"/")
output_folder = paste0("TMPResults/",dataset_name,"/")
genome_folder = "TMPDATA/hg38/hg38.p13.chrom.sizes.txt"

#if (!(dir.exists(paste0(output_folder, "R_objects/")))){
#  dir.create(paste0(output_folder, "R_objects/"))
#}
#if (!(dir.exists(paste0(output_folder, "connections/")))){
#  dir.create(paste0(output_folder, "connections/"))
#}

print("Loading Data")
matrix <- readMM(paste0(input_folder, "matrix.mtx"))
cells <- read.table(paste0(input_folder, "barcodes.tsv"))
features <- read.delim(paste0(input_folder, "features.tsv"), header=FALSE)

#division of the fetures between genes and peaks
genes <- features[features$V3 == "Gene Expression",]
colnames(genes)[2] <- "gene_short_name"
peaks <- features[features$V3 == "Peaks",]

row.names(matrix) <- features$V2
colnames(matrix) <- cells$V1


RNA_matrix <- matrix[genes$gene_short_name,]
ATAC_matrix <- matrix[peaks$V2,]
ATAC_matrix@Dimnames[[1]] <- gsub("-","_",ATAC_matrix@Dimnames[[1]])
ATAC_matrix@Dimnames[[1]] <- gsub(":","_",ATAC_matrix@Dimnames[[1]])
peaks$V1 <- gsub("-","_",peaks$V1)
peaks$V1 <- gsub(":","_",peaks$V1)
peaks$V2 <- gsub("-","_",peaks$V2)
peaks$V2 <- gsub(":","_",peaks$V2)

print("Processing ATAC data")
##binarization of the matrix
ATAC_matrix@x[ATAC_matrix@x > 0] <- 1
#Creation of the CDS object for the ATAC data
CDS_ATAC <- new_cell_data_set(ATAC_matrix)
rowData(CDS_ATAC)$gene_short_name <- peaks$V2
#the process and function are totally analogous to  before
CDS_ATAC <- detect_genes(CDS_ATAC)
CDS_ATAC <- estimate_size_factors(CDS_ATAC)
CDS_ATAC <- preprocess_cds(CDS_ATAC, method = "LSI")
#CDS_ATAC <- preprocess_cds(CDS_ATAC, method = "PCA")
CDS_ATAC <- reduce_dimension(CDS_ATAC, reduction_method = 'UMAP', 
                             preprocess_method = "LSI")
CDS_ATAC <- cluster_cells(CDS_ATAC, resolution=0.5e-3)
#plot the results based on ATAC data alone
#plot_cells(CDS_ATAC,reduction_method = 'UMAP', group_label_size = 5)#+ ggtitle("ATAC CLUSTERING")

print("Saving ATAC .rds")
#processed_ATAC_cds <- CDS_ATAC
saveRDS(CDS_ATAC, paste0(output_folder, "R_objects/processed_ATAC_cds.rds"))

############ SEURAT processing ###########

print("SCreating chromatin assay for seurat object")

chrom_assay <- CreateChromatinAssay(
  counts = ATAC_matrix,
  sep = c("_", "_"), 
  #fragments = "TMPDATA/Human_PBMC/10k_pbmc_ATACv2_nextgem_Chromium_Controller_fragments.tsv.gz",
)
annotations <- GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v86)
seqlevels(annotations) <- paste0('chr', seqlevels(annotations))
genome(annotations) <- "hg38"
Annotation(chrom_assay) <- annotations
SEU_obj <- CreateSeuratObject(counts = chrom_assay, assay = "ATAC")
rm(chrom_assay)

print("Processing ATAC data with Seurat")

DefaultAssay(SEU_obj) <- "ATAC"
SEU_obj <- RunTFIDF(SEU_obj)
SEU_obj <- FindTopFeatures(SEU_obj, min.cutoff = 'q0')
SEU_obj <- RunSVD(SEU_obj, reduction.name = "lsi.atac")
SEU_obj <- RunUMAP(object = SEU_obj, reduction = 'lsi.atac', dims = 2:30, reduction.name = "umap.ATAC")
SEU_obj <- FindNeighbors(object = SEU_obj, reduction = 'lsi.atac', dims = 2:30)
SEU_obj <- FindClusters(object = SEU_obj, verbose = FALSE, algorithm = 3)
DimPlot(SEU_obj, label = TRUE, reduction = "umap.ATAC", pt.size =2, label.size = 20) + ggtitle("ATAC embedding") + NoLegend() + 
  theme( axis.title = element_text(size=30), plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), axis.text = element_text(size = 20)) 
ggsave(path = paste0(output_folder, "/IMAGES/"), filename = "ATAC_embedding.pdf", width = 1920, height = 1080, units= "px",scale = 3.5)

print("Saving ATAC seurat object .rds")
saveRDS(SEU_obj, paste0(output_folder, "R_objects/processed_ATAC_seurat.rds"))

## RNA processing

SEU_obj[["RNA"]] <- CreateAssayObject(
  counts = RNA_matrix,
  min.cells = 1,
)

DefaultAssay(SEU_obj) <- "RNA"
SEU_obj <- NormalizeData(SEU_obj, normalization.method = "LogNormalize", scale.factor = 10000)
SEU_obj <- FindVariableFeatures(SEU_obj, selection.method = "vst")
SEU_obj <- FindVariableFeatures(SEU_obj, selection.method = "mvp")
SEU_obj <- ScaleData(SEU_obj)
SEU_obj <- RunPCA(SEU_obj, features = VariableFeatures(object = SEU_obj))
SEU_obj <- RunUMAP(SEU_obj, dims = 1:10, reduction.name = "umap.RNA")
SEU_obj <- FindNeighbors(SEU_obj, dims = 1:10)
SEU_obj <- FindClusters(SEU_obj, resolution = 0.3)
#DimPlot(SEU_obj, reduction = "umap")

pbmc_rna <- readRDS(refrence_dataset)

transfer.anchors <- FindTransferAnchors(
  reference = pbmc_rna,
  query = SEU_obj,
  reduction = 'cca'
)
predicted.labels <- TransferData(
  anchorset = transfer.anchors,
  refdata = pbmc_rna$celltype,
  weight.reduction = SEU_obj[['pca']],
  dims = 2:30
)
print("Saving RNA and celltypes transfered labels seurat object .rds")
saveRDS(SEU_obj, paste0(output_folder, "R_objects/processed_ATAC_seurat.rds"))

DefaultAssay(SEU_obj) <- "ATAC"
SEU_obj <- AddMetaData(object = SEU_obj, metadata = predicted.labels)
DimPlot(SEU_obj, label = TRUE,  reduction = "umap.ATAC", group.by = "predicted.id", pt.size =2, label.size = 13, repel = TRUE) + ggtitle("Cell Types") + NoLegend() + labs(x = "UMAP_1", y = "UMAP_2") +
  theme( axis.title = element_text(size=30), plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), axis.text = element_text(size = 20)) 
ggsave(path = paste0(output_folder, "/IMAGES/"), filename = "ATAC_embedding_cell_types.pdf", width = 1920, height = 1080, units= "px",scale = 3.5)

DefaultAssay(SEU_obj) <- "ATAC"

# first compute the GC content for each peak
SEU_obj <- RegionStats(SEU_obj, genome = BSgenome.Hsapiens.UCSC.hg38)

# link peaks to genes
SEU_obj <- LinkPeaks(
  object = SEU_obj,
  peak.assay = "ATAC",
  expression.assay = "RNA"
)






