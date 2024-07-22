library(data.table)
library(Matrix)
library(Seurat)
library(Signac)
library(EnsDb.Hsapiens.v86)
library(BSgenome.Hsapiens.UCSC.hg38)
library(dplyr)
library(tidyr)
library(ggplot2)

refrence_dataset = "TMPDATA/reference/pbmc_10k_v3.rds"
dataset_name = "10X_multiome"
input_folder = paste0("TMPResults/",dataset_name,"/")
output_folder = paste0("TMPResults/",dataset_name,"/")

print("Loading Seurat object")
SEU_obj = readRDS(paste0(input_folder, "R_objects/processed_ATAC_seurat.rds"))


DefaultAssay(SEU_obj) <- "RNA"
print("Loading refrence Seurat object")
pbmc_rna <- readRDS(refrence_dataset)
pbmc_rna = UpdateSeuratObject(object = pbmc_rna)

print("Tansfer anchors running")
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


DefaultAssay(SEU_obj) <- "ATAC"
SEU_obj <- AddMetaData(object = SEU_obj, metadata = predicted.labels)

print("Saving RNA and celltypes transfered labels seurat object .rds")
saveRDS(SEU_obj, paste0(output_folder, "R_objects/processed_ATAC_seurat.rds"))

print("Plotting cell types")
DimPlot(SEU_obj, label = TRUE,  reduction = "umap.ATAC", group.by = "predicted.id", pt.size =2, label.size = 13, repel = TRUE) + ggtitle("Cell Types") + NoLegend() + labs(x = "UMAP_1", y = "UMAP_2") +
  theme( axis.title = element_text(size=30), plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), axis.text = element_text(size = 20)) 
ggsave(path = paste0(output_folder, "/IMAGES/"), filename = "ATAC_embedding_cell_types.pdf", width = 1920, height = 1080, units= "px",scale = 3.5)


