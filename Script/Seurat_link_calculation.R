library(data.table)
library(Matrix)
library(Seurat)
library(Signac)
library(EnsDb.Hsapiens.v86)
library(BSgenome.Hsapiens.UCSC.hg38)
library(dplyr)
library(tidyr)
library(ggplot2)

dataset_name = "10X_multiome"
input_folder = paste0("TMPResults/",dataset_name,"/")
output_folder = paste0("TMPResults/",dataset_name,"/")

SEU_obj = readRDS(paste0(input_folder, "R_objects/processed_ATAC_seurat.rds"))

DefaultAssay(SEU_obj) <- "ATAC"

# first compute the GC content for each peak
SEU_obj <- RegionStats(SEU_obj, genome = BSgenome.Hsapiens.UCSC.hg38)

# link peaks to genes
SEU_obj <- LinkPeaks(
  object = SEU_obj,
  peak.assay = "ATAC",
  expression.assay = "RNA"
)
links <- as.data.frame(Links(SEU_obj))

print("Saving connections")
write.csv(x = links, file = paste0(output_folder,"connections/correlation_links_table.csv"))

