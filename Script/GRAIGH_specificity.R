library(data.table)
library(Matrix)
library(Seurat)
library(Signac)
library(dplyr)
library(tidyr)
library(ggplot2)


dataset_name = "10X_multiome"
input_folder = paste0("TMPResults/",dataset_name,"/")
output_folder = paste0("TMPResults/",dataset_name,"/")
print("Loading data")
peaks_GH_df <- read.csv(file = paste0(input_folder,"associations/peaks_to_GH.csv"),header = TRUE)
SEU_obj = readRDS(paste0(input_folder, "R_objects/processed_ATAC_seurat.rds"))

connection_matrix <- sparseMatrix(
  i = as.integer(factor(peaks_GH_df$GH)),
  j = as.integer(factor(peaks_GH_df$peaks)),
  dims = c(length(unique(peaks_GH_df$GH)), length(unique(peaks_GH_df$peaks))),
  dimnames = list(levels(factor(peaks_GH_df$GH)), levels(factor(peaks_GH_df$peaks))),
  x = 1)
connection_matrix <- connection_matrix[rowSums(connection_matrix) !=0,]

print("Computing GH_matrix")
matrix <- GetAssayData(SEU_obj, layer = "counts", assay = "ATAC")
matrix@Dimnames[[1]]<- gsub("-","_",matrix@Dimnames[[1]])
matrix <- matrix[rownames(matrix) %in% colnames(connection_matrix),]
GH_cells_matrix <- connection_matrix %*% matrix

SEU_obj[["GH"]] <- CreateAssayObject(GH_cells_matrix)
rm(matrix)
DefaultAssay(SEU_obj) <- "GH"
SEU_obj <- RunTFIDF(SEU_obj)
SEU_obj <- FindTopFeatures(SEU_obj, min.cutoff = 'q0')
SEU_obj <- RunSVD(SEU_obj, reduction.name = "lsi.gh")
SEU_obj <- RunUMAP(object = SEU_obj, reduction = 'lsi.gh', dims = 2:30, reduction.name = "umap.GH")
SEU_obj <- FindNeighbors(object = SEU_obj, reduction = 'lsi.gh', dims = 2:30)
SEU_obj <- FindClusters(object = SEU_obj, verbose = FALSE, algorithm = 3)
DimPlot(SEU_obj, label = TRUE, reduction = "umap.GH", pt.size =2, label.size = 20) + ggtitle("GH embedding") + NoLegend() + labs(x = "UMAP_1", y = "UMAP_2") +
  theme( axis.title = element_text(size=30), plot.title = element_text(size = 40, hjust = 0.5, face = "bold"), axis.text = element_text(size = 20))

ggsave(path = paste0(output_folder, "/IMAGES/"), filename = "GH_embedding.pdf", width = 1920, height = 1080, units= "px",scale = 3.5)
saveRDS(SEU_obj, paste0(output_folder, "R_objects/processed_ATAC_seurat.rds"))

print("Writing metadata")

# Extract the metadata
metadata <- SEU_obj@meta.data
# Create a dataframe with cell names and predicted.id column
cell_type_table <- data.frame(
  Cell_Names = rownames(metadata),
  Predicted_ID = metadata$predicted.id
)
rm(metadata)
# Specify the file path where you want to save the CSV file
file_path <- paste0(output_folder,"cell_type_table.csv")
# Save the dataframe as a CSV file
write.csv(cell_type_table, file_path, row.names = FALSE)





