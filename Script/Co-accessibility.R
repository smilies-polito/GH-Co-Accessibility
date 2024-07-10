library(cicero)
library(data.table)
library(Matrix)
library(monocle3)
library(cicero)
library(dplyr)
library(tidyr)
library(ggplot2)

dataset_name = "10X_multiome"
input_folder = paste0("TMPDATA/",dataset_name,"/")
output_folder = paste0("TMPResults/",dataset_name,"/")
genome_folder = "TMPDATA/hg38/hg38.p13.chrom.sizes.txt"

if (!(dir.exists(paste0(output_folder, "R_objects/")))){
  dir.create(paste0(output_folder, "R_objects/"))
}
if (!(dir.exists(paste0(output_folder, "connections/")))){
  dir.create(paste0(output_folder, "connections/"))
}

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

genome_ref = read.table(genome_folder)
genome_ref <- genome_ref[1:24,]

print("Calculating co-accessibility")
umap_coords <- reducedDims(CDS_ATAC)$UMAP
cicero_cds <- make_cicero_cds(CDS_ATAC, reduced_coordinates = umap_coords)
connection_table <- run_cicero(cicero_cds, genome_ref)
print("Saving connections")
write.csv(x = connection_table, file = paste0(output_folder,"connections/connection_table.csv"))




