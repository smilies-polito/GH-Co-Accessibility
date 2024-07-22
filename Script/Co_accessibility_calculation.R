library(cicero)
library(data.table)
library(Matrix)
library(monocle3)
library(cicero)
library(dplyr)
library(tidyr)
library(ggplot2)

#if (!(dir.exists(paste0(output_folder, "R_objects/")))){
#  dir.create(paste0(output_folder, "R_objects/"))
#}
#if (!(dir.exists(paste0(output_folder, "connections/")))){
#  dir.create(paste0(output_folder, "connections/"))
#}

input_file = argv.[]
output_file = argv.[]
genome_folder = argv.[]


CDS_ATAC = readRDS(input_file)

	
genome_ref = read.table(genome_folder)
genome_ref <- genome_ref[1:24,]

print("Calculating co-accessibility")
umap_coords <- reducedDims(CDS_ATAC)$UMAP
cicero_cds <- make_cicero_cds(CDS_ATAC, reduced_coordinates = umap_coords)
connection_table <- run_cicero(cicero_cds, genome_ref)
print("Saving connections")
write.csv(x = connection_table, file = paste0(output_folder,"connections/connection_table.csv"))




