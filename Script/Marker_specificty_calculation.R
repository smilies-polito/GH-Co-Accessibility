
library(data.table)
library(Matrix)
library(Seurat)
library(Signac)
library(dplyr)
library(tidyr)
library(ggplot2)

# Function to calculate specificity
specificity_raw <- function(true_values, predicted_values) {
  TN <- sum(!true_values & !predicted_values)
  FP <- sum(!true_values & predicted_values)
  specificity <- TN / (TN + FP)
  return(specificity)
}

# Function to analyze specificity
specificity_analysis <- function(SEU, cell_type_table, cell_type_list, gene_selected, connections, elite = TRUE, only_overlap = FALSE) {
  # Filter gene scores based on the selected gene
  gene_GHs <- connections %>% filter(symbol == gene_selected)
  if (elite) {
    gene_GHs <- gene_GHs %>% filter(is_elite == 1)
  }
  
  # Initialize list to hold specificity scores
  unique_gene_ids <- unique(gene_GHs$GHid)
  acc_spec <- numeric(length(unique_gene_ids))
  
  # Extract expression data only once
  counts <- SEU@assays$GH@counts
  
  # Create binary column for cell type matching
  cell_type_table <- cell_type_table %>%
    mutate(bin_ct = as.integer(Predicted_ID %in% cell_type_list))
  
  # Process each gene
  for (i in seq_along(unique_gene_ids)) {
    gh <- unique_gene_ids[i]
    if (gh %in% rownames(counts)) {
      expression_vector <- counts[gh, ]
      cell_type_table$Accessibility <- as.integer(expression_vector != 0)
    } else {
      cell_type_table$Accessibility <- 1L  # Assuming a fallback value of 1 for missing genes
    }
    # Calculate and store specificity
    acc_spec[i] <- specificity_raw(cell_type_table$bin_ct, cell_type_table$Accessibility)
  }
  if(only_overlap){
    acc_spec <- subset(acc_spec, acc_spec !=0)
  }
  # Calculate the mean specificity
  mean_spec <- mean(acc_spec)
  print(mean_spec)
  return(mean_spec)
}


specificity_analysis_GH_elements <- function(SEU, cell_type_table, cell_type_list, specificty_table, connections) {
  # Filter gene scores based on the selected gene
  for (gene_selected in specificty_table$Marker){
    celltype <- specificty_table[specificty_table$Marker == gene_selected,]$Cell_Type
    gene_GHs <- connections %>% filter(symbol == gene_selected)
    # Initialize list to hold specificity scores
    unique_gene_ids <- unique(gene_GHs$GHid)
    acc_spec <- numeric(length(unique_gene_ids))
    
    # Extract expression data only once
    counts <- SEU@assays$GH@counts
    
    # Create binary column for cell type matching
    cell_type_table <- cell_type_table %>%
      mutate(bin_ct = as.integer(Predicted_ID %in% celltype))
    
    # Process each gene
    for (i in seq_along(unique_gene_ids)) {
      gh <- unique_gene_ids[i]
      if (gh %in% rownames(counts)) {
        expression_vector <- counts[gh, ]
        cell_type_table$Accessibility <- as.integer(expression_vector != 0)
      } else {
        cell_type_table$Accessibility <- 1L  # Assuming a fallback value of 1 for missing genes
      }
      # Calculate and store specificity
      acc_spec[i] <- specificity_raw(cell_type_table$bin_ct, cell_type_table$Accessibility)
    }
    gene_GHs <- gene_GHs %>%  mutate(Conserved = acc_spec)
  #  print(cor.test(gene_GHs$mean_coaccess,gene_GHs$Conserved)$estimate)
  #  print(cor.test(gene_GHs$mean_coaccess,gene_GHs$Conserved)$p.value)
    
    if (gene_selected == specificty_table$Marker[1]){
      final_GH_specificty <- gene_GHs
    }else{
      final_GH_specificty <- rbind(final_GH_specificty,gene_GHs)
    }
  }
  return(final_GH_specificty)
}

specificity_analysis_GH_elements <- function(SEU, cell_type_table, cell_type_list, specificty_table, connections) {
  # Filter gene scores based on the selected gene
  for (gene_selected in specificty_table$Marker){
    celltype <- specificty_table[specificty_table$Marker == gene_selected,]$Cell_Type
    gene_GHs <- connections %>% filter(symbol == gene_selected)
    # Initialize list to hold specificity scores
    unique_gene_ids <- unique(gene_GHs$GHid)
    acc_spec <- numeric(length(unique_gene_ids))
    
    # Extract expression data only once
    counts <- SEU@assays$GH@counts
    
    # Create binary column for cell type matching
    cell_type_table <- cell_type_table %>%
      mutate(bin_ct = as.integer(Predicted_ID %in% celltype))
    
    # Process each gene
    for (i in seq_along(unique_gene_ids)) {
      gh <- unique_gene_ids[i]
      if (gh %in% rownames(counts)) {
        expression_vector <- counts[gh, ]
        cell_type_table$Accessibility <- as.integer(expression_vector != 0)
      } else {
        cell_type_table$Accessibility <- 1L  # Assuming a fallback value of 1 for missing genes
      }
      # Calculate and store specificity
      acc_spec[i] <- specificity_raw(cell_type_table$bin_ct, cell_type_table$Accessibility)
    }
    gene_GHs <- gene_GHs %>%  mutate(Conserved = acc_spec)
    #  print(cor.test(gene_GHs$mean_coaccess,gene_GHs$Conserved)$estimate)
    #  print(cor.test(gene_GHs$mean_coaccess,gene_GHs$Conserved)$p.value)
    
    if (gene_selected == specificty_table$Marker[1]){
      final_GH_specificty <- gene_GHs
    }else{
      final_GH_specificty <- rbind(final_GH_specificty,gene_GHs)
    }
  }
  return(final_GH_specificty)
}


acc_expr_correlation <- function(SEU, cell_type_table, connections) {
  # Filter gene scores based on the selected gene
    # Extract expression data only once
  counts <- SEU@assays$GH@counts
  counts_RNA <- SEU@assays$RNA@counts
  nro <- nrow(connections)
  for (i in 1:nrow(connections)){
    gene <- connections[i,]$symbol
    GH <- connections[i,]$GHid
    print(paste0(i, "/", nro))
    if (gene %in% rownames(counts_RNA) & GH %in% rownames(counts)){
      GH_counts <- counts[GH, ]
      GH_counts[GH_counts > 0] <- 1
      specific_table <- cell_type_table
      specific_table <- specific_table %>% mutate(accessibility = GH_counts)
      
      gene_counts <- counts_RNA[gene, ]
      specific_table <- specific_table %>% mutate(expression = gene_counts)
      correlation <- (cor.test(specific_table$accessibility,specific_table$expression)$estimate)
      pvalue <- (cor.test(specific_table$accessibility,specific_table$expression)$p.value)
    }else{
      correlation <- 0
      pvalue <- 0
    }
    if (i ==1){
      corr_list <- c(correlation)
      p_list <- c(pvalue)
    }else{
      corr_list <- c(corr_list, correlation)
      p_list <- c(p_list, pvalue)
    }
    write.csv(x = corr_list, file = paste0("correlation.csv"))
    write.csv(x = p_list, file = paste0("p_value.csv"))
  }
  connections <- connections <- mutate(correlation = corr_list, pvalue = p_list)
  return(connections)
}


dataset_name = "10X_multiome"
input_folder = paste0("TMPResults/",dataset_name,"/")
output_folder = paste0("TMPResults/",dataset_name,"/")

SEU_obj = readRDS(paste0(input_folder, "R_objects/processed_ATAC_seurat.rds"))
cell_type_table <- read.csv(file = paste0(input_folder,"cell_type_table.csv"),header = TRUE)

conns <- read.csv(file=paste0(input_folder,"connections/connection_table.csv"))
conns <- conns %>% filter(coaccess > 0)
quantile <- quantile(quantile(conns$coaccess))


#### specificity
print("Computing specificity")

unique_conserved_associations <- read.csv(file = paste0(input_folder,"associations/unique_conserved_associations.csv"),header = TRUE)
GH_score <- read.csv(file = "TMPDATA/Genehancer/GeneHancer_AnnotSV_gene_association_scores_v5.15.txt", sep = "\t")
GH_score <- GH_score %>%  unite(association, GHid,symbol,sep = "_", remove=FALSE)


cell_types_names <- c("CD4+ T cells", "CD4+ T cells", "CD4+ T cells", "CD8+ T cells", "Monocytes","CD16+ Monocytes", "NK cells", "Dendritic cells", " Dendritic cells", "B cells")
gene_marker_names <- c("CCR7", "IL7R", "CD4","CD8A", "CD14", "MS4A7","GNLY", "FCER1A", "CST3", "MS4A1")

specificty_table <- data.frame(Cell_Type = cell_types_names, Marker = gene_marker_names)
cell_type_list <- list(
  "CD4+ T cell" = c( "CD4 Naive"),
  "CD8+ T cells" =  c( "CD8 Naive", "CD8 effector"),
  "Monocytes" = c("CD4 Naive"),
  "CD16+ Monocytes" = c("CD16+ Monocytes"),
  "NK cells" = c( "NK dim", "NK bright"),
  "Dendritic cells" =  c( "Dendritic cell"),
  "B cells" = c( "B cell progenitor", "pre-B cell")
)

#print("correlation accessibility correlation")
#new_copnnections <- acc_expr_correlation(SEU_obj, cell_type_table, unique_conserved_associations)





print("All elements specificity")


GH_elements_specificty <- specificity_analysis_GH_elements(SEU_obj, cell_type_table, cell_type_list, specificty_table, connections = GH_score)
#GH_elements_specificty <- specificity_analysis_GH_elements(SEU_obj, cell_type_table, cell_type_list, specificty_table, connections = GH_score)
write.csv(x = GH_elements_specificty, file = paste0(output_folder, "element_specificty.csv"))

table <- GH_elements_specificty %>%  group_by(symbol) %>% summarise(All = mean(Conserved))
print(table)
GH_elements_specificty_ex <- GH_elements_specificty %>%  filter(is_elite > 0)
table_2 <- GH_elements_specificty_ex %>%  group_by(symbol) %>% summarise(Elite = mean(Conserved))
print(table_2)
GH_elements_specificty_ex <- GH_elements_specificty %>%  filter(association %in% unique_conserved_associations$association)
table_3 <- GH_elements_specificty_ex %>%  group_by(symbol) %>% summarise(Conserved = mean(Conserved))
print(table_3)
final_table <- left_join(table,table_2, by = ("symbol"="symbol"))
final_table <- left_join(final_table,table_3, by = ("symbol"="symbol"))
write.csv(x = final_table, file = paste0(output_folder, "specificty_table.csv"))

for(q in quantile[2:4]){
  qunatile_association <- unique_conserved_associations %>% filter(mean_coaccess >= q) 
  GH_elements_specificty_ex <- GH_elements_specificty %>%  filter(association %in% qunatile_association$association)
  table_x <- GH_elements_specificty_ex %>%  group_by(symbol) %>% summarise(Conserved_x = mean(Conserved))
  colnames(table_x)[colnames(table_x)== "Conserved_x"] <- paste0("Conserved", round(q,digits = 3))
  final_table <- left_join(final_table,table_x, by = ("symbol"="symbol"))
  
}
write.csv(x = final_table, file = paste0(output_folder, "specificty_table.csv"))



pbmc.markers <- FindAllMarkers(SEU_obj, assay = "RNA")
pbmc.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 5) %>%
  ungroup() -> top10



if(FALSE){## CD4 +
cell_type_list <-  c( "CD4 Naive")
print(cell_type_list)
CCR7_spec <- c(specificity_analysis(SEU = SEU_obj, cell_type_table, cell_type_list, gene_selected = "CCR7", connections = GH_score, elite=FALSE), 
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CCR7", connections = GH_score, elite=TRUE),
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CCR7", connections = GH_score, elite=FALSE, only_overlap = TRUE), 
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CCR7", connections = GH_score, elite=TRUE, only_overlap = TRUE), 
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CCR7", connections = unique_conserved_associations, elite = FALSE),
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CCR7", connections = unique_conserved_associations, elite = TRUE)
               )

IL7R_spec <- c(specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "IL7R", connections = GH_score, elite=FALSE), 
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "IL7R", connections = GH_score, elite=TRUE),
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "IL7R", connections = GH_score, elite=FALSE, only_overlap = TRUE), 
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "IL7R", connections = GH_score, elite=TRUE, only_overlap = TRUE),
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "IL7R", connections = unique_conserved_associations, elite = FALSE),
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "IL7R", connections = unique_conserved_associations, elite = TRUE)
              )

CD4_spec <- c(specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CD4", connections = GH_score, elite=FALSE), 
              specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CD4", connections = GH_score, elite=TRUE),
              specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CD4", connections = GH_score, elite=FALSE, only_overlap = TRUE), 
              specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CD4", connections = GH_score, elite=TRUE, only_overlap = TRUE),
              specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CD4", connections = unique_conserved_associations, elite = FALSE),
              specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CD4", connections = unique_conserved_associations, elite = TRUE))

# CD8 +
cell_type_list <-  c( "CD8 Naive", "CD8 effector")
print(cell_type_list)
CD8A_spec <- c(specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CD8A", connections = GH_score, elite=FALSE), 
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CD8A", connections = GH_score, elite=TRUE),
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CD8A", connections = GH_score, elite=FALSE, only_overlap = TRUE), 
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CD8A", connections = GH_score, elite=TRUE, only_overlap = TRUE),
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CD8A", connections = unique_conserved_associations, elite = FALSE),
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CD8A", connections = unique_conserved_associations, elite = TRUE))

# CD14 + 
cell_type_list <-  c( "CD14+ Monocytes","CD16+ Monocytes")
print(cell_type_list)
CD14_spec <- c(specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CD14", connections = GH_score, elite=FALSE), 
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CD14", connections = GH_score, elite=TRUE),
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CD14", connections = GH_score, elite=FALSE, only_overlap = TRUE), 
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CD14", connections = GH_score, elite=TRUE, only_overlap = TRUE),
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CD14", connections = unique_conserved_associations, elite = FALSE),
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CD14", connections = unique_conserved_associations, elite = TRUE))

cell_type_list <-  c("CD16+ Monocytes")
print(cell_type_list)
MS4A7_spec <- c(specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "MS4A7", connections = GH_score, elite=FALSE), 
                specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "MS4A7", connections = GH_score, elite=TRUE),
                specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "MS4A7", connections = GH_score, elite=FALSE, only_overlap = TRUE), 
                specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "MS4A7", connections = GH_score, elite=TRUE, only_overlap = TRUE),
                specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "MS4A7", connections = unique_conserved_associations, elite = FALSE),
                specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "MS4A7", connections = unique_conserved_associations, elite = TRUE))

#NK cells
cell_type_list <-  c( "NK dim", "NK bright")
print(cell_type_list)
GNLY_spec <- c(specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "GNLY", connections = GH_score, elite=FALSE), 
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "GNLY", connections = GH_score, elite=TRUE),
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "GNLY", connections = GH_score, elite=FALSE, only_overlap = TRUE), 
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "GNLY", connections = GH_score, elite=TRUE, only_overlap = TRUE),
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "GNLY", connections = unique_conserved_associations, elite = FALSE),
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "GNLY", connections = unique_conserved_associations, elite = TRUE))

# dendritic
cell_type_list <-  c( "Dendritic cell")
print(cell_type_list)
FCER1A_spec <- c(specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "FCER1A", connections = GH_score, elite=FALSE), 
                 specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "FCER1A", connections = GH_score, elite=TRUE),
                 specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "FCER1A", connections = GH_score, elite=FALSE, only_overlap = TRUE), 
                 specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "FCER1A", connections = GH_score, elite=TRUE, only_overlap = TRUE),
                 specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "FCER1A", connections = unique_conserved_associations, elite = FALSE),
                 specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "FCER1A", connections = unique_conserved_associations, elite = TRUE))

CST3_spec <- c(specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CST3", connections = GH_score, elite=FALSE), 
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CST3", connections = GH_score, elite=TRUE),
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CST3", connections = GH_score, elite=FALSE, only_overlap = TRUE), 
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CST3", connections = GH_score, elite=TRUE, only_overlap = TRUE),
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CST3", connections = unique_conserved_associations, elite = FALSE),
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CST3", connections = unique_conserved_associations, elite = TRUE))

#B cells
cell_type_list <-  c( "B cell progenitor", "pre-B cell")
print(cell_type_list)
MS4A1_spec <- c(specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "MS4A1", connections = GH_score, elite=FALSE), 
                specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "MS4A1", connections = GH_score, elite=TRUE), 
                specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "MS4A1", connections = GH_score, elite=FALSE, only_overlap = TRUE), 
                specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "MS4A1", connections = GH_score, elite=TRUE, only_overlap = TRUE),
                specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "MS4A1", connections = unique_conserved_associations, elite = FALSE),
                specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "MS4A1", connections = unique_conserved_associations, elite = TRUE))


numbers <- rbind(CCR7_spec, IL7R_spec, CD4_spec, CD8A_spec, CD14_spec, MS4A7_spec, GNLY_spec, FCER1A_spec, CST3_spec, MS4A1_spec)
numbers <- as.data.frame(numbers)
colnames(numbers) <- c("All_GH", "Elite_GH", "All_GH_op", "Elite_GH_op", "Conserved", "Conserved_elite")
specificty_table <- cbind(specificty_table, numbers)
write.csv(x = specificty_table, file = paste0(output_folder, "specificty_table.csv"))

}

