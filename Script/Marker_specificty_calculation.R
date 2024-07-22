
library(data.table)
library(Matrix)
library(Seurat)
library(Signac)
library(dplyr)
library(tidyr)
library(ggplot2)

specificity_raw <- function(true_values, predicted_values){
  
  # Calculate True Positives (TP), True Negatives (TN), False Positives (FP), and False Negatives (FN)
  TP <- sum(true_values == 1 & predicted_values == 1)
  TN <- sum(true_values == 0 & predicted_values == 0)
  FP <- sum(true_values == 0 & predicted_values == 1)
  FN <- sum(true_values == 1 & predicted_values == 0)
  
  # Calculate Specificity
  specificity <- TN / (TN + FP)
  return(specificity)
}

# Function to analyze specificity
specificity_analysis <- function(SEU, cell_type_table, cell_type_list, gene_selected, connections, elite = TRUE) {
  # Filter gene scores based on the selected gene
  gene_GHs <- connections %>% filter(symbol == gene_selected)
  if (elite) {
    gene_GHs <- gene_GHs %>% filter(is_elite == 1)
  }
  
  # Initialize list to hold specificity scores
  acc_spec <- numeric()
  
  # Process each gene
  for (gh in unique(gene_GHs$GHid)) {
    # Create expression vector for the gene
    if (gh %in% dimnames(SEU@assays$GH@counts)[1]){
      expression_vector <- SEU@assays$GH@counts[gh, ]
      cell_type_table$Accessibility <- ifelse(expression_vector != 0, 1, 0)
    }else{
      expression_vector <- SEU@assays$GH@counts[1, ]
      cell_type_table$Accessibility <- ifelse(expression_vector != 0, 0, 0)
    }
    # Create binary column for cell type matching
    cell_type_table <- cell_type_table %>%
      mutate(bin_ct = ifelse(Predicted_ID %in% cell_type_list, 1, 0))
    
    # Calculate and store specificity
    acc_spec <- c(acc_spec, specificity_raw(cell_type_table$bin_ct, cell_type_table$Accessibility))
  }
  
  
  # Calculate the mean specificity
  mean_spec <- mean(acc_spec)
  
  # Calculate and return the final results
  result <- mean_spec
  return(result)
}


dataset_name = "10X_multiome"
input_folder = paste0("TMPResults/",dataset_name,"/")
output_folder = paste0("TMPResults/",dataset_name,"/")

SEU_obj = readRDS(paste0(input_folder, "R_objects/processed_ATAC_seurat.rds"))
cell_type_table <- read.csv(file = paste0(input_folder,"cell_type_table.csv"),header = TRUE)


#### specificity
print("Computing specificity")

unique_conserved_associations <- read.csv(file = paste0(input_folder,"associations/unique_conserved_associations.csv"),header = TRUE)
GH_score <- read.csv(file = "TMPDATA/Genehancer/GeneHancer_AnnotSV_gene_association_scores_v5.15.txt", sep = "\t")


cell_types_names <- c("CD4+ T cells", "CD4+ T cells", "CD4+ T cells", "CD8+ T cells", "Monocytes","Monocytes", "NK cells", "Dendritic cells", " Dendritic cells", "Bcells")
gene_marker_names <- c("CCR7", "IL7R", "CD4","CD8A", "CD14", "MS4A7","GNLY", "FCER1A", "CST3", "MS4A1")

specificty_table <- data.frame(Cell_Type = cell_types_names, Marker = gene_marker_names)



## CD4 +
cell_type_list <-  c( "CD4 Naive")
print(cell_type_list)
CCR7_spec <- c(specificity_analysis(SEU = SEU_obj, cell_type_table, cell_type_list, gene_selected = "CCR7", connections = GH_score, elite=FALSE), 
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CCR7", connections = GH_score, elite=TRUE), 
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CCR7", connections = unique_conserved_associations))

IL7R_spec <- c(specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "IL7R", connections = GH_score, elite=FALSE), 
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "IL7R", connections = GH_score, elite=TRUE), 
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "IL7R", connections = unique_conserved_associations))
CD4_spec <- c(specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CD4", connections = GH_score, elite=FALSE), 
              specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CD4", connections = GH_score, elite=TRUE), 
              specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CD4", connections = unique_conserved_associations))


# CD8 +
cell_type_list <-  c( "CD8 Naive", "CD8 effector")
print(cell_type_list)
CD8A_spec <- c(specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CD8A", connections = GH_score, elite=FALSE), 
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CD8A", connections = GH_score, elite=TRUE), 
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CD8A", connections = unique_conserved_associations))

# CD14 + 
cell_type_list <-  c( "CD14+ Monocytes","CD16+ Monocytes")
print(cell_type_list)
CD14_spec <- c(specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CD14", connections = GH_score, elite=FALSE), 
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CD14", connections = GH_score, elite=TRUE), 
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CD14", connections = unique_conserved_associations))

cell_type_list <-  c("CD16+ Monocytes")
print(cell_type_list)
MS4A7_spec <- c(specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "MS4A7", connections = GH_score, elite=FALSE), 
                specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "MS4A7", connections = GH_score, elite=TRUE), 
                specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "MS4A7", connections = unique_conserved_associations))

#NK cells
cell_type_list <-  c( "NK dim", "NK bright")
print(cell_type_list)
GNLY_spec <- c(specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "GNLY", connections = GH_score, elite=FALSE), 
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "GNLY", connections = GH_score, elite=TRUE), 
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "GNLY", connections = unique_conserved_associations))

# dendritic
cell_type_list <-  c( "Dendritic cell")
print(cell_type_list)
FCER1A_spec <- c(specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "FCER1A", connections = GH_score, elite=FALSE), 
                 specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "FCER1A", connections = GH_score, elite=TRUE), 
                 specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "FCER1A", connections = unique_conserved_associations))

CST3_spec <- c(specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CST3", connections = GH_score, elite=FALSE), 
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CST3", connections = GH_score, elite=TRUE), 
               specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "CST3", connections = unique_conserved_associations))

#B cells
cell_type_list <-  c( "B cell progenitor", "pre-B cell")
print(cell_type_list)
MS4A1_spec <- c(specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "MS4A1", connections = GH_score, elite=FALSE), 
                specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "MS4A1", connections = GH_score, elite=TRUE), 
                specificity_analysis(SEU_obj, cell_type_table, cell_type_list, "MS4A1", connections = unique_conserved_associations))


numbers <- rbind(CCR7_spec, IL7R_spec, CD4_spec, CD8A_spec, CD14_spec, MS4A7_spec, GNLY_spec, FCER1A_spec, CST3_spec, MS4A1_spec)
numbers <- as.data.frame(numbers)
colnames(numbers) <- c("All_GH", "Elite_GH", "Conserved")

specificty_table <- cbind(specificty_table, numbers)

write.csv(x = specificty_table, file = paste0(output_folder, "specificty_table.csv"))
