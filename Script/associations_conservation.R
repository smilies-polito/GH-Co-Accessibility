library(dplyr)
library(tidyr)

dataset_name = "10X_multiome"
input_folder = paste0("TMPResults/",dataset_name,"/")
output_folder = paste0("TMPResults/",dataset_name,"/")
conns <- read.csv(file=paste0(input_folder,"connections/connection_table.csv"))
GH_score <- read.csv(file = "TMPDATA/Genehancer/GeneHancer_AnnotSV_gene_association_scores_v5.15.txt", sep = "\t")

peaks_gene_df <- read.csv(file = paste0(input_folder,"peaks_associations/peaks_to_gene.csv"),header = TRUE)
peaks_GH_df <- read.csv(file = paste0(input_folder,"peaks_associations/peaks_to_GH.csv"),header = TRUE)


conns_translated <- conns %>% left_join(peaks_GH_df, by = c("Peak1"="peaks")) %>%  left_join(peaks_gene_df, by = c("Peak2"="peaks"))

conns_translated <- conns_translated %>%  filter(!is.na(Gene), !is.na(GH)) %>% unite(association, GH,Gene, sep = "_",remove = FALSE)
GH_score <- GH_score %>%  unite(association, GHid,symbol,sep = "_", remove=FALSE)

conserved_associations <- conns_translated[conns_translated$association %in% GH_score$association,]
unique_conserved_associations <- GH_score[GH_score$association %in% conns_translated$association,]

information_per_association <- conserved_associations %>%   
  group_by(association) %>%
  summarise(mean_coaccess = mean(coaccess))

information_per_association <- information_per_association %>%  
  left_join(unique_conserved_associations, by = c("association"="association"))

write.csv(x = conserved_associations, file = paste0(output_folder, "associations/conserved_associations.csv"), row.names = FALSE)
write.csv(x = information_per_association, file = paste0(output_folder, "associations/unique_conserved_associations.csv"), row.names = FALSE)


