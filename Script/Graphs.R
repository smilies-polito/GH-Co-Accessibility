
dataset_name = "10X_multiome"
input_folder = paste0("TMPResults/",dataset_name,"/")
output_folder = paste0("TMPResults/",dataset_name,"/")
conns <- read.csv(file=paste0(input_folder,"connections/connection_table.csv"))
number_of_conns <- dim(conns)[1]
print(paste0("Number of connections ", number_of_conns))


conns_nozero <- conns[conns$coacces > 0, ]
number_of_conns_zero <- dim(conns_nozero)[1]
print(paste0("Number of connections ", number_of_conns_zero))

conserved_associations <- read.csv(file = paste0(input_folder,"associations/conserved_associations.csv"),header = TRUE)

unique_conserved_associations <- read.csv(file = paste0(input_folder,"associations/unique_conserved_associations.csv"),header = TRUE)


