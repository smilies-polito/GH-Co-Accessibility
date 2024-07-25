library(dplyr)
library(tidyr)
library(rtracklayer)
library(ggplot2)
conns <- readRDS("TMPDATA/conns_10k_Multiome_X")
gff <- readGFF("TMPDATA/Genehancer/GeneHancer_v5.15.gff")
GH_element <- read.csv(file = "TMPDATA/Genehancer/GeneHancer_AnnotSV_elements_v5.15.txt", sep = "\t")
GH_score <- read.csv(file = "TMPDATA/Genehancer/GeneHancer_AnnotSV_gene_association_scores_v5.15.txt", sep = "\t")

# CREATE POSITION ChN_POS_POS
elements_coordinates <- gff %>% select(seqid, start,end,genehancer_id,connected_gene) %>% unite(position, seqid,start,end, sep = "_")

#define positions 
conns_enh <- conns %>%  select(Peak1) %>% separate(Peak1, into=c("chr", "start", "end"),remove = FALSE)
conns_enh$start <- as.numeric(conns_enh$start)
conns_enh$end <- as.numeric(conns_enh$end)

conns_prom <- conns %>%  select(Peak2) %>% separate(Peak2, into=c("chr", "start", "end"),remove = FALSE)
conns_prom$start <- as.numeric(conns_prom$start)
conns_prom$end <- as.numeric(conns_prom$end)

peak_enh_ranges <- GRanges(
  seqnames = conns_enh$chr,
  ranges = IRanges(start = conns_enh$start, end  = conns_enh$end, ),
  names = conns_enh$Peak1
)

peak_prom_ranges <- GRanges(
  seqnames = conns_prom$chr,
  ranges = IRanges(start = conns_prom$start, end  = conns_prom$end, ),
  names = conns_prom$Peak2
)

GH_GRange <- GRanges(seqnames = gff$seqid, ranges =IRanges(start= gff$start , end= gff$end, id = gff$genehancer_id, gene= gff$connected_gene) )
overlap_enh_gh <- findOverlaps(peak_enh_ranges, GH_GRange)

overlaps_df <- data.frame(
  enhd_peaks = peak_enh_ranges[subjectHits(overlap_enh_gh)]$names,
  GH = GH_GRange[subjectHits(overlap_enh_gh)]$id
)
enh_GH_df <- overlaps_df[!duplicated(overlaps_df$enhd_peaks),]

element_counts_df <- overlaps_df %>%
  group_by(GH) %>%
  summarize(count = n()) 



ggplot(element_counts_df) + geom_density(aes(x=count)) 


# DEFINING TSS 
refseq_anno <-  rtracklayer::readGFF("TMPDATA/hg38/GCF_000001405.39_GRCh38.p13_genomic.gtf.gz")
chr2acc <- read.csv("TMPDATA/hg38/chr2acc.txt", sep = "\t")

refseq_gene_anno <- refseq_anno[refseq_anno$seqid %in% chr2acc$Accession.version,]
refseq_gene_anno$seqid <- as.factor(as.character(refseq_gene_anno$seqid))
levels(refseq_gene_anno$seqid) <- chr2acc$X.Chromosome
refseq_gene_anno$seqid <- paste0("chr", refseq_gene_anno$seqid)
refseq_gene_anno <- refseq_gene_anno[refseq_gene_anno$type == "gene",]
#refseq_gene_anno <- refseq_gene_anno[refseq_gene_anno$gene_biotype %in% c("protein_coding"),]

refseq_gene_anno <- refseq_gene_anno[refseq_gene_anno$gene_id %in% GH_score$symbol,]

gene_GR <- GRanges(seqnames = refseq_gene_anno$seqid,
                  ranges = IRanges(start = refseq_gene_anno$start, end  = refseq_gene_anno$end, ),
                  names = refseq_gene_anno$gene_id)

#select from GH_score only the genes of which we have reference annotation

GH_score_subset <- GH_score %>% filter(symbol %in% refseq_gene_anno$gene_id)  %>% left_join(TSS_df, by  = c("symbol"= "names")) %>%  
                                left_join(GH_element %>%  select(chr,element_start,element_end, GHid), by = ("GHid"="GHid")) %>%
                                separate(position, into=c("chr_gene", "start_gene", "end_gene"),remove = FALSE) %>%  mutate(start_gene = as.numeric(start_gene), end_gene = as.numeric(end_gene)) 
GH_score_subset <- GH_score_subset %>% mutate(chr= paste0("chr",chr))

GH_1 <- GRanges(
  seqnames = GH_score_subset$chr_gene,
  ranges = IRanges(start = GH_score_subset$start_gene, end  = GH_score_subset$end_gene)
)

GH_2 <- GRanges(
  seqnames = GH_score_subset$chr,
  ranges = IRanges(start = GH_score_subset$element_start, end  = GH_score_subset$element_end)
)

distance_gene_GH <- as_tibble(x = distance(GH_2,GH_1)) %>%  mutate(id = GH_score_subset$association) #%>% filter(value != NA) %>%  mutate(value = as.numeric(value))
ggplot(distance_gene_GH) + geom_density(aes(x=value)) +  ggplot2::xlim(0, 1000000) +  geom_vline(xintercept = c(30000,50000), color="red") #%>%  geom_vline(xintercept = 50000)



TSS_GR <- resize(gene_GR,width = 2,fix = "start")
TSS_df <- as.data.frame(TSS_GR) %>%  unite(position, seqnames,start,end, sep = "_") %>%  select(position,names)
tss_overlap <- findOverlaps(TSS_GR,GH_GRange)
tss_overlaps_df <- data.frame(
  TSS = TSS_GR[queryHits(tss_overlap)]$names,
  GH = GH_GRange[subjectHits(tss_overlap)]$id
)


TSS_enlarged_GR <- promoters(TSS_GR, upstream=2000, downstream=1)
gene_tss_overlap <- findOverlaps(TSS_enlarged_GR,peak_prom_ranges)

gene_tss_df <- data.frame(
  prom_peaks = peak_prom_ranges[subjectHits(gene_tss_overlap)]$names,
  Gene = TSS_enlarged_GR[queryHits(gene_tss_overlap)]$names
)

geme_tss_df <- gene_tss_df[unique()]

promoter <- GH_element[GH_element$regulatory_element_type %in% c("Promoter","Promoter/Enhancer"),]$GHid
promoter_link <- GH_score[GH_score$GHid %in% promoter,] 


gene_tss_df <- gene_tss_df[!duplicated(gene_tss_df$prom_peaks),]

conns_1 <- conns %>% left_join(gene_tss_df, by = c("Peak2"="prom_peaks"))
conns_1 <- conns_1 %>%  left_join(enh_GH_df, by = c("Peak1"="enhd_peaks"))

conns_1 <- conns_1[!is.na(conns_1$Gene),]

conns_1 <- conns_1 %>%  unite(association, GH,Gene, sep = "_",remove = FALSE)
GH_score <- GH_score %>%  unite(association, GHid,symbol,sep = "_", remove=FALSE)

GH_score[GH_score$association %in% conns_1$association,]
conns_1[conns_1$association %in% GH_score$association,]



############
input_folder = paste0("TMPResults/",dataset_name,"/")
input_folder = paste0("TMPResults/",dataset_name,"/")
conns <- readRDS("TMPDATA/conns_10k_Multiome_X")

peaks_gene_df <- read.csv(file = paste0(input_folder,"peaks_associations/peaks_to_gene.csv"),header = TRUE)
peaks_GH_df <- read.csv(file = paste0(input_folder,"peaks_associations/peaks_to_GH.csv"),header = TRUE)

conns <- conns %>%filter(coaccess >0)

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
write.csv(x = peaks_GH_df, file = paste0(output_folder, "associations/unique_conserved_associations.csv"), row.names = FALSE)


##############



ggplot(information_per_association) + geom_density(aes(x=mean_coaccess)) + geom_density(data = information_per_association %>% filter(is_elite == 1),aes(x=mean_coaccess, color = "red")) #+ geom_density(data = conserved_associations, aes(x=coaccess, color= "red"))# +  ggplot2::xlim(0, 1000000) +  geom_vline(xintercept = c(30000,50000), color="red") #%>%  geom_vline(xintercept = 50000)

ggplot(conserved_associations) + geom_density(aes(x=coaccess)) # +  ggplot2::xlim(0, 1000000) +  geom_vline(xintercept = c(30000,50000), color="red") #%>%  geom_vline(xintercept = 50000)

###########



gene_GHs <- unique_conserved_associations %>% filter(symbol == "CD14")
my_list <- sample(c(0, 1:20), 27, replace = TRUE)
gene_GHs <- gene_GHs %>%  mutate(Conserved = my_list)


gene_GHs_2 <- unique_conserved_associations %>% filter(symbol == "CD4")
my_list <- sample(c(0, 1:20), dim(gene_GHs_2)[1], replace = TRUE)
gene_GHs_2 <- gene_GHs_2 %>%  mutate(Conserved = my_list)

final <- rbind(gene_GHs,gene_GHs_2)

for (i in 1:nrow(unique_conserved_associations)){
  print(i)
}
gene <- unique_conserved_associations[i,]$symbol
gene <- unique_conserved_associations[i,]$GHid



