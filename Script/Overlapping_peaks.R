library(cicero)
library(data.table)
library(Matrix)
library(monocle3)
library(cicero)
library(dplyr)
library(tidyr)
library(ggplot2)
library(rtracklayer)


dataset_name = "10X_multiome"
input_folder = paste0("TMPDATA/",dataset_name,"/")
output_folder = paste0("TMPResults/",dataset_name,"/")

gff <- readGFF("TMPDATA/Genehancer/GeneHancer_v5.15.gff")
GH_element <- read.csv(file = "TMPDATA/Genehancer/GeneHancer_AnnotSV_elements_v5.15.txt", sep = "\t")
GH_score <- read.csv(file = "TMPDATA/Genehancer/GeneHancer_AnnotSV_gene_association_scores_v5.15.txt", sep = "\t")

GH_GRange <- GRanges(seqnames = gff$seqid, ranges =IRanges(start= gff$start , end= gff$end, id = gff$genehancer_id, gene= gff$connected_gene) )

features <- read.delim(paste0(input_folder, "features.tsv"), header=FALSE)
peaks <- features[features$V3 == "Peaks",]
peaks$V1 <- gsub("-","_",peaks$V1)
peaks$V1 <- gsub(":","_",peaks$V1)
peaks$V2 <- gsub("-","_",peaks$V2)
peaks$V2 <- gsub(":","_",peaks$V2)

# create peaks Granges
peak_ranges <- GRanges(
  seqnames = peaks$V4,
  ranges = IRanges(start = peaks$V5, end  = peaks$V6, ),
  names = peaks$V1
)

#overlap peaks with GH elements
overlap_peaks_gh <- findOverlaps(peak_ranges, GH_GRange)

overlaps_df <- data.frame(
  peaks = peak_ranges[queryHits(overlap_peaks_gh)]$names,
  GH = GH_GRange[subjectHits(overlap_peaks_gh)]$id
)
#set each peak to overlap only on GH element
peaks_GH_df <- overlaps_df[!duplicated(overlaps_df$peaks),]


### Genomic regions 

# DEFINING TSS 
refseq_anno <-  rtracklayer::readGFF("TMPDATA/hg38/GCF_000001405.39_GRCh38.p13_genomic.gtf.gz")
chr2acc <- read.csv("TMPDATA/hg38/chr2acc.txt", sep = "\t")

refseq_gene_anno <- refseq_anno[refseq_anno$seqid %in% chr2acc$Accession.version,]
refseq_gene_anno$seqid <- as.factor(as.character(refseq_gene_anno$seqid))
levels(refseq_gene_anno$seqid) <- chr2acc$X.Chromosome
refseq_gene_anno$seqid <- paste0("chr", refseq_gene_anno$seqid)
refseq_gene_anno <- refseq_gene_anno[refseq_gene_anno$type == "gene",]
#refseq_gene_anno <- refseq_gene_anno[refseq_gene_anno$gene_biotype %in% c("protein_coding"),]

#select only genes which are also in GH
refseq_gene_anno <- refseq_gene_anno[refseq_gene_anno$gene_id %in% GH_score$symbol,]

gene_GR <- GRanges(seqnames = refseq_gene_anno$seqid,
                   ranges = IRanges(start = refseq_gene_anno$start, end  = refseq_gene_anno$end, ),
                   strand = refseq_gene_anno$strand,
                   names = refseq_gene_anno$gene_id)
TSS_enlarged_GR <- promoters(gene_GR, upstream=2000, downstream=200)


gene_tss_overlap <- findOverlaps(TSS_enlarged_GR,peak_ranges)

# peaks to gene promoters associations
peaks_gene_df <- data.frame(
  peaks = peak_ranges[subjectHits(gene_tss_overlap)]$names,
  Gene = TSS_enlarged_GR[queryHits(gene_tss_overlap)]$names
)
peaks_gene_df <- peaks_gene_df[!duplicated(peaks_gene_df$peaks),]


write.csv(x = peaks_gene_df, file = paste0(output_folder, "peaks_associations/peaks_to_gene.csv"), row.names = FALSE)
write.csv(x = peaks_GH_df, file = paste0(output_folder, "peaks_associations/peaks_to_GH.csv"), row.names = FALSE)
#######






