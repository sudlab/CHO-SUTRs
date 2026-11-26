## libraries
library(tidyverse)
library(ggplot2)
library(rtracklayer)
library(Biostrings)
library(data.table)
library(optparse)

#Options parser
option_list = list(
  make_option(c("-g", "--gtf_path"),
              type="character",
              dest = "gtf_path",
              help="full path directory of gtf file"),
  make_option(c("-f", "--genome_path"),
              type="character",
              dest = "genome_path",
              help="full path directory of genome file"),
  make_option(c("-t", "--tx2gene"),
              type="character",
              dest = "tx2gene",
              help="full path to tx2gene")
  
)

arguments <- parse_args(OptionParser(option_list = option_list))

setwd("./UTRs/")

## Data import  ----------------------------------------------
# gtf file of exons from longest cds
exon_longest_gtf <- import(con = "longest_cds_exons.gtf")
exon_longest_gtf_df <- as.data.frame(exon_longest_gtf)

#  gtf file of exons for all cds
exon_gtf <- import(con = "all_exons.gtf")
exon_gtf_df <- as.data.frame(exon_gtf)

# gtf file
gtf <- import(con=arguments$gtf_path)
gtf_df <- as.data.frame(gtf)

# all transcripts
transcripts <- read.delim("transcripts.bed", 
           sep ='\t',
           header = F,
           col.names = c("seqnames", "start", "end", "transcript_id", "score", "strand"))

# old 3' utrs with transcript_ids
annot_utrs_transcripts <-
  read.delim(
    "annotated_three_utrs_transcripts.bed",
    sep = '\t',
    header = F,
    col.names = c("seqnames", "start", "end", "transcript_id", "score", "strand")
  ) %>% arrange(seqnames, start)

# new utrs
three_utrs <-
  read.delim(
    "unique_clusters_filtered.bed",
    sep = '\t',
    header = F,
    col.names = c("seqnames", "start", "end", "transcript_id", "score", "strand")
  ) %>% arrange(seqnames, start)



# transcript 2 gene map w tr lengths
tx2gene <- read.delim(arguments$tx2gene)
tx2gene <- tx2gene %>% 
  dplyr::rename(transcript_id=transcript_stable_id, gene_id=gene_stable_id) %>% 
  select(gene_id, transcript_id)

## Longest UTR per transcript ----------------------------------------
' Get the longest UTR per transcript:
1. select the UTR with highest norm_peakHeight
2. merging annotated utrs with new utrs
3. get the longest utr per transcript'

# 3 utrs with the highest norm_peakheight
three_utrs_highest <- three_utrs %>% 
  group_by(transcript_id) %>% 
  slice_max(score) %>% 
  transmute(seqnames, start, end, transcript_id, score, strand) %>%
  transform(score=0)

# get transcripts with longest utrs between old and new
long_utrs <- annot_utrs_transcripts %>% 
  rbind(three_utrs_highest) %>% 
  mutate(utr_len=end-start) %>%
  group_by(transcript_id) %>% 
  slice_max(utr_len) %>%
  arrange(seqnames, start) %>% 
  distinct() %>% 
  select(!last_col())

# UTRs mutliple tr per gene
write.table(long_utrs, file="../new_three_utrs_highest.bed", sep='\t', row.names=F,
            col.names = F, quote = F)


## Longest UTR per transcript with start coordinate = last exon -------------
' Change the start coordinates of the longest UTRs to the last exon of CDS. 
  1. If the UTR is an existing UTR, use the last exon of the associated CDS.
  2. If the UTR is a new UTR uses the last exon of the longest CDS.'

# last exon of transcripts
last_exon <- exon_gtf_df %>% 
  group_by(transcript_id) %>% 
  slice_max(as.numeric(exon_number)) %>% 
  mutate(exon_start = case_when(strand=="+"~start,
                                strand=="-"~end)) %>%
  transmute(transcript_id, strand, exon_start)

#change the start coordinates of utrs to last exon start
long_utrs_exons <- long_utrs %>% inner_join(last_exon) %>% 
  transform(start = if_else(condition = strand=="+", true=exon_start,
                            false=start),
            end = if_else(condition = strand=="-", true=exon_start,
                          false=end)) %>% 
  transform(start = if_else(condition = strand=="+", true=start -1,
                            false=as.numeric(start))) %>% 
  select(!last_col())


#write to table
write.table(long_utrs_exons, file="../new_three_utrs_highest_exons.bed", sep='\t', 
            row.names = F, col.names = F, quote = F)

## Bed to Fasta ---------------------------------------------------
# criGri fasta file
fasta = readDNAStringSet(arguments$genome_path)

# get the sequences of the UTRs in the bed files
cmd1 <- "bedtools getfasta -s -fi fasta -bed merged_utrs" 
merged_utrs_fa <- fread(cmd1)

cmd2 <- "bedtools getfasta -s -fi fasta -bed merged_utrs_exons" 
merged_utrs_exons_fa <- fread(cmd2)


