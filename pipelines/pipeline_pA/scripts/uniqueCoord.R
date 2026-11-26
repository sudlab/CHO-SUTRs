#libraries
library(tidyverse)
library("optparse")
library(ggplot2)

#set the working dir
setwd("pA_beds/")

#data import
bed_overlap <- read.delim('intersected.bed', sep='\t', 
                          col.names=c('chrom', 'start', 'end', 'norm_peakHeight', 
                                      'norm_peakSum', 'strand', 
                                      'overlapCount')) %>% 
  arrange(norm_peakHeight)


#density plot of norm_peakHeight values
height_distr <- ggplot(bed_overlap, aes(x=norm_peakHeight))+
  geom_density()+
  xlim(0,10)

## Get unique coords only ----
# filter for peaks in 2+ samples
# retain the max norm_peakHeight **if 2 coords are the same, picks first**
bed_out <- bed_overlap %>% filter(overlapCount>=2) %>% 
  select(chrom, start, end, norm_peakHeight, norm_peakSum, strand) %>%
  group_by(chrom, start, end, strand) %>% 
  slice_max(norm_peakHeight, with_ties = FALSE)

#write to file
#setwd(arguments$out_dir)
setwd("../UTRs")
write.table(bed_out, file='unique_clusters.bed', sep='\t', 
            quote=F, row.names=F, col.names = F)




