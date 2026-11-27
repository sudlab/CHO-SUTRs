# pipeline_pA

This pipeline is used to annotate 3' UTRs using QuantSeq Read 2 data from QuantSeq FWD library prep kit (Lexogen).
The pipeline takes BAM files as input and identifies polyA sites across samples. These sites are filtered, clustered, and assocaited with the closest coding sequence to generate 3' UTR annotations.
The pipeline also compares the identified polyA sites with existing gene annotations and generates FASTA files containing the sequences of the newly annotated 3' UTRs.

## Inputs needed      
1. BAM files generated from QuantSeq Read 2 data. 
The files must be present in the working directory where the pipeline is run.
2. Genome reference
The reference genome FASTA file used for read alignment and sequence extraction.
3. Genome annotation
GTF annotation file containing gene, CDS, exon, 5' UTR and 3' UTR annotations.
4. Transcript-to-gene map
A file showing the gene IDS with their associated transcript IDs. One line per transcript ID.
5. Genome sizes
File containing contig sizes.
6. 3' UTR BED file
A BED file containing annotated 3' UTR coordinates, used to extract sequences surrounding existing UTR ends.

The pipeline configuration file pipeline.yml.

## The pipeline outputs the different files/directories
Outputs by directory:

#### initial_filtering/
BAM files generated during the initial filtering steps.  

* [X]_filtered.bam
BAM files containing reads with mapping quality score of 255.  
* [X]_filtered.filtered.bam
Indexed BAM files after removing polyA sites associated with internal priming. 

#### pA_beds/
* [X].bed
BED file containing the polyA sites identified and clustered for each sample.
*intersected.bed
Merged BED file containing polyA sites from all samples, with an additional count indicating their occurrence across samples.

#### UTRs/
Intermediate and final BED/GTF files used to generate new 3' UTR annotations.
* unique_clustered.bed
BED file of polyA clsutes after filtering for present in more than one sample, removal of redundant coordinates, and retaining the meximum normalized peak height.
* longest_cds.bed
BED file containing the longest CDS entry per gene.
* transcripts.bed
BED file containing all transcripts, with transcript IDs used as names. 
* annotated_three_utrs_transcripts.bed
BED file containing existing 3' UTR annotations with transcript IDs as names.
* annotated_three_utrs_[genes|transcripts].bed
BED file containing existing 3' UTR annotations, with gene IDs or transcript IDs as names.
* longest_cds_exons.gtf
GTF file containing existing 3' UTR annotations with transcript IDs as names.
* all_exons.gtf
GTF file containing all CDS entries from the original annotation.
* [X]_filtered.bed
BED files containing polyA clusters after filtering and conversion into UTR coordinates.
* new_three_utrs_highest.bed and new_three_utrs_highest_exons.bed
Final BED files containing newly annotated 3' UTRs, generated using different coordinate definitions.
3' UTR coordinates start at the end of the sop codon of the longest CDS per gene and end at the polyA site or start at the beginning of the last exon of the longest CDS per gene and end at the polyA site, respectively.
* new_three_utrs_highest.fasta and new_three_utrs_highest_exons.fasta
FASTA sequences extracted from the reference genome for the new BED files. Sequences are extracted using strand-specific coordinates.

#### genic_v_intergenic/
Contains files counting the overlap between polyA clusters and genic regions.
* genic_regions.bed
BED file containing gene coordinates extracted from GTF annotation.
* [X]_count.txt or [X]_counts.txt
Files containing the number of polyA clusters or newly annotated UTRs overlapping genic and intergenic regions.
The first value corresponds to the number of entries overlapping genic regions and the second corresponds to not overlapping genic. 

#### nt_UTRends/
Contains FASTA files of sequences surrounding the ends of existing and newly annotated 3' UTRs.
* [X].fasta
FASTA files containing sequences extending 60 bp on either side of the 3' UTR end.
* original_utr_ends.fasta
FASTA file containing sequences extending 60 bp on either side of the original 3' UTR annotations. 
The sequences are extracted from the reference genome using strand-specific coordinates.

## Requirements

On top of the default CGAT setup, the pipeline requires the following
* Software:
    - samtools (v1.14)
    - bedtools (v2.30)
    - CGAT tools (cgat gtf2gtf and cgat gff2bed)

## Configuration
The pipeline requires a configured :file: `pipeline.yml` file.

Make a directory with your project name.
Configure the pipeline with `python [path_to_repo]/pipeline_pA.py config`.
A pipeline.log and pipeline.yml file(s) will be added to your new directory.
Modify the pipeline.yml according to your project.

The scripts associated with the pipeline must be available in the scripts/ directory relative to the pipeline script.

## Pipeline use
Run the pipeline with `python [path_to_repo]/pipeline_pA.py make full -v5`.



