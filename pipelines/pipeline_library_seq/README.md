
In this pipeline:

PART ONE (QC)

  - runs fastqc on untrimmed and trimmed reads,
  - process reads using cuatdapt, if trimming active.

PART TWO

  - merges paired end reads,
  - deduplicates UMIs,
  - counts spike-in in each sample, if present, using bowtie2 aligner,
  - profiles motif content in synthetic UTRs and counts them.
  - reports can be generated

PART THREE - analysis to select SUTRs

  - calculate estimated half-life or TE values for SUTRs
  - rank SUTRs by half-life or TE

See Run pipeline to generate reports of the different parts.

# Inputs

- Trimmed or untrimmed fastq files with UMIs on read1
Input reads must be present in the cwd with suffix ".fastq.[1|2].gz"
Pipeline expects inputs to have the following structure:
experiment_condition_Replicate.fastq.[1|2].gz, for example,
stability_12h_R1.fastq[1|2].gz

- If a spike-in sequence has been used, a fasta file of the spike-in sequence

- A list of motifs present in sequenced reads.

See pipeline.yml to specify inputs and for more options/requirements.
To get yml and log : python path/to/pipeline/pipeline_library_seq.py config

# Run pipeline

* Run QC 

Run FastQC and render MultiQC report by running:
python [path_to_repo]/pipeline_library_seq.py make renderMultiqc -v5
To run only on untrimmed reads, run renderMultiqc first with option trimming 0 
in pipeline.yml.
MultiQC must be deleted/renamed when running again renderMultiqc after changing 
trimming to 1 (active).

* Run PART TWO

Run the pipeline with python [path_to_repo]/pipeline_library_seq.py make parttwo -v5.

Run the reports render (after doing full): python [path_to_repo]/pipeline_library_seq.py make report_parttwo -v5

* Run PART THREE

Perform analysis to select SUTRs following PART TWO.

# Outputs
PART ONE (QC)
- number total reads before merge [PREFIX].nreads
- number total reads after trimming  trimming.dir/[PREFIX].second.nreads
PART TWO
- spikein bowtie2 index 
- fastq's with extracted UMIs in extractedUMIs.dir
- mergedReads.dir 
  Merged paired reads [PREFIX].merged_fail.gz, further fragmented in   
  several fragments [PREFIX].merged.fastq.1.fragment
  Read failing merging are outputted in [PREFIX].merged_fail.gz, stats on
  failed reads is assessed in [PREFIX]..merged_failed_stats.txt
  You'll find log of the merge in mergedReads.dir/[PREFIX].log and a log
  of the alignments in  mergedReads.dir/[PREFIX].align.log
- motifContent.dir
    - [PREFIX].merged.*.failed.tsv
    List of reads failing UTR profiling, contains read name and log of fail
    - [PREFIX].merged.*.sutrcontent.tsv, list of profiled sUTRs
    Also log and stats used in reports.
- sutrCounts.dir
  Directory containing counts per sUTRs
    - [PREFIX]_sUTR_counts.tsv
    - [PREFIX]_stats.txt
- reportsPipeline.dir/
  Two reports are generate by report_parttwo: reportpipeline.html and reportMotifContents.html
PART THREE
- ranked_sutrs_stability.tsv
- ranked_sutrs_translation.tsv
