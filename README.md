# CHO SUTRs Code Repository

This repository contains the analysis code associated with Fernholz et al. (2026). "Synthetic 3′ Untranslated Regions Derived from Endogenous Motifs Enhance Protein Expression in Mammalian Cells".

The code is organized into four main pipelines, corresponding to the analyses performed in this study. 

## Repository Structure

### Pipelines
Th bioinformatic pipelines used in our analyses are located in the /pipelines directory.

#### Pipeline 1 - pipeline_slamdunk_umis
Purpose: Analysis of 3' end mRNA SLAMseq data using SLAM-DUNK, including estimation of endogenous mRNA half-lives based on T-to-C (Tcounts) in sequencing reads.

#### Pipeline 2 - pipeline_pA
Purpose: For inferring poly(A) site clusters from 3' end SLAMseq Read2 data to generate 3' UTR annotations.

#### Pipeline 3 - pipeline_motif_analysis
Purpose: For LASSO regression of endogenous stability and translation datasets and de novo motif analysis with STREME, FIRE, and HOMER.

#### Pipeline 4 - pipeline_library_seq
Purpose: For quantification of synthetic 3' UTR sequences from SUTR library decay and translation screening assays.

## Running Pipelines
See the README within each pipeline for further details regarding dependencies, inputs, and execution.

Install the computational environment used for this project.

```bash
  conda create --name slam_env --file env.yml
```




