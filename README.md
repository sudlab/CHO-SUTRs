# CHO SUTRs Code Repository

This repository contains the analysis code associated with Fernholz et al. (2026). "Synthetic 3′ Untranslated Regions Derived from Endogenous Motifs Enhance Protein Expression in Mammalian Cells".

The code is organized into four main pipelines, corresponding to the analyses performed in this study. 

## Repository Structure

```bash
CHO-SUTRs/
│
├── pipelines/
│   ├── pipeline_slamdunk_umis/
│   ├── pipeline_pA/
│   ├── pipeline_motif_analysis/
│   └── pipeline_library_seq/
│
├── env.yml
├── README.md
└── LICENSE
```

### Pipelines
Th bioinformatic pipelines used in our analyses are located in the /pipelines directory.

#### Pipeline 1 - pipeline_slamdunk_umis
Purpose: Analysis of 3' end mRNA SLAMseq data using SLAM-DUNK, including estimation of endogenous mRNA half-lives based on T-to-C conversion counts (Tcounts) in sequencing reads.

#### Pipeline 2 - pipeline_pA
Purpose: Identification of poly(A) site clusters from 3'-end SLAMseq Read 2 data and generation of 3' UTR annotations.

#### Pipeline 3 - pipeline_motif_analysis
Purpose: LASSO regression of endogenous mRNA stability and translation datasets, alongside de novo motif analysis using STREME, FIRE, and HOMER.

#### Pipeline 4 - pipeline_library_seq
Purpose: Quantification of synthetic 3' UTR sequences from SUTR library decay and translation screening assays.

### Running Pipelines
See the README within each pipeline directory for further details regarding dependencies, inputs, and execution.

### Computational Environment
The computational environment used for this project can be recreated using Conda.

To create the environment, run:
```bash
  conda create --name slam_env --file env.yml
```

Once created, the environment can be activated using:
```bash
  source activate slam_env
```





