# Sex-Specific Transcriptomic Alterations in Alzheimer's Disease

## Project Overview

A bulk RNA-sequencing analysis pipeline developed to
investigate sex-associated transcriptional differences
in Alzheimer's disease dementia (ADD) using human
postmortem frontal cortex tissue.

The analysis integrates differential gene expression,
functional enrichment, co-expression network analysis,
and regulatory network analysis to characterize
sex-dependent molecular alterations in Alzheimer's disease.

## Study Design

The final study cohort comprises 113 individuals across
four sex-specific diagnostic groups:

| Diagnostic Group | Sample Size |
| --- | ---: |
| Cognitively unimpaired females | 33 |
| Alzheimer's disease dementia females | 27 |
| Cognitively unimpaired males | 26 |
| Alzheimer's disease dementia males | 27 |
| **Total** | **113** |

## Analysis Workflow

1. Raw-read quality assessment and preprocessing
2. Reference genome indexing and STAR alignment
3. Gene-level count matrix generation
4. Transcriptomic sex verification
5. Clinical metadata and sample-level quality assessment
6. Sample selection and gene expression filtering
7. Covariate-adjusted differential expression analysis
8. Pathway and cell-type marker enrichment
9. Magnitude of transcriptional dysregulation
10. Multiscale gene co-expression network analysis
11. Weighted key driver analysis

## Computational Methods

| Analysis | Tools and Packages |
| --- | --- |
| Read quality assessment | FastQC, MultiQC |
| Read preprocessing | fastp |
| Alignment and quantification | STAR |
| Expression normalization and QC | edgeR |
| Differential expression | DESeq2 |
| Functional enrichment | ReactomePA |
| Cell-type marker enrichment | bc3net |
| Statistical modeling | limma |
| Co-expression network analysis | MEGENA |
| Module eigengene analysis | WGCNA |
| Key driver analysis | Mergeomics |
| Data visualization | ggplot2, pheatmap |
| High-performance computing | Linux, Bash, Slurm |
| Environment management | Conda |

## Differential Expression Analysis

Four pairwise comparisons are performed:

- ADD versus CU in females
- ADD versus CU in males
- Females versus males within ADD
- Females versus males within CU

Differential expression models are adjusted for age
at death, post-mortem interval (PMI), and RNA integrity
number (RIN).

## Repository Structure

```text
sex-specific-alzheimers-rnaseq/
├── environments/
│   ├── preprocessing.yml
│   └── analysis.yml
├── raw_fastq/
├── references/
├── scripts/
│   ├── 01_read_preprocessing.sh
│   ├── 02_STAR_alignment.sh
│   ├── 03_create_count_matrix.R
│   ├── 04_sex_check.Rmd
│   ├── 05_metadata_and_quality_assessment.Rmd
│   ├── 06_create_expression_object.Rmd
│   ├── 07_sex_stratified_DEGs.Rmd
│   ├── 08_functional_enrichment.Rmd
│   ├── 09_magnitude_of_dysregulation.Rmd
│   ├── 10_MEGENA_network_analysis.Rmd
│   ├── 11_key_driver_analysis.Rmd
│   └── config.R
├── .gitignore
└── README.md
```

## Reference Resources

Reference genome information, gene annotations, curated
gene sets, and regulatory network resources are
documented in [references/README.md](references/README.md).

## Software Environments

Separate Conda environments are provided for sequencing
preprocessing and downstream transcriptomic analysis.

- [Preprocessing environment](environments/preprocessing.yml)
- [Analysis environment](environments/analysis.yml)

## Pipeline Execution

### Environment Setup

Create and activate the preprocessing environment:

```bash
mamba env create -f environments/preprocessing.yml
conda activate rnaseq_preprocessing
```

### Read Preprocessing

Submit the preprocessing workflow on a Slurm-based HPC system:

```bash
sbatch scripts/01_read_preprocessing.sh raw_fastq filtered_reads
```

The workflow includes:

- Raw-read quality assessment using FastQC.
- Paired-end read preprocessing using fastp.
- Post-filtering quality assessment using FastQC.
- Integrated quality reporting using MultiQC.

### Pipeline Validation

The read preprocessing workflow was successfully tested
on the Arizona State University Sol HPC cluster using
two paired-end human frontal cortex RNA-seq samples.

All expected filtered FASTQ files, FastQC reports,
fastp reports, and MultiQC reports were generated
successfully.

Full-cohort scalability and downstream workflow
validation are ongoing.

## Data Availability

The RNA-seq data associated with this study are available
through Synapse under controlled access.

Researchers may request access through Synapse, subject
to the applicable data access requirements.

Synapse accession: syn52781933

Individual-level clinical metadata and sequencing data
are not distributed with this repository.


## Author

Sidra Aslam, PhD

Bioinformatics | Computational Biology | Transcriptomics
