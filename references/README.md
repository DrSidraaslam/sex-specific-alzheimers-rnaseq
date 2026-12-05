
# Reference Resources

This directory contains external reference resources
required for the RNA-seq analysis pipeline.

## Human Reference Genome and Gene Annotation

- Genome assembly: GRCh38
- Annotation: Ensembl release 99
- Source: https://ftp.ensembl.org/pub/release-99/

## GENCODE Annotation

- Release: GENCODE v49
- Annotation type: Basic gene annotation
- Source: https://www.gencodegenes.org/human/release_49.html
- Required file: gencode_v49_annotation.rds

## Cell-Type Marker Genes

- Source: Mathys et al. (2019)
- Required file: marker.txt

## Synaptic Gene Set

- Source: https://www.syngoportal.org/
- Required file: SynGO_genes.txt

## Mitochondrial Gene Set

- Source: https://www.broadinstitute.org/mitocarta
- Required file: MitoCarta_genes.txt

## Frontal Cortex Regulatory Network

- Source: https://mergeomics.research.idre.ucla.edu/
- Required file: frontal_cortex_bayesian_network.txt

## Reference Preparation

Large reference files and generated STAR genome indices
are not distributed with this repository.

Reference resources must be prepared before running
the corresponding analysis scripts.
