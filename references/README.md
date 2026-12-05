mkdir -p references

cd references

# Download human reference genome
wget https://ftp.ensembl.org/pub/release-99/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz

# Download gene annotation
wget https://ftp.ensembl.org/pub/release-99/gtf/homo_sapiens/Homo_sapiens.GRCh38.99.gtf.gz

# Decompress reference files
gunzip Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz
gunzip Homo_sapiens.GRCh38.99.gtf.gz

## GENCODE Annotation for Downstream Analysis

GENCODE human release 49 (GRCh38.p14) is used for
downstream gene annotation, gene biotype classification,
chromosome identification, and gene symbol mapping.

Source: https://www.gencodegenes.org/human/release_49.html

### Download the annotation

Run the following commands from the repository root:

```bash
mkdir -p references

wget -P references/ \
    https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/gencode.v49.basic.annotation.gtf.gz
```

### Generate the gene annotation RDS file

The GTF annotation is imported using the Bioconductor
package `rtracklayer`. Gene-level features are extracted
and converted into a structured annotation table.

```r
library(rtracklayer)

gtf <- import(
    "references/gencode.v49.basic.annotation.gtf.gz"
)

genes <- gtf[gtf$type == "gene"]

annotation <- data.frame(
    ENSEMBL = sub("\\.[0-9]+$", "", genes$gene_id),
    SYMBOL = genes$gene_name,
    GENETYPE = genes$gene_type,
    CHR = as.character(seqnames(genes)),
    stringsAsFactors = FALSE
)

annotation <- unique(annotation)

stopifnot(!anyDuplicated(annotation$ENSEMBL))

saveRDS(
    annotation,
    "references/gencode_v49_annotation.rds"
)
```

The generated RDS file is required for transcriptomic
sex verification and downstream gene filtering.

The original GTF and generated annotation files are
not distributed with this repository.

