# TB Genomics Pipeline

Nextflow pipeline for *Mycobacterium tuberculosis* WGS analysis: QC → trim →
assemble → assembly QC → contamination screen → map to H37Rv → call variants
→ TB-Profiler (lineage + drug resistance) → phylogenomics → DIVA-candidate
screen (BLAST vs BCG).

## Setup

```bash
# Nextflow
mamba create -n nextflow -c bioconda -c conda-forge nextflow -y
conda activate nextflow

# H37Rv reference + annotation
mkdir -p data
wget -O data/h37rv_reference.fasta.gz \
  "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/195/955/GCF_000195955.2_ASM19595v2/GCF_000195955.2_ASM19595v2_genomic.fna.gz"
gunzip data/h37rv_reference.fasta.gz
bwa index data/h37rv_reference.fasta

wget -O data/h37rv_annotation.gff.gz \
  "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/195/955/GCF_000195955.2_ASM19595v2/GCF_000195955.2_ASM19595v2_genomic.gff.gz"
gunzip data/h37rv_annotation.gff.gz

# Kraken2 database
mkdir -p data/kraken2_db
wget -O data/kraken2_db/k2_standard_08.tar.gz \
  https://genome-idx.s3.amazonaws.com/kraken/k2_standard_08_GB_20260626.tar.gz
tar -xzvf data/kraken2_db/k2_standard_08.tar.gz -C data/kraken2_db
```

BCG reference is downloaded automatically by the pipeline (accession
`AM408590`, verified against known genome length before use).

## Samplesheet

Add a row per sample to `samplesheet.csv`. Either give an accession
(auto-downloads):

```csv
sample,accession,fastq_1,fastq_2
ERR13193944,ERR13193944,,
```

or local fastq paths:

```csv
sample,accession,fastq_1,fastq_2
MY_SAMPLE,,/path/to/reads_1.fastq.gz,/path/to/reads_2.fastq.gz
```

## Run

```bash
nextflow run main.nf -resume
```

`-resume` skips anything already completed — adding a new sample only
processes that sample, not the whole sheet again.

## Outputs

All under `results/`:

| Path | Contents |
|---|---|
| `results/tbprofiler/tbprofiler.txt` | Lineage + drug resistance, all samples |
| `results/phylogeny/snp_distance_matrix.tsv` | Pairwise SNP distances |
| `results/phylogeny/tb_tree.treefile` | ML tree |
| `results/diva/diva_candidates_summary.tsv` | % genes absent from BCG per sample |
| `results/diva/diva_candidates_genes.tsv` | Candidate gene IDs |
| `results/quast/*/report.txt` | Assembly QC per sample |
| `results/pipeline_info/report.html` | Run timing/resource report |

## Useful flags

```bash
nextflow run main.nf -resume --skip_kraken2   # skip contamination screen
nextflow run main.nf -resume --skip_phylo     # skip phylogenomics
nextflow run main.nf -resume --skip_diva      # skip DIVA screen
```
