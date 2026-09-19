# TB Genomics Pipeline

An end-to-end Nextflow pipeline for *Mycobacterium tuberculosis* WGS analysis:

QC → trim → assemble → assembly QC → contamination screen → map to H37Rv →
call variants → TB-Profiler (lineage + drug resistance) → phylogenomics.

Every step runs in its own automatically-built, version-pinned conda
environment (via Nextflow's `conda` directive), so tools never silently
conflict or downgrade against each other the way they can in one shared
environment.

## One-time setup

```bash
# Nextflow itself
mamba create -n nextflow -c bioconda -c conda-forge nextflow -y
conda activate nextflow

# Reference genome + annotation (H37Rv)
mkdir -p data
wget -O data/h37rv_reference.fasta.gz \
  "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/195/955/GCF_000195955.2_ASM19595v2/GCF_000195955.2_ASM19595v2_genomic.fna.gz"
gunzip data/h37rv_reference.fasta.gz

wget -O data/h37rv_annotation.gff.gz \
  "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/195/955/GCF_000195955.2_ASM19595v2/GCF_000195955.2_ASM19595v2_genomic.gff.gz"
gunzip data/h37rv_annotation.gff.gz

# Kraken2 database (skip if you already have one from earlier in the project)
mkdir -p data/kraken2_db
wget -O data/kraken2_db/k2_standard_08.tar.gz \
  https://genome-idx.s3.amazonaws.com/kraken/k2_standard_08_GB_20260626.tar.gz
tar -xzvf data/kraken2_db/k2_standard_08.tar.gz -C data/kraken2_db
```

## Running a sample you just downloaded

You DON'T need to `wget` the fastq yourself anymore — the pipeline downloads
it for you. Just add a row to `samplesheet.csv` with the sample name and its
ENA/SRA accession:

```csv
sample,accession,fastq_1,fastq_2
ERR13193944,ERR13193944,,
MY_NEW_SAMPLE,ERR99999999,,
```

Then run:

```bash
nextflow run main.nf -resume
```

`-resume` is important — it skips every step that already completed
successfully for samples you've run before, and only processes the new one.
This is the single biggest advantage over doing it manually: adding one
sample no longer means re-running (or accidentally forgetting to re-run)
every prior step by hand.

## Running a sample from fastq files you already have

Leave `accession` blank and fill in the local paths instead:

```csv
sample,accession,fastq_1,fastq_2
MY_LOCAL_SAMPLE,,/path/to/reads_1.fastq.gz,/path/to/reads_2.fastq.gz
```

## Outputs

Everything lands under `results/`, one subfolder per pipeline stage
(`fastqc_trimmed/`, `assembly/`, `quast/`, `kraken2/`, `mapping/`,
`variants/`, `tbprofiler/`, `consensus/`, `phylogeny/`), plus
`results/pipeline_info/` with an interactive run report and timeline
(`report.html`) — useful for showing exactly how long each step took and
where compute time went.

- `results/tbprofiler/tbprofiler.txt` — combined lineage + resistance table
  across every sample run so far.
- `results/phylogeny/snp_distance_matrix.tsv` — pairwise SNP distances
  across every sample run so far (recomputed each run, across ALL samples
  in the samplesheet, not just new ones).
- `results/phylogeny/tb_tree.treefile` — ML tree (only built with bootstrap
  once you have 4+ samples; below that it still builds a tree, just without
  bootstrap support, since topology testing isn't meaningful below n=4).

## Useful flags

```bash
# Skip the (slow) Kraken2 contamination screen
nextflow run main.nf -resume --skip_kraken2

# Skip phylogenomics (e.g. while still adding samples one at a time)
nextflow run main.nf -resume --skip_phylo

# Point at a different reference or database
nextflow run main.nf -resume --ref_fasta data/other_ref.fasta
```

## Phase 6: DIVA-candidate screen (genes absent from BCG)

This is now automated too, using **direct BLAST**, not de novo pan-genome
clustering. Panaroo (a pan-genome tool) was tried first and abandoned for
two independent reasons, both worth knowing if you extend this pipeline:

1. Panaroo's clustering algorithm is built for genomes with real
   evolutionary divergence. BCG is >99% identical to *M. tuberculosis*, so
   its genes got silently absorbed into the isolates' gene-family clusters
   during paralog-collapsing, rather than tracked as a separate
   presence/absence entry — every isolate showed "0 core genes," which
   isn't real biology.
2. Draft short-read assemblies (150–600 contigs) are too fragmented for
   reliable core-genome clustering against a closed reference in general,
   independent of the BCG-specific issue above.

Direct BLAST (`DIVA_BLAST` / `DIVA_SUMMARY` processes) sidesteps both
problems: each isolate's genes are searched against BCG directly, no
clustering algorithm involved. A gene is a DIVA candidate if it has no
strong BLAST hit (default: <90% identity or <80% coverage) against BCG.

**A hard-won lesson baked into `VERIFY_BCG_REF`:** an earlier manual run
of this project downloaded the BCG reference from a guessed NCBI FTP URL
that actually pointed to *Yersinia pestis* (accession `NC_003143.1`), not
BCG. It went completely undetected through an entire pan-genome analysis
and cost real debugging time before being caught. This pipeline instead
downloads BCG by its specific, verified nucleotide accession (`AM408590`)
and automatically checks the header text and sequence length against the
published genome (Brosch et al. 2007, PNAS: 4,374,522 bp) before using it
— the run hard-fails with a clear error if either check doesn't match,
rather than silently continuing with a wrong genome.

Outputs land in `results/diva/`:
- `diva_candidates_summary.tsv` — one row per sample: total genes searched,
  how many had no strong BCG match, and the percentage.
- `diva_candidates_genes.tsv` — the actual candidate gene IDs per sample.
  Cross-reference these against each sample's `annotation/${sample}/${sample}.tsv`
  (Prokka's own gene-product table) to see what the candidates actually are.

Expect roughly 3–5% of genes per isolate to come back as candidates. In
this project's own three-sample run, that list included the entire RD1
locus (ESAT-6, CFP-10, PPE68, PE35, EccD1, EspJ/EspK) — the actual,
real-world genomic basis of clinically-used IGRA TB blood tests
(QuantiFERON-TB, T-SPOT.TB). Finding it independently from raw reads is a
strong sanity check that the pipeline is working correctly.

Turn this step off with `--skip_diva` if you just want the core WGS
pipeline (useful while iterating on new samples one at a time).

## Extending the pipeline

Each stage is a separate Nextflow `process` in `main.nf` — to add a new
step (e.g. spoligotyping, a different variant caller, structural variant
calling with Delly), copy the shape of an existing process (tag, conda
directive with pinned tool version, input/output channels, script block)
and wire its output into the `workflow` block.
