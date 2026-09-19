#!/usr/bin/env nextflow
/*
 * TB Genomics Pipeline
 * QC -> trim -> assemble -> assembly QC -> contamination screen -> map ->
 * call variants -> TB-Profiler (lineage + resistance) -> phylogenomics ->
 * DIVA-candidate screen (BLAST vs BCG)
 *
 * Run a new sample by just adding its ENA accession (or local fastq path)
 * to samplesheet.csv and re-running the pipeline. Nothing else to edit.
 *
 * NOTE ON THE BCG REFERENCE (read this before changing it):
 * The BCG reference is downloaded by NUCLEOTIDE ACCESSION (AM408590), not
 * by a constructed genome-FTP URL. A previous manual run of this project
 * used a wrong, guessed FTP path that silently pointed to Yersinia pestis
 * (NC_003143.1) instead of M. bovis BCG Pasteur 1173P2 -- it went
 * undetected through an entire pan-genome analysis. The VERIFY_BCG_REF
 * process below exists specifically to catch that class of mistake before
 * it can happen again: it checks the header and sequence length against
 * the known published values (Brosch et al. 2007, PNAS) and hard-fails
 * the run if they don't match, rather than silently continuing.
 */

nextflow.enable.dsl = 2

// ---------------------- PARAMETERS ----------------------
params.samplesheet     = "samplesheet.csv"      // columns: sample,accession  (or sample,fastq_1,fastq_2)
params.outdir          = "results"
params.ref_fasta        = "data/h37rv_reference.fasta"
params.ref_gff          = "data/h37rv_annotation.gff"
params.kraken2_db       = "data/kraken2_db"
params.min_depth_af    = 10                     // depth threshold used for consensus masking
params.skip_kraken2    = false
params.skip_phylo      = false
params.skip_diva       = false

// BCG reference - identified by verified nucleotide accession, not a guessed URL
params.bcg_accession        = "AM408590"
params.bcg_expected_length  = 4374522           // Brosch et al. 2007 PNAS - sanity check target
params.diva_pident_min      = 90                // % identity threshold for "gene present in BCG"
params.diva_coverage_min    = 0.8               // fraction of gene length that must align

workflow {

    log.info """
     TB GENOMICS PIPELINE
     samplesheet : ${params.samplesheet}
     outdir      : ${params.outdir}
     reference   : ${params.ref_fasta}
     BCG ref     : accession ${params.bcg_accession} (verified against known genome length before use)
    """

    // ---------------------- INPUT CHANNEL ----------------------
    samples_ch = Channel
        .fromPath(params.samplesheet)
        .splitCsv(header: true)
        .map { row ->
            def sample = row.sample
            if (row.accession) {
                tuple(sample, row.accession, null, null)
            } else {
                tuple(sample, null, file(row.fastq_1), file(row.fastq_2))
            }
        }

    // 1. Download (only for rows that gave an accession)
    to_download = samples_ch.filter { it[1] != null }
    already_local = samples_ch.filter { it[1] == null }.map { s, acc, f1, f2 -> tuple(s, f1, f2) }

    DOWNLOAD(to_download)
    reads_ch = DOWNLOAD.out.mix(already_local)

    // 2. QC + trim
    FASTP(reads_ch)
    FASTQC(FASTP.out.trimmed)

    // 3. Optional contamination screen
    if (!params.skip_kraken2) {
        KRAKEN2(FASTP.out.trimmed)
    }

    // 4. Assembly + assembly QC
    ASSEMBLY(FASTP.out.trimmed)
    QUAST(ASSEMBLY.out.contigs)

    // 5. Map to H37Rv, call variants
    MAPPING(FASTP.out.trimmed)
    VARIANT_CALLING(MAPPING.out.bam)

    // 6. TB-Profiler: lineage + drug resistance
    TBPROFILER(FASTP.out.trimmed)
    TBPROFILER.out.json.collect().set { all_tbp_json }
    COLLATE_TBPROFILER(all_tbp_json)

    // 7. Consensus + phylogenomics across all samples in this run
    CONSENSUS(VARIANT_CALLING.out.vcf.join(MAPPING.out.bam))
    if (!params.skip_phylo) {
        CONSENSUS.out.fasta.collect().set { all_consensus }
        PHYLOGENY(all_consensus)
    }

    // 8. Annotate each isolate assembly (needed for the DIVA screen)
    ANNOTATE(ASSEMBLY.out.contigs)

    // 9. DIVA-candidate screen: which genes have no strong match in BCG
    if (!params.skip_diva) {
        VERIFY_BCG_REF()
        BCG_BLAST_DB(VERIFY_BCG_REF.out.fasta)
        DIVA_BLAST(ANNOTATE.out.ffn, BCG_BLAST_DB.out.db.first())
        DIVA_BLAST.out.candidates.map { sample, tsv -> tsv }.collect().set { all_diva }
        DIVA_SUMMARY(all_diva)
    }
}

// ============================================================
// PROCESSES
// ============================================================

process DOWNLOAD {
    tag "$sample"
    publishDir "${params.outdir}/raw_data", mode: 'copy'
    conda "bioconda::sra-tools=3.1.1"

    input:
    tuple val(sample), val(accession), val(dummy1), val(dummy2)

    output:
    tuple val(sample), path("${sample}_1.fastq.gz"), path("${sample}_2.fastq.gz")

    script:
    """
    prefetch ${accession}
    fasterq-dump ${accession} --split-files --threads ${task.cpus}

    # Only rename if the accession and sample name differ -- when they're
    # the same (as when the samplesheet just repeats the accession as the
    # sample name), 'mv' correctly refuses to rename a file to itself and
    # fails the whole process otherwise.
    if [ "${accession}" != "${sample}" ]; then
      mv ${accession}_1.fastq ${sample}_1.fastq
      mv ${accession}_2.fastq ${sample}_2.fastq
    fi

    gzip ${sample}_1.fastq ${sample}_2.fastq
    """
}

process FASTP {
    tag "$sample"
    publishDir "${params.outdir}/trimmed", mode: 'copy', pattern: "*.trimmed.fastq.gz"
    publishDir "${params.outdir}/fastp", mode: 'copy', pattern: "*.{json,html}"
    conda "bioconda::fastp=0.24.0"
    cpus 4

    input:
    tuple val(sample), path(r1), path(r2)

    output:
    tuple val(sample), path("${sample}_1.trimmed.fastq.gz"), path("${sample}_2.trimmed.fastq.gz"), emit: trimmed
    path "${sample}.json"
    path "${sample}.html"

    script:
    """
    fastp \\
      -i ${r1} -I ${r2} \\
      -o ${sample}_1.trimmed.fastq.gz -O ${sample}_2.trimmed.fastq.gz \\
      --cut_right --cut_right_window_size 4 --cut_right_mean_quality 20 \\
      --trim_tail1 10 --trim_tail2 10 \\
      --json ${sample}.json --html ${sample}.html \\
      --thread ${task.cpus}
    """
}

process FASTQC {
    tag "$sample"
    publishDir "${params.outdir}/fastqc_trimmed", mode: 'copy'
    conda "bioconda::fastqc=0.12.1"
    cpus 2

    input:
    tuple val(sample), path(r1), path(r2)

    output:
    path "*_fastqc.{zip,html}"

    script:
    """
    fastqc ${r1} ${r2} -o . -t ${task.cpus}
    """
}

process KRAKEN2 {
    tag "$sample"
    publishDir "${params.outdir}/kraken2", mode: 'copy'
    conda "bioconda::kraken2=2.1.3"
    cpus 8

    input:
    tuple val(sample), path(r1), path(r2)

    output:
    path "${sample}_report.txt"

    script:
    """
    kraken2 --db ${projectDir}/${params.kraken2_db} \\
      --paired ${r1} ${r2} \\
      --report ${sample}_report.txt \\
      --threads ${task.cpus} \\
      --output ${sample}_output.txt
    """
}

process ASSEMBLY {
    tag "$sample"
    publishDir "${params.outdir}/assembly", mode: 'copy'
    conda "bioconda::spades=4.0.0"
    cpus 8
    memory '16 GB'

    input:
    tuple val(sample), path(r1), path(r2)

    output:
    tuple val(sample), path("${sample}/contigs.fasta"), emit: contigs

    script:
    """
    spades.py -1 ${r1} -2 ${r2} -o ${sample} --isolate \\
      --threads ${task.cpus} --memory ${task.memory.toGiga()}
    """
}

process QUAST {
    tag "$sample"
    publishDir "${params.outdir}/quast", mode: 'copy'
    conda "bioconda::quast=5.2.0"
    cpus 4

    input:
    tuple val(sample), path(contigs)

    output:
    path "${sample}_quast/report.txt"

    script:
    """
    quast.py ${contigs} -r ${projectDir}/${params.ref_fasta} -g ${projectDir}/${params.ref_gff} \\
      -o ${sample}_quast --threads ${task.cpus}
    """
}

process MAPPING {
    tag "$sample"
    publishDir "${params.outdir}/mapping", mode: 'copy'
    conda "bioconda::bwa=0.7.18 bioconda::samtools=1.21"
    cpus 8

    input:
    tuple val(sample), path(r1), path(r2)

    output:
    tuple val(sample), path("${sample}.sorted.bam"), path("${sample}.sorted.bam.bai"), emit: bam

    script:
    """
    bwa mem -t ${task.cpus} ${projectDir}/${params.ref_fasta} ${r1} ${r2} \\
      | samtools sort -@ ${task.cpus} -o ${sample}.sorted.bam
    samtools index ${sample}.sorted.bam
    """
}

process VARIANT_CALLING {
    tag "$sample"
    publishDir "${params.outdir}/variants", mode: 'copy'
    conda "bioconda::bcftools=1.21"
    cpus 4

    input:
    tuple val(sample), path(bam), path(bai)

    output:
    tuple val(sample), path("${sample}.vcf.gz"), path("${sample}.vcf.gz.csi"), emit: vcf

    script:
    """
    bcftools mpileup -f ${projectDir}/${params.ref_fasta} ${bam} --threads ${task.cpus} \\
      | bcftools call -mv -Oz -o ${sample}.vcf.gz
    bcftools index ${sample}.vcf.gz
    """
}

process TBPROFILER {
    tag "$sample"
    publishDir "${params.outdir}/tbprofiler", mode: 'copy'
    // Pinned explicitly so this NEVER silently downgrades like it did manually
    // when a shared environment let the solver pick tb-profiler 2.5.0 from 2020.
    conda "bioconda::tb-profiler=6.6.6"
    cpus 8

    input:
    tuple val(sample), path(r1), path(r2)

    output:
    path "results/${sample}.results.json", emit: json
    path "results/${sample}.results.txt"

    script:
    """
    tb-profiler profile -1 ${r1} -2 ${r2} -p ${sample} -t ${task.cpus} --txt
    """
}

process COLLATE_TBPROFILER {
    publishDir "${params.outdir}/tbprofiler", mode: 'copy'
    conda "bioconda::tb-profiler=6.6.6"

    input:
    path json_files

    output:
    path "tbprofiler.txt"

    script:
    """
    mkdir -p results
    cp ${json_files} results/
    tb-profiler collate
    """
}

process CONSENSUS {
    tag "$sample"
    publishDir "${params.outdir}/consensus", mode: 'copy'
    conda "bioconda::bcftools=1.21 bioconda::bedtools=2.31.1"
    cpus 2

    input:
    tuple val(sample), path(vcf), path(vcf_index), path(bam), path(bai)

    output:
    path "${sample}.consensus.fasta", emit: fasta

    script:
    """
    bedtools genomecov -ibam ${bam} -bga | awk '\$4<${params.min_depth_af}' > ${sample}.lowcov.bed
    bcftools view -v snps ${vcf} -Oz -o ${sample}.snps_only.vcf.gz
    bcftools index ${sample}.snps_only.vcf.gz
    bcftools consensus -f ${projectDir}/${params.ref_fasta} -m ${sample}.lowcov.bed \\
      ${sample}.snps_only.vcf.gz > ${sample}.consensus.fasta
    sed -i "1s/.*/>${sample}/" ${sample}.consensus.fasta
    """
}

process PHYLOGENY {
    publishDir "${params.outdir}/phylogeny", mode: 'copy'
    conda "bioconda::snp-sites=2.5.1 bioconda::iqtree=2.3.6 bioconda::snp-dists=0.8.2"
    cpus 8

    input:
    path consensus_fastas

    output:
    path "tb_tree.treefile", optional: true
    path "snp_distance_matrix.tsv"

    script:
    """
    cat ${consensus_fastas} > all_samples.aln.fasta
    snp-sites -o core_snps.aln.fasta all_samples.aln.fasta
    snp-dists core_snps.aln.fasta > snp_distance_matrix.tsv

    N=\$(grep -c '>' all_samples.aln.fasta)
    if [ "\$N" -ge 4 ]; then
      iqtree -s core_snps.aln.fasta -st DNA -m GTR+G -bb 1000 -nt AUTO -pre tb_tree
    else
      iqtree -s core_snps.aln.fasta -st DNA -m GTR+G -nt AUTO -pre tb_tree
    fi
    """
}

process ANNOTATE {
    tag "$sample"
    publishDir { "${params.outdir}/annotation/${sample}" }, mode: 'copy'
    // Prokka, not Bakta: Bakta's GFF3+FASTA output was found to be silently
    // incompatible with Panaroo's pan-genome parser (an entire genome's
    // genes dropped with no error). Panaroo was abandoned in favour of
    // direct BLAST for the DIVA screen below, but Prokka is kept here since
    // it's the annotator this pipeline was actually validated against.
    conda "bioconda::prokka=1.14.6"
    cpus 8

    input:
    tuple val(sample), path(contigs)

    output:
    tuple val(sample), path("${sample}/${sample}.ffn"), emit: ffn

    script:
    """
    prokka --outdir ${sample} --prefix ${sample} --cpus ${task.cpus} \\
      --kingdom Bacteria ${contigs}
    """
}

process VERIFY_BCG_REF {
    publishDir "${params.outdir}/diva", mode: 'copy'
    conda "conda-forge::curl=8.9.1"

    output:
    path "bcg_reference.fasta", emit: fasta

    script:
    """
    curl -s "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=${params.bcg_accession}&rettype=fasta&retmode=text" \\
      -o bcg_reference.fasta

    HEADER=\$(head -1 bcg_reference.fasta)
    LENGTH=\$(grep -v '>' bcg_reference.fasta | tr -d '\\n' | wc -c)

    echo "Downloaded header: \$HEADER"
    echo "Downloaded length: \$LENGTH (expected ~${params.bcg_expected_length})"

    # Hard-fail rather than silently continuing with a wrong reference.
    # This check exists because a previous manual run used a guessed FTP
    # URL that silently pointed to Yersinia pestis instead of BCG.
    echo "\$HEADER" | grep -qi "bovis\\|BCG" || \\
      { echo "ERROR: downloaded reference does not mention 'bovis' or 'BCG' in its header. Aborting."; exit 1; }

    DIFF=\$(( LENGTH > ${params.bcg_expected_length} ? LENGTH - ${params.bcg_expected_length} : ${params.bcg_expected_length} - LENGTH ))
    if [ "\$DIFF" -gt 5000 ]; then
      echo "ERROR: downloaded sequence length (\$LENGTH) differs from expected (~${params.bcg_expected_length}) by more than 5000bp. Aborting."
      exit 1
    fi

    echo "BCG reference verified OK."
    """
}

process BCG_BLAST_DB {
    publishDir "${params.outdir}/diva", mode: 'copy'
    conda "bioconda::blast=2.16.0"

    input:
    path bcg_fasta

    output:
    path "bcg_db*", emit: db

    script:
    """
    makeblastdb -in ${bcg_fasta} -dbtype nucl -out bcg_db
    """
}

process DIVA_BLAST {
    tag "$sample"
    publishDir "${params.outdir}/diva", mode: 'copy'
    conda "bioconda::blast=2.16.0"
    cpus 4

    input:
    tuple val(sample), path(ffn)
    path db_files

    output:
    tuple val(sample), path("${sample}_vs_BCG.tsv"), emit: candidates

    script:
    """
    blastn -query ${ffn} -db bcg_db \\
      -outfmt "6 qseqid sseqid pident length qlen" \\
      -evalue 1e-10 -num_threads ${task.cpus} \\
      > ${sample}_vs_BCG.tsv
    """
}

process DIVA_SUMMARY {
    publishDir "${params.outdir}/diva", mode: 'copy'
    conda "conda-forge::python=3.11"

    input:
    path blast_results

    output:
    path "diva_candidates_summary.tsv"
    path "diva_candidates_genes.tsv"

    script:
    """
    #!/usr/bin/env python3
    import csv, glob

    with open("diva_candidates_summary.tsv", "w") as summary_out, \\
         open("diva_candidates_genes.tsv", "w") as genes_out:

        summary_out.write("sample\\ttotal_genes\\tmissing_genes\\tpct_missing\\n")
        genes_out.write("sample\\tgene_id\\n")

        for tsv in sorted(glob.glob("*_vs_BCG.tsv")):
            sample = tsv.replace("_vs_BCG.tsv", "")
            hit_genes = set()
            all_query_ids = set()
            with open(tsv) as f:
                for row in csv.reader(f, delimiter="\\t"):
                    qseqid, sseqid, pident, length, qlen = row
                    all_query_ids.add(qseqid)
                    if float(pident) > ${params.diva_pident_min} and int(length) > ${params.diva_coverage_min}*int(qlen):
                        hit_genes.add(qseqid)

            all_genes = all_query_ids  # every gene that was searched at all

            missing = all_genes - hit_genes
            pct = 100*len(missing)/len(all_genes) if all_genes else 0
            summary_out.write(f"{sample}\\t{len(all_genes)}\\t{len(missing)}\\t{pct:.1f}\\n")
            for g in sorted(missing):
                genes_out.write(f"{sample}\\t{g}\\n")
    """
}
