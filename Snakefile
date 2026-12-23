EMAIL = "kstachel@uci.edu"

onstart:
   shell("mail -s 'STARTED' {EMAIL} < {log}")

onsuccess:
   shell("mail -s 'DONE' {EMAIL} < {log}")

onerror:
   shell("mail -s 'ERROR' {EMAIL} < {log}")

# ATAC-seq Snakemake Workflow
# This workflow automates quality control, trimming, alignment, filtering, deduplication, chromosome filtering, and peak calling for ATAC-seq data.

import os
import glob

# Load configuration file
configfile: "config.yaml"

# Directory and file paths from config
OUTPUT_DIR = config["output_dir"]           # Directory containing FASTQ files
FASTQ_DIR = config["fastq_dir"]           # Directory containing FASTQ files
TRIMMED_DIR = config["trimmed_dir"]       # Directory for trimmed FASTQ files
BOWTIE2_DIR = config["bowtie2_dir"]       # Directory for Bowtie2 alignment outputs
BEDTOOLS_DIR = config["bedtools_dir"]       # Directory for Bedtools outputs
MACS2_DIR = config["macs2_dir"]           # Directory for MACS2 peak calling outputs
FASTQC_DIR = config["fastqc_dir"]         # Directory for FastQC outputs
ADAPTERS = config["adapters"]             # Adapter file for Trimmomatic
BOWTIE2_INDEX = config["bowtie2_index"]   # Bowtie2 index basename
BLACKLIST = config["blacklist"]           # Blacklist regions file
PICARD_JAR = config["picard_jar"]         # Picard tools jar file
TRIMMOMATIC_JAR = config["trimmomatic"]   # Trimmomatic jar file
BEDGRAPH_TO_BIGWIG = config["bedgraph_to_bigwig"]  # Path to bedGraphToBigWig executable

# Analysis configuration (regulatory element annotation and plots)
ANALYSIS_DIR = "results/analysis"
ANNOTATION_DIR = f"{ANALYSIS_DIR}/annotations"
DONUT_DIR = f"{ANALYSIS_DIR}/donut_plots"
PROMOTER_DIR = f"{ANALYSIS_DIR}/promoter"
ANALYSIS_GTF = config.get("analysis_gtf", "data/hg38.knownGene.gtf.gz")
MOORE_CCRE_BED = config.get("moore_cre_bed", "")
ENCODE_CCRE_BED = config.get("encode_cre_bed", "")
PROMOTER_WINDOW = int(config.get("promoter_window", 1000))

# Sample names from the paired FASTQs (*_1.fq.gz)
def get_samples():
    # Detect samples based on trimmed FASTQ files
    r1_files = glob.glob(os.path.join(FASTQ_DIR, "*_1.fq.gz"))
    samples = [os.path.basename(f).replace("_1.fq.gz", "") for f in r1_files]
    # Exclude any sample named 'all_samples'
    samples = [s for s in samples if s != "all_samples"]
    return samples

SAMPLES = get_samples()

ANALYSIS_EXTRA = []
if MOORE_CCRE_BED:
    ANALYSIS_EXTRA = expand(f"{DONUT_DIR}/{{sample}}_C.png", sample=SAMPLES)


# Final target: MACS2 peak files for all samples
rule all:
    input:
        expand(f"{MACS2_DIR}/{{sample}}_macs2_treat_pileup.bw", sample=SAMPLES),
        expand(f"{BOWTIE2_DIR}/{{sample}}_cleaned.bam", sample=SAMPLES),
        expand(f"{BEDTOOLS_DIR}/{{sample}}_bedGraph.bedGraph", sample=SAMPLES),
        f"{OUTPUT_DIR}/multiqc_report.html",
        f"{BEDTOOLS_DIR}/all_samples_regions_coverage.tsv",
        expand(f"{DONUT_DIR}/{{sample}}_A.png", sample=SAMPLES),
        expand(f"{DONUT_DIR}/{{sample}}_B.png", sample=SAMPLES),
        expand(f"{PROMOTER_DIR}/{{sample}}_promoter_peaks.tsv", sample=SAMPLES),
        *ANALYSIS_EXTRA
        

rule fastqc:
    input:
        r1 = f"{FASTQ_DIR}/{{sample}}_1.fq.gz",
        r2 = f"{FASTQ_DIR}/{{sample}}_2.fq.gz"
    output:
        r1_html = f"{FASTQC_DIR}/{{sample}}_1_fastqc.html",
        r1_zip = f"{FASTQC_DIR}/{{sample}}_1_fastqc.zip",
        r2_html = f"{FASTQC_DIR}/{{sample}}_2_fastqc.html",
        r2_zip = f"{FASTQC_DIR}/{{sample}}_2_fastqc.zip"
    benchmark:
        "benchmarks/fastqc/{sample}.tsv"
    params:
        outdir = FASTQC_DIR
    threads: 4
    shell:
        """
        module load fastqc/0.11.9
        mkdir -p {params.outdir}
        fastqc -t {threads} {input.r1} {input.r2} -o {params.outdir}
        module unload fastqc/0.11.9
        """

rule trimmomatic:
    input:
        r1 = f"{FASTQ_DIR}/{{sample}}_1.fq.gz",
        r2 = f"{FASTQ_DIR}/{{sample}}_2.fq.gz"
    output:
        r1_paired = temp(f"{TRIMMED_DIR}/{{sample}}_trimmed_1P.fq.gz"),
        r1_unpaired = temp(f"{TRIMMED_DIR}/{{sample}}_trimmed_1U.fq.gz"),
        r2_paired = temp(f"{TRIMMED_DIR}/{{sample}}_trimmed_2P.fq.gz"),
        r2_unpaired = temp(f"{TRIMMED_DIR}/{{sample}}_trimmed_2U.fq.gz")
    benchmark:
        "benchmarks/trimmomatic/{sample}.tsv"
    params:
        adapters = ADAPTERS,
        outdir = TRIMMED_DIR,
        jar = TRIMMOMATIC_JAR,
        trimmed = f"{TRIMMED_DIR}/{{sample}}_trimmed.fq.gz",
        summary = f"{TRIMMED_DIR}/{{sample}}_summary.txt"
    threads: 4
    resources:
        mem_mb = 24000
    shell:
        """
        java -jar {params.jar} PE -threads {threads} -phred33 \
        -baseout {params.trimmed} \
        -summary {params.summary} \
        {input.r1} \
        {input.r2} \
        ILLUMINACLIP:{params.adapters}:2:30:10 \
        SLIDINGWINDOW:4:20 \
        MINLEN:20
        """


rule bowtie2_align:
    input:
        trimmed_1p = f"{TRIMMED_DIR}/{{sample}}_trimmed_1P.fq.gz",
        trimmed_2p = f"{TRIMMED_DIR}/{{sample}}_trimmed_2P.fq.gz"
    output:
        bam = temp(f"{BOWTIE2_DIR}/{{sample}}_bowtie2.bam"),
        log = f"{BOWTIE2_DIR}/{{sample}}_alignment.log"
    benchmark:
        "benchmarks/bowtie2_align/{sample}.tsv"
    threads: 8
    params:
        index = BOWTIE2_INDEX
    resources:
        mem_mb = 48000
    shell:
        """
        module load bowtie2/2.4.1
        module load samtools/1.10
        mkdir -p {BOWTIE2_DIR}
        bowtie2 --phred33 --threads {threads} --dovetail --maxins 2000 \
        -x {params.index} -1 {input.trimmed_1p} -2 {input.trimmed_2p} \
        2> {output.log} | samtools view -@ {threads} -bhF 4 -f 2 -q 30 > {output.bam}
        module unload bowtie2/2.4.1
        module unload samtools/1.10
        """


# Remove reads overlapping blacklist regions and sort BAM
rule samtools_filter_sort:
    input:
        bam = f"{BOWTIE2_DIR}/{{sample}}_bowtie2.bam",
        blacklist = BLACKLIST
    output:
        sorted_bam = temp(f"{BOWTIE2_DIR}/{{sample}}_noexclu.sorted.bam")
    benchmark:
        "benchmarks/samtools_filter_sort/{sample}.tsv"
    threads: 8
    resources:
        mem_mb = 48000
    shell:
        """
        module load bedtools2/2.30.0
        module load samtools/1.10
        bedtools intersect -v -abam {input.bam} -b {input.blacklist} | \
        samtools sort -@ {threads} -o {output.sorted_bam}
        module unload bedtools2/2.30.0
        module unload samtools/1.10
        """


# Remove duplicate reads and index BAM using Picard
rule picard_dedup_index:
    input:
        sorted_bam = f"{BOWTIE2_DIR}/{{sample}}_noexclu.sorted.bam"
    output:
        dedup_bam = temp(f"{BOWTIE2_DIR}/{{sample}}_dedup_reads.bam"),
        metrics = f"{BOWTIE2_DIR}/{{sample}}_metrics.txt",
        dedup_bam_index = temp(f"{BOWTIE2_DIR}/{{sample}}_dedup_reads.bam.bai")
    benchmark:
        "benchmarks/picard_dedup_index/{sample}.tsv"
    params:
        picard_jar = PICARD_JAR
    threads: 2
    resources:
        mem_mb = 16000
    shell:
        """
        module load samtools/1.10
        module load picard-tools/2.27.1
        java -Xmx12g -jar {params.picard_jar} MarkDuplicates \
        INPUT={input.sorted_bam} OUTPUT={output.dedup_bam} METRICS_FILE={output.metrics} REMOVE_DUPLICATES=True
        samtools index {output.dedup_bam}
        module unload samtools/1.10
        module unload picard-tools/2.27.1
        """


# Filter BAM to retain only standard chromosomes and index
rule bam_chr_filter:
    input:
        dedup_bam = f"{BOWTIE2_DIR}/{{sample}}_dedup_reads.bam"
    output:
        cleaned_bam = f"{BOWTIE2_DIR}/{{sample}}_cleaned.bam",
        cleaned_bam_index = f"{BOWTIE2_DIR}/{{sample}}_cleaned.bam.bai"
    benchmark:
        "benchmarks/bam_chr_filter/{sample}.tsv"
    threads: 8
    resources:
        mem_mb = 48000
    shell:
        """
        module load samtools/1.10
        samtools view -@ {threads} -b {input.dedup_bam} \
        chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 \
        chr17 chr18 chr19 chr20 chr21 chr22 chrX > {output.cleaned_bam}
        samtools index {output.cleaned_bam}
        module unload samtools/1.10
        """


rule macs2:
    input:
        cleaned_bam = f"{BOWTIE2_DIR}/{{sample}}_cleaned.bam"
    output:
        peaks = f"{MACS2_DIR}/{{sample}}_macs2_peaks.narrowPeak",
        bedgraph = f"{MACS2_DIR}/{{sample}}_macs2_treat_pileup.bdg"
    benchmark:
        "benchmarks/macs2/{sample}.tsv"
    params:
        outdir = MACS2_DIR,
        organism = config["organism"]
    threads: 1
    resources:
        mem_mb = 48000
    shell:
        """
        module load macs/2.2.7.1
        macs2 callpeak -t {input.cleaned_bam} \
        -p 0.01 -g {params.organism} -f BAMPE --nomodel --nolambda -B --keep-dup all --call-summits \
        -n {wildcards.sample}_macs2 --outdir {params.outdir}
        echo DONE
        module unload macs/2.2.7.1
        """


# Generate coverage table for each sample with logging
rule coverage_table:
    input:
        bedgraph = f"{BEDTOOLS_DIR}/{{sample}}_bedGraph.bedGraph",
        regions = config["regions_bed"]
    output:
        table = f"{BEDTOOLS_DIR}/{{sample}}_regions_coverage.tsv"
    benchmark:
        "benchmarks/coverage_table/{sample}.tsv"
    log:
        out = f"logs/bedtools_genomecov/coverage_table-{{sample}}.out",
        err = f"logs/bedtools_genomecov/coverage_table-{{sample}}.err"
    params:
        script = "src/coverage_table.py"
    threads: 1
    resources:
        cpus = 1,
        partition = "standard",
        account = "sbsandme_lab",
        mem_mb = 48000
    shell:
        """
        python {params.script} --bedgraph {input.bedgraph} --regions {input.regions} --output {output.table} > {log.out} 2> {log.err}
        """

# Compile all per-sample coverage tables into one file
rule coverage_table_all_samples:
    input:
        tables = expand(f"{BEDTOOLS_DIR}/{{sample}}_regions_coverage.tsv", sample=SAMPLES)
    output:
        all_table = f"{BEDTOOLS_DIR}/all_samples_regions_coverage.tsv"
    benchmark:
        "benchmarks/coverage_table_all_samples/coverage_table_all_samples.tsv"
    run:
        import pandas as pd
        dfs = []
        for fn in input.tables:
            df = pd.read_csv(fn, sep='\t')
            sample = fn.split('/')[-1].split('_regions_coverage.tsv')[0]
            df.insert(0, 'sample', sample)
            dfs.append(df)
        pd.concat(dfs).to_csv(output.all_table, sep='\t', index=False)

## Convert MACS2 bedGraph to bigWig
rule bedgraphtobigwig:
    input:
        bedgraph = f"{MACS2_DIR}/{{sample}}_macs2_treat_pileup.bdg"
    output:
        bigwig = f"{MACS2_DIR}/{{sample}}_macs2_treat_pileup.bw"
    benchmark:
        "benchmarks/bedgraphtobigwig/{sample}.tsv"
    params:
        chrom_sizes = config["chrom_sizes"],  # Add chrom_sizes to config.yaml
        bedgraph_to_bigwig = BEDGRAPH_TO_BIGWIG  # Path to bedGraphToBigWig executable
    threads: 2
    shell:
        """
        {params.bedgraph_to_bigwig} {input.bedgraph} {params.chrom_sizes} {output.bigwig}
        """

rule multiqc:
    input:
        expand(f"{FASTQC_DIR}/{{sample}}_1_fastqc.html", sample=SAMPLES),
        expand(f"{BOWTIE2_DIR}/{{sample}}_alignment.log", sample=SAMPLES)
    output:
        report = f"{OUTPUT_DIR}/multiqc_report.html"
    benchmark:
        "benchmarks/multiqc/multiqc.tsv"
    threads: 2
    resources:
        mem_mb = 4000,
        cpus = 2,
        partition = "standard",
        account = "sbsandme_lab"
    shell:
        """
        rm multiqc_report.html || true
        rm -rf multiqc_data || true
        module load singularity/3.11.3
        singularity run /dfs9/ucightf-lab/kstachel/TOOLS/multiqc-1.20.sif multiqc {FASTQC_DIR} {BOWTIE2_DIR} -o {OUTPUT_DIR}
        module unload singularity/3.11.3
        """


# Robust and clear bedtools_genomecov rule
rule bedtools_genomecov:
    input:
        cleaned_bam = f"{BOWTIE2_DIR}/{{sample}}_cleaned.bam"
    output:
        bedgraph = f"{BEDTOOLS_DIR}/{{sample}}_bedGraph.bedGraph",
        scale_factor = f"{BEDTOOLS_DIR}/{{sample}}_scale_factor.txt",
        versions = f"{BEDTOOLS_DIR}/{{sample}}_versions.txt"
    benchmark:
        "benchmarks/bedtools_genomecov/{sample}.tsv"
    log:
        out = f"logs/bedtools_genomecov/bedtools_genomecov-sample={{sample}}.out",
        err = f"logs/bedtools_genomecov/bedtools_genomecov-sample={{sample}}.err"
    params:
        effective = lambda wildcards: config.get('effective_genome_size'),
        sif = lambda wildcards: config.get('deeptools_sif', 'deeptools-3.5.1.sif')
    threads: 4
    resources:
        mem_mb = 8000
    shell:
        r'''
        set -euo pipefail

        mkdir -p {BEDTOOLS_DIR}

        # Ensure the Singularity image exists
        if [[ ! -f "{params.sif}" ]]; then
            echo "ERROR: Singularity image {params.sif} not found. Place the image or set config.yaml:deeptools_sif" >&2
            exit 1
        fi

        # Use bamCoverage from the Singularity image with RPGC normalization
        if [[ -z "{params.effective}" ]]; then
            echo "ERROR: effective_genome_size not set in config.yaml" >&2
            exit 1
        fi

        singularity exec {params.sif} \
            bamCoverage -b {input.cleaned_bam} \
            --outFileFormat bedgraph \
            --binSize 1 \
            --normalizeUsing RPGC \
            --effectiveGenomeSize {params.effective} \
            --numberOfProcessors {threads} \
            -o {output.bedgraph}

        # Record the normalization/scale info
        echo "normalization: RPGC" > {output.scale_factor}
        echo "effective_genome_size: {params.effective}" >> {output.scale_factor}

        # Record versions (from inside the container)
        echo "bedtools_genomecov:" > {output.versions}
        echo "    deeptools: $(singularity exec {params.sif} bamCoverage --version 2>&1 | head -n1)" >> {output.versions}
        '''

rule quarto_report:
    input:
        "results/250909_0925Bio-02_SmitQ_ATACseq_report.qmd"
    output:
        "results/250909_0925Bio-02_SmitQ_ATACseq_report.html"
    benchmark:
        "benchmarks/quarto_report/quarto_report.tsv"
    threads: 1
    shell:
        """
        """

    # ---------- Regulatory element annotation & plots ----------

rule prepare_gtf_features:
    input:
        gtf = ANALYSIS_GTF
    output:
        transcripts = f"{ANNOTATION_DIR}/transcripts.bed",
        exons = f"{ANNOTATION_DIR}/exons.bed",
        utr5 = f"{ANNOTATION_DIR}/five_prime_utr.bed",
        utr3 = f"{ANNOTATION_DIR}/three_prime_utr.bed",
        utr = f"{ANNOTATION_DIR}/utr.bed",
        noncoding = f"{ANNOTATION_DIR}/noncoding_transcripts.bed",
        tss = f"{ANNOTATION_DIR}/tss_1bp.bed",
        promoter = f"{ANNOTATION_DIR}/promoter_{PROMOTER_WINDOW}bp.bed"
    benchmark:
        "benchmarks/prepare_gtf_features/prepare_gtf_features.tsv"
    input:
        script = "src/gtf_to_feature_beds.py"
    params:
        outdir = ANNOTATION_DIR,
        promoter_window = PROMOTER_WINDOW
    shell:
        r"""
        mkdir -p {params.outdir}
        python src/gtf_to_feature_beds.py \
          --gtf {input.gtf} \
          --outdir {params.outdir} \
          --promoter-window {params.promoter_window}
                # Ensure BED outputs are sorted for downstream bedtools operations
                sort -k1,1 -k2,2n {params.outdir}/transcripts.bed -o {params.outdir}/transcripts.bed.sorted || true
                mv {params.outdir}/transcripts.bed.sorted {params.outdir}/transcripts.bed || true
                sort -k1,1 -k2,2n {params.outdir}/exons.bed -o {params.outdir}/exons.bed.sorted || true
                mv {params.outdir}/exons.bed.sorted {params.outdir}/exons.bed || true
                sort -k1,1 -k2,2n {params.outdir}/five_prime_utr.bed -o {params.outdir}/five_prime_utr.bed.sorted || true
                mv {params.outdir}/five_prime_utr.bed.sorted {params.outdir}/five_prime_utr.bed || true
                sort -k1,1 -k2,2n {params.outdir}/three_prime_utr.bed -o {params.outdir}/three_prime_utr.bed.sorted || true
                mv {params.outdir}/three_prime_utr.bed.sorted {params.outdir}/three_prime_utr.bed || true
                sort -k1,1 -k2,2n {params.outdir}/utr.bed -o {params.outdir}/utr.bed.sorted || true
                mv {params.outdir}/utr.bed.sorted {params.outdir}/utr.bed || true
                sort -k1,1 -k2,2n {params.outdir}/noncoding_transcripts.bed -o {params.outdir}/noncoding_transcripts.bed.sorted || true
                mv {params.outdir}/noncoding_transcripts.bed.sorted {params.outdir}/noncoding_transcripts.bed || true
                sort -k1,1 -k2,2n {params.outdir}/tss_1bp.bed -o {params.outdir}/tss_1bp.bed.sorted || true
                mv {params.outdir}/tss_1bp.bed.sorted {params.outdir}/tss_1bp.bed || true
                sort -k1,1 -k2,2n {params.outdir}/promoter_{params.promoter_window}bp.bed -o {params.outdir}/promoter_{params.promoter_window}bp.bed.sorted || true
                mv {params.outdir}/promoter_{params.promoter_window}bp.bed.sorted {params.outdir}/promoter_{params.promoter_window}bp.bed || true
                """

rule annotate_peaks_ab:
    input:
        peaks = f"{MACS2_DIR}/{{sample}}_macs2_peaks.narrowPeak",
        transcripts = f"{ANNOTATION_DIR}/transcripts.bed",
        exons = f"{ANNOTATION_DIR}/exons.bed",
        utr5 = f"{ANNOTATION_DIR}/five_prime_utr.bed",
        utr3 = f"{ANNOTATION_DIR}/three_prime_utr.bed",
        utr = f"{ANNOTATION_DIR}/utr.bed",
        noncoding = f"{ANNOTATION_DIR}/noncoding_transcripts.bed",
        tss = f"{ANNOTATION_DIR}/tss_1bp.bed",
        promoter = f"{ANNOTATION_DIR}/promoter_{PROMOTER_WINDOW}bp.bed"
    output:
        A = f"{ANNOTATION_DIR}/{{sample}}_A.tsv",
        B = f"{ANNOTATION_DIR}/{{sample}}_B.tsv"
    benchmark:
        "benchmarks/annotate_peaks_ab/{sample}.tsv"
    input:
        script = "src/annotate_peaks.py"
    log:
        out = f"logs/annotate_peaks/annotate_peaks-{{sample}}.out",
        err = f"logs/annotate_peaks/annotate_peaks-{{sample}}.err"
    params:
        sample = "{sample}"
    shell:
                r"""
                module load bedtools2/2.30.0
                python src/annotate_peaks.py \
                    --peaks {input.peaks} \
                    --transcripts {input.transcripts} \
                    --exons {input.exons} \
                    --utr5 {input.utr5} \
                    --utr3 {input.utr3} \
                    --utr {input.utr} \
                    --noncoding {input.noncoding} \
                    --tss {input.tss} \
                    --promoter {input.promoter} \
                    --out-a {output.A} \
                    --out-b {output.B} \
                    > {log.out} 2> {log.err}
                module unload bedtools2/2.30.0
                """

rule annotate_peaks_c:
    input:
        peaks = f"{MACS2_DIR}/{{sample}}_macs2_peaks.narrowPeak",
        cre = MOORE_CCRE_BED
    output:
        C = f"{ANNOTATION_DIR}/{{sample}}_C.tsv"
    benchmark:
        "benchmarks/annotate_peaks_c/{sample}.tsv"
    input:
        script = "src/annotate_peaks.py"
    log:
        out = f"logs/annotate_peaks/annotate_peaks-{{sample}}.out",
        err = f"logs/annotate_peaks/annotate_peaks-{{sample}}.err"
    run:
        if not MOORE_CCRE_BED:
            raise ValueError("config.yaml is missing moore_cre_bed for cCRE annotation")
        shell(
            r"""
            module load bedtools2/2.30.0
            python src/annotate_peaks.py \
              --peaks {input.peaks} \
              --moore-cre {input.cre} \
              --out-c {output.C} \
              > {log.out} 2> {log.err}
            module unload bedtools2/2.30.0
            """
        )

rule donut_plots_ab:
    input:
        A = f"{ANNOTATION_DIR}/{{sample}}_A.tsv",
        B = f"{ANNOTATION_DIR}/{{sample}}_B.tsv"
    output:
        A = f"{DONUT_DIR}/{{sample}}_A.png",
        B = f"{DONUT_DIR}/{{sample}}_B.png"
    benchmark:
        "benchmarks/donut_plots_ab/{sample}.tsv"
    params:
        sample = "{sample}"
    input:
        script = "src/donut_plot.py"
    shell:
        r"""
        mkdir -p {DONUT_DIR}
        python src/donut_plot.py --input {input.A} --output {output.A} --title "{params.sample} - Genomic region"
        python src/donut_plot.py --input {input.B} --output {output.B} --title "{params.sample} - Distance to TSS"
        """

rule donut_plots_c:
    input:
        C = f"{ANNOTATION_DIR}/{{sample}}_C.tsv"
    output:
        C = f"{DONUT_DIR}/{{sample}}_C.png"
    benchmark:
        "benchmarks/donut_plots_c/{sample}.tsv"
    params:
        sample = "{sample}"
    input:
        script = "src/donut_plot.py"
    run:
        if not MOORE_CCRE_BED:
            raise ValueError("config.yaml is missing moore_cre_bed for cCRE annotation")
        shell(
            r"""
            mkdir -p {DONUT_DIR}
            python src/donut_plot.py --input {input.C} --output {output.C} --title "{params.sample} - cCRE"
            """
        )

rule promoter_peak_table:
    input:
        peaks = f"{MACS2_DIR}/{{sample}}_macs2_peaks.narrowPeak",
        promoter = f"{ANNOTATION_DIR}/promoter_{PROMOTER_WINDOW}bp.bed"
    output:
        table = f"{PROMOTER_DIR}/{{sample}}_promoter_peaks.tsv"
    benchmark:
        "benchmarks/promoter_peak_table/{sample}.tsv"
    params:
        sample = "{sample}"
    input:
        script = "src/promoter_peak_table.py"
    log:
        out = f"logs/promoter_peak_table/promoter_peak_table-{{sample}}.out",
        err = f"logs/promoter_peak_table/promoter_peak_table-{{sample}}.err"
    shell:
        r"""
        mkdir -p {PROMOTER_DIR}
        module load bedtools2/2.30.0
        python src/promoter_peak_table.py \
          --peaks {input.peaks} \
          --promoter {input.promoter} \
          --sample {params.sample} \
          --output {output.table}
        module unload bedtools2/2.30.0
        """
