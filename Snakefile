configfile: "config/config.yaml"

import csv
import os
import re

SAMPLESHEET = config["samplesheet"]

if not os.path.exists(SAMPLESHEET):
    raise ValueError(
        f"Missing {SAMPLESHEET}; create it with "
        "`python scripts/fetch_manifest.py --output metadata/samples.tsv`."
    )

with open(SAMPLESHEET, encoding="utf-8", newline="") as handle:
    sample_rows = list(csv.DictReader(handle, delimiter="\t"))
required_sample_columns = {
    "sample_id", "run_accession", "fastq_1_url", "fastq_2_url"
}
if not sample_rows:
    raise ValueError(f"{SAMPLESHEET} contains no sequencing runs")
if not required_sample_columns.issubset(sample_rows[0]):
    raise ValueError(f"{SAMPLESHEET} must contain {sorted(required_sample_columns)}")
selected_rows = {}
for row in sorted(sample_rows, key=lambda item: (item["sample_id"], item["run_accession"])):
    selected_rows.setdefault(row["sample_id"], row)
sample_limit = int(config.get("fastq_sample_limit", 10))
if sample_limit < 2:
    raise ValueError("fastq_sample_limit must be at least 2")
selected_rows = dict(list(selected_rows.items())[:sample_limit])
sample_rows = list(selected_rows.values())
SAMPLES = list(selected_rows)
RUNS = [row["run_accession"] for row in sample_rows]
if any(not re.fullmatch(r"[A-Za-z0-9_.-]+", value) for value in SAMPLES + RUNS):
    raise ValueError("Sample and run accessions must contain only letters, digits, '.', '_' or '-'")
if len(RUNS) != len(set(RUNS)):
    raise ValueError("run_accession values in the manifest must be unique")
RUN_INFO = {row["run_accession"]: row for row in sample_rows}
RUNS_BY_SAMPLE = {
    sample: [selected_rows[sample]["run_accession"]]
    for sample in SAMPLES
}

POPULATION_TRAIT = config["population"]["trait"]
if not re.fullmatch(r"[A-Za-z0-9_.-]+", POPULATION_TRAIT):
    raise ValueError("population.trait must contain only letters, digits, '.', '_' or '-'")

REFERENCE = "results/reference/nuclear.fa"
GFF = "results/reference/nuclear.gff3"
BAMS = expand("results/alignment/{sample}.bam", sample=SAMPLES)


rule all:
    input:
        "results/population/figures/pca.png",
        "results/population/figures/manhattan.png",
        "results/population/figures/qq.png",
        "results/population/figures/variants_before_after.png",
        "results/population/figures/functional_consequences.png",
        "results/population/figures/genotype_phenotype.png",
        "results/qc/multiqc_report.html",
        "results/variants/annotation/variant_annotations.tsv",
        "results/variants/annotation/annotation_summary.html",
        "results/population/top_variants.tsv",
        "results/population/interpretation.md"


rule day1:
    input:
        "results/qc/multiqc_report.html",
        BAMS


rule day2:
    input:
        "results/variants/annotated.vcf.gz",
        "results/variants/annotated.vcf.gz.csi"


rule day3:
    input:
        "results/population/figures/pca.png",
        "results/population/figures/manhattan.png",
        "results/population/figures/qq.png",
        "results/population/figures/variants_before_after.png",
        "results/population/figures/functional_consequences.png",
        "results/population/figures/genotype_phenotype.png",
        "results/population/top_variants.tsv",
        "results/variants/annotation/variant_annotations.tsv",
        "results/variants/annotation/annotation_summary.html",
        "results/population/interpretation.md",
        "results/qc/multiqc_report.html"


rule fastq_branch:
    input:
        "results/qc/multiqc_report.html",
        "results/variants/annotated.vcf.gz",
        "results/variants/annotated.vcf.gz.csi"


rule download_population_data:
    output:
        genotypes="results/population/source/1011GWASMatrix.tar.gz",
        phenotypes="results/population/source/phenoMatrix_35ConditionsNormalizedByYPD.tab.gz"
    params:
        genotype_url=config["population"]["genotype_url"],
        phenotype_url=config["population"]["phenotype_url"]
    shell:
        r"""
        mkdir -p results/population/source
        curl --fail --location --retry 5 --retry-all-errors {params.genotype_url:q} \
          --output {output.genotypes:q}
        curl --fail --location --retry 5 --retry-all-errors {params.phenotype_url:q} \
          --output {output.phenotypes:q}
        """


rule prepare_population_data:
    input:
        archive="results/population/source/1011GWASMatrix.tar.gz",
        phenotypes="results/population/source/phenoMatrix_35ConditionsNormalizedByYPD.tab.gz"
    output:
        bed="results/population/raw/1011GWAS_matrix.bed",
        bim="results/population/raw/1011GWAS_matrix.bim",
        fam="results/population/raw/1011GWAS_matrix.fam",
        phenotype="results/population/raw/phenotypes.tsv",
        mapping="results/population/raw/sample_id_mapping.tsv",
        matched="results/population/raw/matched_samples.tsv",
        excluded="results/population/raw/excluded_samples.tsv"
    params:
        trait=POPULATION_TRAIT
    shell:
        r"""
        python scripts/prepare_published_data.py --archive {input.archive:q} \
          --phenotypes {input.phenotypes:q} --trait {params.trait:q} \
          --out-dir results/population/raw
        """


rule population_qc:
    input:
        bed="results/population/raw/1011GWAS_matrix.bed",
        bim="results/population/raw/1011GWAS_matrix.bim",
        fam="results/population/raw/1011GWAS_matrix.fam"
    output:
        bed="results/population/filtered/genotypes.bed",
        bim="results/population/filtered/genotypes.bim",
        fam="results/population/filtered/genotypes.fam"
    params:
        maf=config["population"]["min_maf"],
        mac=config["population"]["min_mac"],
        missing=config["population"]["max_missingness"]
    shell:
        r"""
        mkdir -p results/population/filtered
        plink2 --bfile results/population/raw/1011GWAS_matrix \
          --mind {params.missing} --geno {params.missing} \
          --maf {params.maf} --mac {params.mac} --chr 1-16 --make-bed \
          --out results/population/filtered/genotypes
        """


rule integrate_population_phenotypes:
    input:
        fam="results/population/filtered/genotypes.fam",
        phenotypes="results/population/source/phenoMatrix_35ConditionsNormalizedByYPD.tab.gz"
    output:
        phenotype="results/population/phenotypes.tsv",
        mapping="results/population/sample_id_mapping.tsv",
        matched="results/population/matched_samples.tsv",
        excluded="results/population/excluded_samples.tsv"
    params:
        trait=POPULATION_TRAIT
    shell:
        r"""
        python scripts/prepare_published_data.py --fam {input.fam:q} \
          --phenotypes {input.phenotypes:q} --trait {params.trait:q} \
          --out-dir results/population
        """


rule prune_population_variants:
    input:
        bed="results/population/filtered/genotypes.bed",
        bim="results/population/filtered/genotypes.bim",
        fam="results/population/filtered/genotypes.fam"
    output:
        "results/population/ld_prune.prune.in"
    shell:
        r"""
        plink2 --bfile results/population/filtered/genotypes \
          --indep-pairwise 50 5 0.2 --out results/population/ld_prune
        """


rule population_pca:
    input:
        bed="results/population/filtered/genotypes.bed",
        bim="results/population/filtered/genotypes.bim",
        fam="results/population/filtered/genotypes.fam",
        pruned="results/population/ld_prune.prune.in"
    output:
        eigenvec="results/population/pca.eigenvec",
        eigenval="results/population/pca.eigenval"
    params:
        components=config["population"]["pca_components"]
    shell:
        r"""
        plink2 --bfile results/population/filtered/genotypes \
          --extract {input.pruned:q} --pca {params.components} \
          --out results/population/pca
        """


rule population_gwas:
    input:
        bed="results/population/filtered/genotypes.bed",
        bim="results/population/filtered/genotypes.bim",
        fam="results/population/filtered/genotypes.fam",
        phenotype="results/population/phenotypes.tsv",
        eigenvec="results/population/pca.eigenvec"
    output:
        "results/population/gwas/{trait}.glm.tsv"
    params:
        pcs=config["association"]["principal_components"]
    shell:
        r"""
        python scripts/run_gwas.py --bfile results/population/filtered/genotypes \
          --phenotypes {input.phenotype:q} --covariates {input.eigenvec:q} \
          --trait {wildcards.trait:q} --pcs {params.pcs} --output {output:q}
        """


rule summarize_population:
    input:
        eigenvec="results/population/pca.eigenvec",
        eigenval="results/population/pca.eigenval",
        gwas=f"results/population/gwas/{POPULATION_TRAIT}.glm.tsv"
    output:
        pca="results/population/figures/pca.png",
        manhattan="results/population/figures/manhattan.png",
        qq="results/population/figures/qq.png",
        top_variants="results/population/top_variants.tsv",
        report="results/population/interpretation.md"
    params:
        threshold=config["association"]["significance_threshold"]
    shell:
        r"""
        python scripts/summarize_results.py --eigenvec {input.eigenvec:q} \
          --eigenval {input.eigenval:q} --gwas-dir results/population/gwas \
          --pca-plot {output.pca:q} --manhattan-plot {output.manhattan:q} \
          --qq-plot {output.qq:q} \
          --top-variants {output.top_variants:q} \
          --report {output.report:q} --threshold {params.threshold}
        """


rule lead_population_snp:
    input:
        f"results/population/gwas/{POPULATION_TRAIT}.glm.tsv"
    output:
        "results/population/lead_snp.txt"
    shell:
        r"""
        python scripts/get_lead_snp.py --gwas {input:q} --output {output:q}
        """


rule export_lead_population_genotype:
    input:
        bed="results/population/filtered/genotypes.bed",
        bim="results/population/filtered/genotypes.bim",
        fam="results/population/filtered/genotypes.fam",
        lead="results/population/lead_snp.txt"
    output:
        "results/population/lead_dosage.raw"
    shell:
        r"""
        plink2 --bfile results/population/filtered/genotypes \
          --extract {input.lead:q} --export A --out results/population/lead_dosage
        """


rule supplementary_figures:
    input:
        raw_bim="results/population/raw/1011GWAS_matrix.bim",
        filtered_bim="results/population/filtered/genotypes.bim",
        annotated="results/variants/annotated.vcf.gz",
        dosage="results/population/lead_dosage.raw",
        phenotypes="results/population/phenotypes.tsv"
    output:
        filtering="results/population/figures/variants_before_after.png",
        consequences="results/population/figures/functional_consequences.png",
        genotype="results/population/figures/genotype_phenotype.png",
        annotation_table="results/variants/annotation/variant_annotations.tsv",
        annotation_summary="results/variants/annotation/annotation_summary.html"
    params:
        trait=POPULATION_TRAIT
    shell:
        r"""
        python scripts/create_supplementary_figures.py \
          --raw-bim {input.raw_bim:q} --filtered-bim {input.filtered_bim:q} \
          --annotated-vcf {input.annotated:q} --dosage {input.dosage:q} \
          --phenotypes {input.phenotypes:q} --trait {params.trait:q} \
          --annotation-table {output.annotation_table:q} \
          --annotation-summary {output.annotation_summary:q} \
          --filter-plot {output.filtering:q} --consequence-plot {output.consequences:q} \
          --genotype-plot {output.genotype:q}
        """


rule prepare_fastq_gwas_inputs:
    input:
        vcf="results/variants/annotated.vcf.gz",
        mapping="metadata/fastq_sample_mapping.tsv",
        manifest=SAMPLESHEET,
        published_fam="results/population/raw/1011GWAS_matrix.fam",
        phenotypes="results/population/source/phenoMatrix_35ConditionsNormalizedByYPD.tab.gz"
    output:
        samples="results/fastq_exploratory/vcf_samples.txt",
        phenotypes="results/fastq_exploratory/phenotypes.tsv",
        mapping="results/fastq_exploratory/sample_id_mapping.tsv"
    params:
        trait=POPULATION_TRAIT
    shell:
        r"""
        mkdir -p results/fastq_exploratory
        bcftools query -l {input.vcf:q} > {output.samples:q}
        python scripts/prepare_fastq_gwas.py --mapping {input.mapping:q} \
          --vcf-samples {output.samples:q} --manifest {input.manifest:q} \
          --published-fam {input.published_fam:q} --phenotypes {input.phenotypes:q} \
          --trait {params.trait:q} --output {output.phenotypes:q} \
          --audit {output.mapping:q}
        """


rule convert_fastq_vcf_to_plink:
    input:
        vcf="results/variants/annotated.vcf.gz",
        phenotypes="results/fastq_exploratory/phenotypes.tsv",
        mapping="results/fastq_exploratory/sample_id_mapping.tsv"
    output:
        bed="results/fastq_exploratory/genotypes.bed",
        bim="results/fastq_exploratory/genotypes.bim",
        fam="results/fastq_exploratory/genotypes.fam"
    shell:
        r"""
        plink2 --vcf {input.vcf:q} --double-id --make-bed \
          --out results/fastq_exploratory/genotypes
        """


rule fastq_exploratory_pca:
    input:
        bed="results/fastq_exploratory/genotypes.bed",
        bim="results/fastq_exploratory/genotypes.bim",
        fam="results/fastq_exploratory/genotypes.fam"
    output:
        eigenvec="results/fastq_exploratory/pca.eigenvec",
        eigenval="results/fastq_exploratory/pca.eigenval"
    params:
        components=config["fastq_exploratory"]["pca_components"]
    shell:
        r"""
        plink2 --bfile results/fastq_exploratory/genotypes \
          --pca {params.components} --out results/fastq_exploratory/pca
        """


rule fastq_exploratory_gwas:
    input:
        bed="results/fastq_exploratory/genotypes.bed",
        bim="results/fastq_exploratory/genotypes.bim",
        fam="results/fastq_exploratory/genotypes.fam",
        phenotypes="results/fastq_exploratory/phenotypes.tsv",
        eigenvec="results/fastq_exploratory/pca.eigenvec"
    output:
        "results/fastq_exploratory/gwas/{trait}.glm.tsv"
    params:
        pcs=config["fastq_exploratory"]["principal_components"]
    shell:
        r"""
        python scripts/run_gwas.py --bfile results/fastq_exploratory/genotypes \
          --phenotypes {input.phenotypes:q} --covariates {input.eigenvec:q} \
          --trait {wildcards.trait:q} --pcs {params.pcs} --output {output:q}
        """


rule fastq_gwas:
    input:
        f"results/fastq_exploratory/gwas/{POPULATION_TRAIT}.glm.tsv"


rule download_fastq:
    output:
        r1=temp("results/fastq/{run}_1.fastq.gz"),
        r2=temp("results/fastq/{run}_2.fastq.gz")
    params:
        url1=lambda wc: RUN_INFO[wc.run]["fastq_1_url"],
        url2=lambda wc: RUN_INFO[wc.run]["fastq_2_url"]
    threads: 2
    shell:
        r"""
        mkdir -p results/fastq
        curl --fail --location --retry 5 --retry-all-errors --connect-timeout 30 \
          --output {output.r1:q} {params.url1:q}
        curl --fail --location --retry 5 --retry-all-errors --connect-timeout 30 \
          --output {output.r2:q} {params.url2:q}
        """


rule fastp:
    input:
        r1="results/fastq/{run}_1.fastq.gz",
        r2="results/fastq/{run}_2.fastq.gz"
    output:
        r1=temp("results/qc/clean/{run}_1.fastq.gz"),
        r2=temp("results/qc/clean/{run}_2.fastq.gz"),
        html="results/qc/fastp/{run}.html",
        json="results/qc/fastp/{run}.json"
    params:
        min_quality=config["qc"]["fastp_min_quality"],
        min_length=config["qc"]["fastp_min_length"]
    threads: 4
    shell:
        r"""
        mkdir -p results/qc/clean results/qc/fastp
        fastp --thread {threads} --in1 {input.r1:q} --in2 {input.r2:q} \
          --out1 {output.r1:q} --out2 {output.r2:q} \
          --qualified_quality_phred {params.min_quality} \
          --length_required {params.min_length} \
          --html {output.html:q} --json {output.json:q}
        """


rule download_reference:
    output:
        fasta_gz="results/reference/source/genomic.fna.gz",
        gff_gz="results/reference/source/genomic.gff.gz"
    params:
        fasta=config["reference"]["fasta_url"],
        gff=config["reference"]["gff_url"]
    shell:
        r"""
        mkdir -p results/reference/source
        curl --fail --location --retry 5 --retry-all-errors {params.fasta:q} \
          --output {output.fasta_gz:q}
        curl --fail --location --retry 5 --retry-all-errors {params.gff:q} \
          --output {output.gff_gz:q}
        """


rule prepare_reference:
    input:
        fasta="results/reference/source/genomic.fna.gz",
        gff="results/reference/source/genomic.gff.gz"
    output:
        fasta=REFERENCE,
        gff=GFF
    shell:
        r"""
        python scripts/prepare_reference.py --fasta {input.fasta:q} --gff {input.gff:q} \
          --out-fasta {output.fasta:q} --out-gff {output.gff:q}
        """


rule index_reference:
    input:
        fasta=REFERENCE
    output:
        amb=REFERENCE + ".amb",
        ann=REFERENCE + ".ann",
        bwt=REFERENCE + ".bwt",
        pac=REFERENCE + ".pac",
        sa=REFERENCE + ".sa",
        fai=REFERENCE + ".fai"
    threads: 4
    shell:
        r"""
        bwa index -p {REFERENCE:q} {input.fasta:q}
        samtools faidx {input.fasta:q}
        """


rule align:
    input:
        r1="results/qc/clean/{run}_1.fastq.gz",
        r2="results/qc/clean/{run}_2.fastq.gz",
        ref=REFERENCE,
        indexes=rules.index_reference.output
    output:
        bam="results/alignment/runs/{run}.bam",
        bai="results/alignment/runs/{run}.bam.bai"
    params:
        sample=lambda wc: RUN_INFO[wc.run]["sample_id"]
    threads: 8
    shell:
        r"""
        mkdir -p results/alignment/runs
        tmp=$(mktemp -d)
        trap 'rm -rf "$tmp"' EXIT
        bwa mem -R '@RG\tID:{wildcards.run}\tSM:{params.sample}\tPL:ILLUMINA' \
          -t {threads} {input.ref:q} {input.r1:q} {input.r2:q} \
          | samtools sort -n -@ {threads} -o "$tmp/name.bam" -
        samtools fixmate -m "$tmp/name.bam" "$tmp/fixmate.bam"
        samtools sort -@ {threads} -o "$tmp/coordinate.bam" "$tmp/fixmate.bam"
        samtools markdup -@ {threads} "$tmp/coordinate.bam" {output.bam:q}
        samtools index -@ {threads} {output.bam:q} {output.bai:q}
        """


rule merge_sample_bams:
    input:
          lambda wc: expand(
              "results/alignment/runs/{run}.bam",
              run=RUNS_BY_SAMPLE[wc.sample]
          )
    output:
          bam="results/alignment/{sample}.bam",
          bai="results/alignment/{sample}.bam.bai"
    threads: 4
    shell:
          r"""
          mkdir -p results/alignment
          samtools merge -f --threads {threads} -o {output.bam:q} {input:q}
          samtools index --threads {threads} {output.bam:q} {output.bai:q}
          """


rule alignment_metrics:
    input:
        bam="results/alignment/{sample}.bam",
        bai="results/alignment/{sample}.bam.bai"
    output:
        flagstat="results/alignment/metrics/{sample}.flagstat.txt",
        stats="results/alignment/metrics/{sample}.stats.txt",
        coverage="results/alignment/metrics/{sample}.coverage.tsv",
        idxstats="results/alignment/metrics/{sample}.idxstats.tsv"
    threads: 2
    shell:
        r"""
        mkdir -p results/alignment/metrics
        header=$(samtools view -H {input.bam:q})
        if ! printf '%s\n' "$header" | grep -Fq 'SM:{wildcards.sample}'; then
          echo "BAM read group does not identify sample {wildcards.sample}" >&2
          exit 1
        fi
        samtools flagstat --threads {threads} {input.bam:q} > {output.flagstat:q}
        samtools stats --threads {threads} {input.bam:q} > {output.stats:q}
        samtools coverage -q 20 -Q 20 {input.bam:q} > {output.coverage:q}
        samtools idxstats {input.bam:q} > {output.idxstats:q}
        """


rule multiqc:
    input:
        fastp=expand("results/qc/fastp/{run}.json", run=RUNS),
        flagstat=expand(
            "results/alignment/metrics/{sample}.flagstat.txt", sample=SAMPLES
        ),
        stats=expand(
            "results/alignment/metrics/{sample}.stats.txt", sample=SAMPLES
        ),
        coverage=expand(
            "results/alignment/metrics/{sample}.coverage.tsv", sample=SAMPLES
        ),
        idxstats=expand(
            "results/alignment/metrics/{sample}.idxstats.tsv", sample=SAMPLES
        )
    output:
        "results/qc/multiqc_report.html"
    shell:
        r"""
        mkdir -p results/qc
        multiqc --force --outdir results/qc --filename multiqc_report.html \
          results/qc/fastp results/alignment/metrics
        """


rule call_variants:
    input:
        bams=BAMS,
        ref=REFERENCE,
        fai=REFERENCE + ".fai"
    output:
        vcf="results/variants/raw.vcf.gz",
        index="results/variants/raw.vcf.gz.csi"
    threads: 8
    params:
        min_mapq=config["qc"]["min_mapping_quality"],
        min_baseq=config["qc"]["min_base_quality"]
    shell:
        r"""
        mkdir -p results/variants
        bcftools mpileup --threads {threads} -f {input.ref:q} \
          -q {params.min_mapq} -Q {params.min_baseq} \
          --annotate FORMAT/DP,FORMAT/AD -Ou {input.bams:q} \
          | bcftools call --threads {threads} --ploidy 2 --format-fields GQ \
            -m -v -Oz -o {output.vcf:q}
        bcftools index --force {output.vcf:q}
        """


rule filter_variants:
    input:
        vcf="results/variants/raw.vcf.gz",
        index="results/variants/raw.vcf.gz.csi"
    output:
        vcf="results/variants/filtered.vcf.gz",
        index="results/variants/filtered.vcf.gz.csi"
    params:
        qual=config["variants"]["min_qual"],
        depth=config["variants"]["min_depth"]
    shell:
        r"""
        bcftools +setGT {input.vcf:q} --output-type u -- \
          -t q -n . -i 'FMT/DP<{params.depth} || FMT/GQ<20' \
          | bcftools view --min-alleles 2 --max-alleles 2 --types snps \
            --include 'QUAL>={params.qual} && F_MISSING<=0.10' \
            --output-type z --output-file {output.vcf:q}
        bcftools index --force {output.vcf:q}
        """


rule annotate_variants:
    input:
        vcf="results/variants/filtered.vcf.gz",
        index="results/variants/filtered.vcf.gz.csi",
        ref=REFERENCE,
        gff=GFF,
        fai=REFERENCE + ".fai",
        database="results/snpeff/data/R64/snpEffectPredictor.bin"
    output:
        vcf="results/variants/annotated.vcf.gz",
        index="results/variants/annotated.vcf.gz.csi"
    shell:
        r"""
        snpEff ann -noStats -c config/snpeff.config R64 {input.vcf:q} \
          | bgzip -c > {output.vcf:q}
        bcftools index --force {output.vcf:q}
        """


rule build_snpeff_database:
    input:
        fasta=REFERENCE,
        gff=GFF
    output:
        "results/snpeff/data/R64/snpEffectPredictor.bin"
    shell:
        r"""
        mkdir -p results/snpeff/data/R64
        cp {input.fasta:q} results/snpeff/data/R64/sequences.fa
        cp {input.gff:q} results/snpeff/data/R64/genes.gff
        snpEff build -gff3 -noCheckCds -noCheckProtein \
          -c config/snpeff.config -v R64
        """
