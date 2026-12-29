# Pipeline Modules Overview

UnlostDx organizes its Nextflow processes into four modular stages—from raw FASTQ quality control to multi-algorithm phenotype prioritization.

## WES Workflow Architecture

```mermaid
flowchart TD
    SAMPLES[(params.samples TSV)] --> FASTQC_RAW[fastqc: raw]
    SAMPLES --> TRIMGALORE[trim_galore]

    subgraph QC ["1. Quality Control & Trimming"]
        FASTQC_RAW --> MULTIQC_RAW[MULTIQC: Raw]
        TRIMGALORE --> FASTQC_TRIM[fastqc: trimmed]
        FASTQC_TRIM --> MULTIQC_TRIM[MULTIQC: Trimmed]
    end

    subgraph ALIGN ["2. Alignment & BAM Processing"]
        TRIMGALORE --> BWA[bwa_align]
        BWA --> MERGEBAM[merge_bams]
        MERGEBAM --> MARKDUP[mark_duplicates]
        MARKDUP --> BASERECAL[bqsr_BaseRecalibrator]
        MARKDUP --> APPLYBQSR[bqsr_ApplyBQSR]
        BASERECAL --> APPLYBQSR
        APPLYBQSR --> CNVBAM[cnv_bam_to_txt]
    end

    subgraph CALL ["3. Variant Calling & Filtering"]
        APPLYBQSR --> INTERVALS[split_intervals]
        INTERVALS --> HC[haplotypecaller_scatter]
        HC --> MERGEGVCF[merge_gvcfs]
        MERGEGVCF --> GENOTYPE[genotypegvcfs]
        GENOTYPE --> NORM[bcftools_norm]
        NORM --> FILTERVCF[gatk_filtervcf]
    end

    subgraph PRIORITIZE ["4. Annotation & Phenotype Prioritization"]
        FILTERVCF --> ANNOTATE[annotate_vcf]
        ANNOTATE --> VCFTOTXT[vcf_to_text]

        FILTERVCF --> EXOPARAMS[exomiser_params]
        EXOPARAMS --> EXOMISER[exomiser: phenix & hiPhive]
        FILTERVCF --> EXOMISER

        FILTERVCF --> LIRICAL[lirical]

        EXOMISER --> MERGERES[merge_exomiser_lirical_vep]
        LIRICAL --> MERGERES
        VCFTOTXT --> MERGERES
        MERGERES --> EXCEL[exomiser_lirical_vep_Excel]
    end
```

## Module Directory

| Stage | Module | Role in Pipeline |
| :--- | :--- | :--- |
| **QC** | [`fastqc`](fastqc.md) | Evaluates read quality on both raw and trimmed FASTQ files |
| **QC** | [`trim_galore`](trim_galore.md) | Removes adapters and low-quality bases prior to alignment |
| **QC** | [`MULTIQC`](MULTIQC.md) | Generates aggregated HTML QC reports for `Raw` and `Trimmed` runs |
| **Alignment** | [`bwa_align`](bwa_align.md) | Aligns trimmed lane-level reads against the GATK reference bundle |
| **Alignment** | [`merge_bams`](merge_bams.md) | Merges multi-lane BAM files per sample using `groupKey` |
| **Alignment** | [`mark_duplicates`](mark_duplicates.md) | Marks PCR/optical duplicates using capture kit memory settings |
| **Alignment** | [`bqsr_BaseRecalibrator`](bqsr_BaseRecalibrator.md) | Computes base quality recalibration tables |
| **Alignment** | [`bqsr_ApplyBQSR`](bqsr_ApplyBQSR.md) | Applies BQSR recalibration to produce analysis-ready BAMs |
| **Alignment** | [`cnv_bam_to_txt`](cnv_bam_to_txt.md) | Extracts coverage/depth data from recalibrated BAMs for CNV calling |
| **Calling** | [`split_intervals`](split_intervals.md) | Splits target intervals for parallel scatter-gather variant calling |
| **Calling** | [`haplotypecaller_scatter`](haplotypecaller_scatter.md) | Runs GATK HaplotypeCaller across scattered genomic intervals |
| **Calling** | [`merge_gvcfs`](merge_gvcfs.md) | Combines scattered interval GVCFs per sample |
| **Calling** | [`genotypegvcfs`](genotypegvcfs.md) | Performs joint genotyping on merged GVCFs |
| **Calling** | [`bcftools_norm`](bcftools_norm.md) | Left-aligns indels and splits multiallelic variants prior to filtering |
| **Calling** | [`gatk_filtervcf`](gatk_filtervcf.md) | Applies GATK hard filters to normalized variants |
| **Prioritization** | [`annotate_vcf`](annotate_vcf.md) | Annotates filtered variants with VEP, CADD, SpliceAI, and dbNSFP |
| **Prioritization** | [`vcf_to_text`](vcf_to_text.md) | Exports VEP-annotated VCF fields into a tab-separated table |
| **Prioritization** | [`exomiser_params`](exomiser_params.md) | Generates sample HPO configs for `phenixPrioritiser` and `hiPhivePrioritiser` |
| **Prioritization** | [`exomiser`](exomiser.md) | Prioritizes variants and genes using both Exomiser algorithms |
| **Prioritization** | [`lirical`](lirical.md) | Calculates likelihood-ratio phenotype-driven gene/variant scores |
| **Prioritization** | [`merge_exomiser_lirical_vep`](merge_exomiser_lirical_vep.md) | Joins Exomiser (`phenix` + `hiPhive`), LIRICAL, and VEP tables per sample |
| **Prioritization** | [`exomiser_lirical_vep_Excel`](exomiser_lirical_vep_Excel.md) | Produces the final multi-sheet clinical Excel report |
