# Workflow DAG Architecture

Visual Directed Acyclic Graph (DAG) showing how data channels flow between processes in UnlostDx.

## WES Workflow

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
    end
    
    subgraph CNV ["3. CNV Read-Count Generation"]
        APPLYBQSR --> CNVBAM2TXT[cnv_bam_to_txt]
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
