# MULTIQC

Aggregates FastQC logs across all samples and lanes into a single interactive HTML quality control report.
Scanning the working directory (`.`) consolidates per-base sequence quality, adapter content, and duplication metrics across the entire cohort into one overview dashboard.
Appending `${suffix}` (`Raw` vs. `Trimmed`) keeps pre- and post-trimming QC summaries distinct inside `params.outdir_qc`.

## Tool & Resources
* **Container:** `docker://dovelleiro/cbra.qc_trimm:0.1`
* **Resources:** `1 CPU` · `2 GB RAM`
* **Publish Directory:** `params.outdir_qc` (`mode: 'copy'`)

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `logs` | `path` | `fastqc_*_logs` | Collected FastQC output directories from all samples/lanes |
| `suffix` | `val` | `"Raw"` / `"Trimmed"` | Report suffix distinguishing pre- and post-trimming summaries |

## Outputs

| Output Channel | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `report` | `path` | `multiqc_report_${suffix}.html` | Aggregated MultiQC HTML report |

## Process Code

```nextflow
process MULTIQC {
    container 'docker://dovelleiro/cbra.qc_trimm:0.1'
    publishDir params.outdir_qc, mode: 'copy'
    cpus 1
    memory 2.GB
    tag "MultiQC ${suffix} fastqs"

    input:
    path '*'
    val(suffix)

    output:
    path "multiqc_report_${suffix}.html"

    script:
    """
    multiqc --filename multiqc_report_${suffix}.html .
    """
}
```

## Usage Example

```nextflow
include { MULTIQC } from '../modules/MULTIQC'

workflow {
    MULTIQC(fastqc_ch.collect(), "Raw")
}
```
