# MULTIQC

Aggregates FastQC logs across all samples and lanes into a single interactive HTML quality control report.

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

## Usage Example

```nextflow
include { MULTIQC } from '../modules/MULTIQC'

workflow {
    MULTIQC(fastqc_ch.collect(), "Raw")
}
```
