# exomiser_lirical_vep_Excel

Formats the merged Exomiser, LIRICAL, and VEP master TSV into a structured, clinician-ready Excel workbook (`*.master_annotated.xlsx`) via `report_merged.R`.
This final reporting step converts raw tab-separated variant annotations and phenotype prioritization scores into an organized spreadsheet layout suitable for clinical review and downstream filtering.
The generated `.xlsx` file is copied into `params.merged_results` as the primary deliverable per sample.

## Tool & Resources
* **Container:** `docker://dovelleiro/rbase`
* **Resources:** `4 CPUs` · `8 GB RAM`
* **Publish Directory:** `params.wes_merged_results` (`mode: 'copy'`)

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple(sample_name, tsv)` | `tuple` | `[val, *.master_annotated.tsv]` | Sample ID and merged master TSV from `merge_exomiser_lirical_vep` |

## Outputs

| Output Channel | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `excel_report` | `tuple` | `[sample_name, ${sample_name}.master_annotated.xlsx]` | Sample ID and formatted multi-sheet Excel report |

## Process Code

```nextflow
process exomiser_lirical_vep_Excel {
    container 'docker://dovelleiro/rbase'
    publishDir params.wes_merged_results, mode: 'copy'
    cpus 4
    memory 8.GB
    tag "Excel report Exomiser + LIRICAL + VEP on ${sample_name}"

    input:
    tuple val(sample_name), path(tsv)

    output:
    tuple val(sample_name), path("${sample_name}.master_annotated.xlsx")

    script:
    """
    report_merged.R ${tsv} ${sample_name}.master_annotated.xlsx
    """

}
```

## Usage Example

```nextflow
include { exomiser_lirical_vep_Excel } from '../modules/exomiser_lirical_vep_Excel'

workflow {
    exomiser_lirical_vep_Excel(merge_results_ch)
}
```
