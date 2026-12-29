# mark_duplicates

Flags PCR and optical duplicates (`--optical-duplicate-pixel-distance 2500`) using `gatk MarkDuplicatesSpark` with dynamic CPU/memory scaling for `WGS` vs targeted capture kits.

## Tool & Resources
* **Container:** `docker://broadinstitute/gatk:4.6.2.0`
* **Resources:** `10 CPUs / 40 GB RAM` for `WGS`; `4 CPUs / 12 GB RAM` for WES/targeted kits

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple(sample_name, sorted_bam, sorted_bam_index, kit)` | `tuple` | `[val, *.bam, *.bai, val]` | Sample ID, merged BAM/BAI, and capture kit string (`"WGS"` or BED/interval path) |

## Outputs

| Output Channel | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `dedup_bam` | `tuple` | `[sample_name, ${sample_name}_dedup.bam, ${sample_name}_dedup.bam.bai]` | Duplicate-marked BAM and index |

## Usage Example

```nextflow
include { mark_duplicates } from '../modules/mark_duplicates'

workflow {
    mark_duplicates(mark_dup_input_ch)
}
```
