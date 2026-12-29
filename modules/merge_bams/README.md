# merge_bams

Merges multiple lane-level BAM files per sample using `samtools merge` (or copies single-lane BAMs directly) and generates a `.bai` index.

## Tool & Resources
* **Container:** `docker://dovelleiro/cbra.exome:0.1`
* **Resources:** `5 CPUs` · `20 GB RAM`

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple(sample_id, bams)` | `tuple` | `[val, path(bams)]` | Sample identifier and grouped list of lane BAM files |

## Outputs

| Output Channel | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `merged_bam` | `tuple` | `[sample_id, ${sample_id}.merged.bam, ${sample_id}.merged.bam.bai]` | Sample-level merged BAM and BAI index |

## Usage Example

```nextflow
include { merge_bams } from '../modules/merge_bams'

workflow {
    merge_bams(grouped_bams_ch)
}
```
