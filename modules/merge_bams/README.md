# merge_bams

TODO: Add a brief description of what `merge_bams` does.

## Tool & Container
* **Container:** `docker://dovelleiro/cbra.exome:0.1`

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple val(sample_id), path(bams)` | `channel` | `-` | TODO: Describe input |

## Outputs

| Emit Name | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `-` | `tuple   val(sample_id), path("${sample_id}.merged.bam"),` | `-` | TODO: Describe output |
| `-` | `path("${sample_id}.merged.bam.bai")` | `-` | TODO: Describe output |

## Parameters (`ext.args` / `params`)

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `ext.args` | `""` | Additional command-line arguments |

## Usage Example

```nextflow
include { merge_bams } from '../modules/merge_bams'

workflow {
    merge_bams (
        // TODO: add input channels
    )
}
```
