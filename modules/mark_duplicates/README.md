# mark_duplicates

TODO: Add a brief description of what `mark_duplicates` does.

## Tool & Container
* **Container:** `docker://broadinstitute/gatk:4.6.2.0`

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple val(sample_name), path(sorted_bam), path(sorted_bam_index), val(kit)` | `channel` | `-` | TODO: Describe input |

## Outputs

| Emit Name | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `-` | `tuple val(sample_name), path("${sample_name}_dedup.bam"),` | `-` | TODO: Describe output |
| `-` | `path("${sample_name}_dedup.bam.bai")` | `-` | TODO: Describe output |

## Parameters (`ext.args` / `params`)

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `ext.args` | `""` | Additional command-line arguments |

## Usage Example

```nextflow
include { mark_duplicates } from '../modules/mark_duplicates'

workflow {
    mark_duplicates (
        // TODO: add input channels
    )
}
```
