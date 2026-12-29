# split_intervals

TODO: Add a brief description of what `split_intervals` does.

## Tool & Container
* **Container:** `docker://broadinstitute/gatk:4.6.2.0`

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple val(sample_name), path(dedup_bam), path(dedup_bam_index), val(kit)` | `channel` | `-` | TODO: Describe input |
| `path gatkbundle` | `channel` | `-` | TODO: Describe input |

## Outputs

| Emit Name | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `-` | `tuple   val(sample_name), path("interval_files/*.interval_list"),` | `-` | TODO: Describe output |
| `-` | `path(dedup_bam), path(dedup_bam_index)` | `-` | TODO: Describe output |

## Parameters (`ext.args` / `params`)

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `ext.args` | `""` | Additional command-line arguments |

## Usage Example

```nextflow
include { split_intervals } from '../modules/split_intervals'

workflow {
    split_intervals (
        // TODO: add input channels
    )
}
```
