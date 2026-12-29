# bqsr_ApplyBQSR

TODO: Add a brief description of what `bqsr_ApplyBQSR` does.

## Tool & Container
* **Container:** `docker://broadinstitute/gatk:4.6.2.0`

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple   val(sample_name), path (table_bqsr),` | `channel` | `-` | TODO: Describe input |
| `path (dedup_bam), path (dedup_bam_index), val(kit)` | `channel` | `-` | TODO: Describe input |
| `path(gatkbundle)` | `channel` | `-` | TODO: Describe input |

## Outputs

| Emit Name | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `-` | `tuple val(sample_name), path ("${sample_name}_bqsr.bam"), path ("${sample_name}_bqsr.bai")` | `-` | TODO: Describe output |

## Parameters (`ext.args` / `params`)

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `ext.args` | `""` | Additional command-line arguments |

## Usage Example

```nextflow
include { bqsr_ApplyBQSR } from '../modules/bqsr_ApplyBQSR'

workflow {
    bqsr_ApplyBQSR (
        // TODO: add input channels
    )
}
```
