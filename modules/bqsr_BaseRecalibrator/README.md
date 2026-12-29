# bqsr_BaseRecalibrator

TODO: Add a brief description of what `bqsr_BaseRecalibrator` does.

## Tool & Container
* **Container:** `docker://broadinstitute/gatk:4.6.2.0`

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple val (sample_name), path (dedup_bam), path (dedup_bam_index), val (kit)` | `channel` | `-` | TODO: Describe input |
| `path gatkbundle // Pass reference fasta + bwa index files (.amb, .ann, .bwt, .pac, .sa)` | `channel` | `-` | TODO: Describe input |

## Outputs

| Emit Name | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `-` | `tuple val(sample_name), path ("${sample_name}_table_bqsr")` | `-` | TODO: Describe output |

## Parameters (`ext.args` / `params`)

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `ext.args` | `""` | Additional command-line arguments |

## Usage Example

```nextflow
include { bqsr_BaseRecalibrator } from '../modules/bqsr_BaseRecalibrator'

workflow {
    bqsr_BaseRecalibrator (
        // TODO: add input channels
    )
}
```
