# bwa_align

TODO: Add a brief description of what `bwa_align` does.

## Tool & Container
* **Container:** `docker://dovelleiro/cbra.exome:0.1`

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple val(name), val(lane), path(r1), path(r2)` | `channel` | `-` | TODO: Describe input |
| `path gatkbundle // Pass reference fasta + bwa index files (.amb, .ann, .bwt, .pac, .sa)` | `channel` | `-` | TODO: Describe input |

## Outputs

| Emit Name | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `-` | `tuple val(name), path("${name}_${lane}.bam")` | `-` | TODO: Describe output |

## Parameters (`ext.args` / `params`)

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `ext.args` | `""` | Additional command-line arguments |

## Usage Example

```nextflow
include { bwa_align } from '../modules/bwa_align'

workflow {
    bwa_align (
        // TODO: add input channels
    )
}
```
