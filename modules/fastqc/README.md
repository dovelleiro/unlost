# fastqc

TODO: Add a brief description of what `fastqc` does.

## Tool & Container
* **Container:** `docker://dovelleiro/cbra.qc_trimm:0.1`

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple val(name), val(lane),path(fastq1), path(fastq2)` | `channel` | `-` | TODO: Describe input |
| `val(suffix)` | `channel` | `-` | TODO: Describe input |

## Outputs

| Emit Name | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `-` | `path "fastqc_${name}_${lane}_${suffix}_logs"` | `-` | TODO: Describe output |

## Parameters (`ext.args` / `params`)

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `ext.args` | `""` | Additional command-line arguments |

## Usage Example

```nextflow
include { fastqc } from '../modules/fastqc'

workflow {
    fastqc (
        // TODO: add input channels
    )
}
```
