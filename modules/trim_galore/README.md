# trim_galore

TODO: Add a brief description of what `trim_galore` does.

## Tool & Container
* **Container:** `docker://dovelleiro/cbra.qc_trimm:0.1`

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple val(name), val(lane),path(fastq1), path(fastq2)` | `channel` | `-` | TODO: Describe input |

## Outputs

| Emit Name | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `-` | `tuple val(name), val(lane), path("${name}_${lane}_val_1.fq.gz"),` | `-` | TODO: Describe output |
| `-` | `path("${name}_${lane}_val_2.fq.gz")` | `-` | TODO: Describe output |

## Parameters (`ext.args` / `params`)

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `ext.args` | `""` | Additional command-line arguments |

## Usage Example

```nextflow
include { trim_galore } from '../modules/trim_galore'

workflow {
    trim_galore (
        // TODO: add input channels
    )
}
```
