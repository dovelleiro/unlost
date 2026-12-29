# genotypegvcfs

TODO: Add a brief description of what `genotypegvcfs` does.

## Tool & Container
* **Container:** `docker://broadinstitute/gatk:4.6.2.0`

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple val(sample_name), path (gvcf), path (gvcb_tbi)` | `channel` | `-` | TODO: Describe input |
| `path(gatkbundle)` | `channel` | `-` | TODO: Describe input |

## Outputs

| Emit Name | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `-` | `tuple val(sample_name), path ("${sample_name}.vcf.gz"), path ("${sample_name}.vcf.gz.tbi")` | `-` | TODO: Describe output |

## Parameters (`ext.args` / `params`)

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `ext.args` | `""` | Additional command-line arguments |

## Usage Example

```nextflow
include { genotypegvcfs } from '../modules/genotypegvcfs'

workflow {
    genotypegvcfs (
        // TODO: add input channels
    )
}
```
