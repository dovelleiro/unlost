# gatk_filtervcf

TODO: Add a brief description of what `gatk_filtervcf` does.

## Tool & Container
* **Container:** `docker://broadinstitute/gatk:4.6.2.0`

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple val(sample_name), path (vcf), path (vcf_tbi)` | `channel` | `-` | TODO: Describe input |

## Outputs

| Emit Name | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `-` | `tuple val(sample_name), path ("${sample_name}.filtered.vcf.gz"), path ("${sample_name}.filtered.vcf.gz.tbi")` | `-` | TODO: Describe output |

## Parameters (`ext.args` / `params`)

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `ext.args` | `""` | Additional command-line arguments |

## Usage Example

```nextflow
include { gatk_filtervcf } from '../modules/gatk_filtervcf'

workflow {
    gatk_filtervcf (
        // TODO: add input channels
    )
}
```
