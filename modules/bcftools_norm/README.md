# bcftools_norm

TODO: Add a brief description of what `bcftools_norm` does.

## Tool & Container
* **Container:** `docker://broadinstitute/gatk:4.6.2.0`

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple val(sample_name), path(vcf), path(vcf_tbi)` | `channel` | `-` | TODO: Describe input |
| `path gatkbundle` | `channel` | `-` | TODO: Describe input |

## Outputs

| Emit Name | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `-` | `tuple val(sample_name), path("${sample_name}.norm.vcf.gz"), path("${sample_name}.norm.vcf.gz.tbi")` | `-` | TODO: Describe output |

## Parameters (`ext.args` / `params`)

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `ext.args` | `""` | Additional command-line arguments |

## Usage Example

```nextflow
include { bcftools_norm } from '../modules/bcftools_norm'

workflow {
    bcftools_norm (
        // TODO: add input channels
    )
}
```
