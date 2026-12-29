# annotate_vcf

TODO: Add a brief description of what `annotate_vcf` does.

## Tool & Container
* **Container:** `docker://ensemblorg/ensembl-vep:release_116.2`

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple val(sample_name), path (vcf), path (vcf_tbi)` | `channel` | `-` | TODO: Describe input |
| `path gatkbundle` | `channel` | `-` | TODO: Describe input |
| `path vep_data` | `channel` | `-` | TODO: Describe input |
| `path cadd` | `channel` | `-` | TODO: Describe input |
| `path spliceai` | `channel` | `-` | TODO: Describe input |
| `path dbnsfp` | `channel` | `-` | TODO: Describe input |

## Outputs

| Emit Name | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `-` | `tuple val(sample_name), path ("${sample_name}.ann.vcf.gz"),` | `-` | TODO: Describe output |
| `-` | `path ("${sample_name}.ann.vcf.gz.tbi")` | `-` | TODO: Describe output |

## Parameters (`ext.args` / `params`)

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `ext.args` | `""` | Additional command-line arguments |

## Usage Example

```nextflow
include { annotate_vcf } from '../modules/annotate_vcf'

workflow {
    annotate_vcf (
        // TODO: add input channels
    )
}
```
