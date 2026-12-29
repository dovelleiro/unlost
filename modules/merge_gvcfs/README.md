# merge_gvcfs

TODO: Add a brief description of what `merge_gvcfs` does.

## Tool & Container
* **Container:** `docker://broadinstitute/gatk:4.6.2.0`

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple val(sample_name), path(gvcf_files)` | `channel` | `-` | TODO: Describe input |

## Outputs

| Emit Name | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `-` | `tuple val(sample_name), path("${sample_name}.g.vcf.gz"), path("${sample_name}.g.vcf.gz.tbi")` | `-` | TODO: Describe output |

## Parameters (`ext.args` / `params`)

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `ext.args` | `""` | Additional command-line arguments |

## Usage Example

```nextflow
include { merge_gvcfs } from '../modules/merge_gvcfs'

workflow {
    merge_gvcfs (
        // TODO: add input channels
    )
}
```
