# haplotypecaller_scatter

TODO: Add a brief description of what `haplotypecaller_scatter` does.

## Tool & Container
* **Container:** `docker://broadinstitute/gatk:4.6.2.0`

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple val(sample_name), path(dedup_bam), path(dedup_bam_index), path(interval_file)` | `channel` | `-` | TODO: Describe input |
| `path gatkbundle` | `channel` | `-` | TODO: Describe input |

## Outputs

| Emit Name | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `-` | `tuple val(sample_name), path("${sample_name}_${interval_file.baseName}.g.vcf.gz"),` | `-` | TODO: Describe output |
| `-` | `path("${sample_name}_${interval_file.baseName}.g.vcf.gz.tbi")` | `-` | TODO: Describe output |

## Parameters (`ext.args` / `params`)

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `ext.args` | `""` | Additional command-line arguments |

## Usage Example

```nextflow
include { haplotypecaller_scatter } from '../modules/haplotypecaller_scatter'

workflow {
    haplotypecaller_scatter (
        // TODO: add input channels
    )
}
```
