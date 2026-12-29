# cnv_bam_to_txt

TODO: Add a brief description of what `cnv_bam_to_txt` does.

## Tool & Container
* **Container:** `docker://broadinstitute/gatk:4.6.2.0`

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple val(sample_name), path (bqsr_bam), path (bqsr_index), val(kit)` | `channel` | `-` | TODO: Describe input |
| `path gatkbundle` | `channel` | `-` | TODO: Describe input |

## Outputs

| Emit Name | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `-` | `tuple val(sample_name), path ("${sample_name}.tsv")` | `-` | TODO: Describe output |

## Parameters (`ext.args` / `params`)

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `ext.args` | `""` | Additional command-line arguments |

## Usage Example

```nextflow
include { cnv_bam_to_txt } from '../modules/cnv_bam_to_txt'

workflow {
    cnv_bam_to_txt (
        // TODO: add input channels
    )
}
```
