# vcf_to_text

TODO: Add a brief description of what `vcf_to_text` does.

## Tool & Container
* **Container:** `docker://dovelleiro/cbra.bcftools:1.23`

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple val(sample_name), path (vcf), path (vcf_tbi)` | `channel` | `-` | TODO: Describe input |

## Outputs

| Emit Name | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `-` | `tuple val(sample_name), path ("${sample_name}.txt")` | `-` | TODO: Describe output |

## Parameters (`ext.args` / `params`)

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `ext.args` | `""` | Additional command-line arguments |

## Usage Example

```nextflow
include { vcf_to_text } from '../modules/vcf_to_text'

workflow {
    vcf_to_text (
        // TODO: add input channels
    )
}
```
