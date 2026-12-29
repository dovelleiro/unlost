# exomiser_lirical_vep_Excel

TODO: Add a brief description of what `exomiser_lirical_vep_Excel` does.

## Tool & Container
* **Container:** `docker://dovelleiro/rbase`

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple val(sample_name), path(tsv)` | `channel` | `-` | TODO: Describe input |

## Outputs

| Emit Name | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `-` | `tuple val(sample_name), path("${sample_name}.master_annotated.xlsx")` | `-` | TODO: Describe output |

## Parameters (`ext.args` / `params`)

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `ext.args` | `""` | Additional command-line arguments |

## Usage Example

```nextflow
include { exomiser_lirical_vep_Excel } from '../modules/exomiser_lirical_vep_Excel'

workflow {
    exomiser_lirical_vep_Excel (
        // TODO: add input channels
    )
}
```
