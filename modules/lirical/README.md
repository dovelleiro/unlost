# lirical

TODO: Add a brief description of what `lirical` does.

## Tool & Container
* **Container:** `docker://dovelleiro/cbra.exomiser.lirical:0.2`

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple val(sample_name), path(vcf), path(vcf_tbi), val(hpos)` | `channel` | `-` | TODO: Describe input |
| `path lirical_data` | `channel` | `-` | TODO: Describe input |
| `path exomiser_data` | `channel` | `-` | TODO: Describe input |
| `val  exomiser_data_version` | `channel` | `-` | TODO: Describe input |

## Outputs

| Emit Name | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `-` | `tuple val(sample_name),` | `-` | TODO: Describe output |
| `-` | `path("${sample_name}_lirical.tsv"),` | `-` | TODO: Describe output |
| `results` | `path("${sample_name}_lirical.html")` | `-` | TODO: Describe output |

## Parameters (`ext.args` / `params`)

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `ext.args` | `""` | Additional command-line arguments |

## Usage Example

```nextflow
include { lirical } from '../modules/lirical'

workflow {
    lirical (
        // TODO: add input channels
    )
}
```
