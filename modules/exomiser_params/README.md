# exomiser_params

TODO: Add a brief description of what `exomiser_params` does.

## Tool & Container
* **Container:** `docker://dovelleiro/cbra.exomiser.lirical:0.2`

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple val(sample_name), val(hpos), val (algorithm)` | `channel` | `-` | TODO: Describe input |
| `path (exomiser_data)` | `channel` | `-` | TODO: Describe input |
| `val  (exomiser_data_version)` | `channel` | `-` | TODO: Describe input |

## Outputs

| Emit Name | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `-` | `tuple val(sample_name), path ("application.properties"),` | `-` | TODO: Describe output |
| `-` | `path ("${sample_name}.${algorithm}.yml"), val(algorithm), val (hpos)` | `-` | TODO: Describe output |

## Parameters (`ext.args` / `params`)

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `ext.args` | `""` | Additional command-line arguments |

## Usage Example

```nextflow
include { exomiser_params } from '../modules/exomiser_params'

workflow {
    exomiser_params (
        // TODO: add input channels
    )
}
```
