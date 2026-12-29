# MULTIQC

TODO: Add a brief description of what `MULTIQC` does.

## Tool & Container
* **Container:** `docker://dovelleiro/cbra.qc_trimm:0.1`

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `path '*'` | `channel` | `-` | TODO: Describe input |
| `val(suffix)` | `channel` | `-` | TODO: Describe input |

## Outputs

| Emit Name | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `-` | `path "multiqc_report_${suffix}.html"` | `-` | TODO: Describe output |

## Parameters (`ext.args` / `params`)

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `ext.args` | `""` | Additional command-line arguments |

## Usage Example

```nextflow
include { MULTIQC } from '../modules/MULTIQC'

workflow {
    MULTIQC (
        // TODO: add input channels
    )
}
```
