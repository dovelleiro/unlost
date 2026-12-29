# exomiser

TODO: Add a brief description of what `exomiser` does.

## Tool & Container
* **Container:** `docker://dovelleiro/cbra.exomiser.lirical:0.2`

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple   val(sample_name), path (application_properties), path (yml),` | `channel` | `-` | TODO: Describe input |
| `val (algorithm), val (hpos), path (vcf), path (vcf_tbi)` | `channel` | `-` | TODO: Describe input |
| `path (exomiser_data)` | `channel` | `-` | TODO: Describe input |

## Outputs

| Emit Name | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `-` | `tuple val(sample_name), val(algorithm),` | `-` | TODO: Describe output |
| `-` | `path ("${sample_name}_exomiser_${algorithm}.variants.tsv"),` | `-` | TODO: Describe output |
| `-` | `path ("${sample_name}_exomiser_${algorithm}.genes.tsv"),` | `-` | TODO: Describe output |
| `-` | `path ("${sample_name}_exomiser_${algorithm}.html")` | `-` | TODO: Describe output |

## Parameters (`ext.args` / `params`)

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `ext.args` | `""` | Additional command-line arguments |

## Usage Example

```nextflow
include { exomiser } from '../modules/exomiser'

workflow {
    exomiser (
        // TODO: add input channels
    )
}
```
