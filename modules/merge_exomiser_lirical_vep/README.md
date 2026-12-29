# merge_exomiser_lirical_vep

TODO: Add a brief description of what `merge_exomiser_lirical_vep` does.

## Tool & Container
* **Container:** `docker://dovelleiro/rbase`

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple val(sample_name),` | `channel` | `-` | TODO: Describe input |
| `path(phenix_variants),` | `channel` | `-` | TODO: Describe input |
| `path(hiphive_variants),` | `channel` | `-` | TODO: Describe input |
| `path(phenix_genes),` | `channel` | `-` | TODO: Describe input |
| `path(hiphive_genes),` | `channel` | `-` | TODO: Describe input |
| `path(lirical_tsv),` | `channel` | `-` | TODO: Describe input |
| `path(vep_txt)` | `channel` | `-` | TODO: Describe input |

## Outputs

| Emit Name | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `-` | `tuple val(sample_name),` | `-` | TODO: Describe output |
| `-` | `path("${sample_name}.master_annotated.tsv")` | `-` | TODO: Describe output |

## Parameters (`ext.args` / `params`)

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `ext.args` | `""` | Additional command-line arguments |

## Usage Example

```nextflow
include { merge_exomiser_lirical_vep } from '../modules/merge_exomiser_lirical_vep'

workflow {
    merge_exomiser_lirical_vep (
        // TODO: add input channels
    )
}
```
