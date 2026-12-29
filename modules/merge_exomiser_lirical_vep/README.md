# merge_exomiser_lirical_vep

Integrates variant- and gene-level prioritization scores from **Exomiser (`phenixPrioritiser` and `hiPhivePrioritiser`)**, **LIRICAL**, and **VEP** annotations into a unified master TSV table via `merge_exomiser_lirical_vep.R`.

## Tool & Resources
* **Container:** `docker://dovelleiro/rbase`
* **Resources:** `4 CPUs` · `8 GB RAM`
* **Publish Directory:** `params.merged_results` (`mode: 'copy'`)

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple(sample_name, phenix_variants, hiphive_variants, phenix_genes, hiphive_genes, lirical_tsv, vep_txt)` | `tuple` | `[val, *.tsv, *.tsv, *.tsv, *.tsv, *.tsv, *.txt]` | Sample ID, Exomiser phenix/hiPhive variant & gene TSVs, LIRICAL TSV, and VEP tabular output |

## Outputs

| Output Channel | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `master_tsv` | `tuple` | `[sample_name, ${sample_name}.master_annotated.tsv]` | Sample ID and merged master variant prioritization TSV |

## Usage Example

```nextflow
include { merge_exomiser_lirical_vep } from '../modules/merge_exomiser_lirical_vep'

workflow {
    merge_exomiser_lirical_vep(merge_input_ch)
}
```
