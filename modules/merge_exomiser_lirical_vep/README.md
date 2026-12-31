# merge_exomiser_lirical_vep

Integrates variant- and gene-level prioritization scores from **Exomiser (`phenixPrioritiser` and `hiPhivePrioritiser`)**, **LIRICAL**, and **VEP** annotations into a unified master TSV table via `merge_exomiser_lirical_vep.R`.
This harmonization step joins phenotype-driven gene and variant rankings across complementary algorithms with detailed functional, population frequency, and in-silico pathogenicity metrics.
The resulting `${sample_name}.master_annotated.tsv` file serves as the consolidated analytical table for downstream clinical Excel reporting (`exomiser_lirical_vep_Excel`).

## Tool & Resources
* **Container:** `docker://dovelleiro/rbase`
* **Resources:** `4 CPUs` · `8 GB RAM`
* **Publish Directory:** `params.wes_merged_results` (`mode: 'copy'`)

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple(sample_name, phenix_variants, hiphive_variants, phenix_genes, hiphive_genes, lirical_tsv, vep_txt)` | `tuple` | `[val, *.tsv, *.tsv, *.tsv, *.tsv, *.tsv, *.txt]` | Sample ID, Exomiser phenix/hiPhive variant & gene TSVs, LIRICAL TSV, and VEP tabular output |

## Outputs

| Output Channel | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `master_tsv` | `tuple` | `[sample_name, ${sample_name}.master_annotated.tsv]` | Sample ID and merged master variant prioritization TSV |

## Process Code

```nextflow
process merge_exomiser_lirical_vep {
    container 'docker://dovelleiro/rbase'
    publishDir params.wes_merged_results, mode: 'copy'
    cpus 4
    memory 8.GB
    tag "Merge Exomiser + LIRICAL + VEP on ${sample_name}"

    input:
    tuple val(sample_name),
          path(phenix_variants),
          path(hiphive_variants),
          path(phenix_genes),
          path(hiphive_genes),
          path(lirical_tsv),
          path(vep_txt)

    output:
    tuple val(sample_name),
          path("${sample_name}.master_annotated.tsv")

    script:
    """
   
    merge_exomiser_lirical_vep.R \
        "${sample_name}" \
        "${phenix_variants}" \
        "${hiphive_variants}" \
        "${phenix_genes}" \
        "${hiphive_genes}" \
        "${lirical_tsv}" \
        "${vep_txt}"
    """
}
```

## Usage Example

```nextflow
include { merge_exomiser_lirical_vep } from '../modules/merge_exomiser_lirical_vep'

workflow {
    merge_exomiser_lirical_vep(merge_input_ch)
}
```
