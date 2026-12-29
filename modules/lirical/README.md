# lirical

Computes likelihood-ratio clinical interpretation scores for candidate diseases, genes, and variants on GRCh38 using **LIRICAL CLI (`v2.4.2`)** and observed HPO terms.

## Tool & Resources
* **Container:** `docker://dovelleiro/cbra.exomiser.lirical:0.2`
* **Resources:** `4 CPUs` · `8 GB RAM`
* **Publish Directory:** `params.outdir_prioritization` (`mode: 'copy'`)

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple(sample_name, vcf, vcf_tbi, hpos)` | `tuple` | `[val, *.vcf.gz, *.vcf.gz.tbi, val]` | Sample ID, filtered VCF/index, and observed HPO phenotype terms |
| `lirical_data` | `path` | Directory | LIRICAL reference data directory |
| `exomiser_data` | `path` | Directory | Exomiser hg38 variant database directory |
| `exomiser_data_version` | `val` | String | Exomiser hg38 database version identifier |

## Outputs

| Emit Name | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `results` | `tuple` | `[sample_name, ${sample_name}_lirical.tsv, ${sample_name}_lirical.html]` | Sample ID, ranked LIRICAL TSV table, and interactive HTML report |

## Usage Example

```nextflow
include { lirical } from '../modules/lirical'

workflow {
    lirical(lirical_input_ch, params.lirical_data, params.exomiser_data, params.exomiser_data_version)
}
```
