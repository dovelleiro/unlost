# exomiser

Scores and prioritizes candidate variants and genes on GRCh38 using **Exomiser CLI (`v15.1.0`)** and sample HPO phenotypes.

## Tool & Resources
* **Container:** `docker://dovelleiro/cbra.exomiser.lirical:0.2`
* **Resources:** `5 CPUs` · `10 GB RAM` (`-Xmx8g`)
* **Publish Directory:** `params.outdir_prioritization` (`mode: 'copy'`)

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple(sample_name, application_properties, yml, algorithm, hpos, vcf, vcf_tbi)` | `tuple` | `[val, file, *.yml, val, val, *.vcf.gz, *.vcf.gz.tbi]` | Sample ID, Exomiser configs, prioritiser algorithm, HPOs, and filtered VCF/index |
| `exomiser_data` | `path` | Directory | Exomiser hg38 and phenotype reference databases |

## Outputs

| Output Channel | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `prioritized` | `tuple` | `[sample_name, algorithm, *.variants.tsv, *.genes.tsv, *.html]` | Variant-level TSV, gene-level TSV, and interactive HTML report per algorithm |

## Usage Example

```nextflow
include { exomiser } from '../modules/exomiser'

workflow {
    exomiser(exomiser_input_ch, params.exomiser_data)
}
```
