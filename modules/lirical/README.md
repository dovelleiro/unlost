# lirical

Computes likelihood-ratio clinical interpretation scores for candidate diseases, genes, and variants on GRCh38 using **LIRICAL CLI (`v2.4.2`)** and observed HPO terms.
It integrates patient phenotype specificity with Exomiser hg38 variant databases to quantify post-test probability and composite likelihood ratios per candidate diagnosis.
Outputs include both a machine-readable TSV table and an interactive HTML report published directly to `params.outdir_prioritization`.

## Tool & Resources
* **Container:** `docker://dovelleiro/cbra.exomiser.lirical:0.2`
* **Resources:** `4 CPUs` · `8 GB RAM`
* **Publish Directory:** `params.wes_outdir_prioritization` (`mode: 'copy'`)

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

## Process Code

```nextflow
process lirical {
    container 'docker://dovelleiro/cbra.exomiser.lirical:0.2'
    publishDir params.wes_outdir_prioritization, mode: 'copy'
    cpus 4
    memory 8.GB
    tag "LIRICAL on ${sample_name}"

    input:
    tuple val(sample_name), path(vcf), path(vcf_tbi), val(hpos)
    path lirical_data
    path exomiser_data
    val  exomiser_data_version


    output:
    tuple val(sample_name),
          path("${sample_name}_lirical.tsv"),
          path("${sample_name}_lirical.html"), emit: results

    script:
   
     """
    java -jar /lirical/lirical-cli-2.4.2.jar prioritize \
    --assembly hg38 \
    --data ${lirical_data} \
    --exomiser-hg38-dir ${exomiser_data}/${exomiser_data_version}_hg38 \
    --exomiser-hg38 ${exomiser_data}/${exomiser_data_version}_hg38/${exomiser_data_version}_hg38_variants.mv.db \
    --prefix ${sample_name}_lirical \
    --observed-phenotypes ${hpos} \
    -f html -f tsv \
    --vcf ${vcf}
    """
}
```

## Usage Example

```nextflow
include { lirical } from '../modules/lirical'

workflow {
    lirical(lirical_input_ch, params.lirical_data, params.exomiser_data, params.exomiser_data_version)
}
```
