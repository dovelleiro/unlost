# bqsr_BaseRecalibrator

Generates a Base Quality Score Recalibration (BQSR) model table using GATK `BaseRecalibrator` against dbSNP138, Mills/1000G indels, and 1000G phase 1 high-confidence SNPs.

## Tool & Resources
* **Container:** `docker://broadinstitute/gatk:4.6.2.0`
* **Resources:** `5 CPUs` · `10 GB RAM` (`-Xmx8g`)
* **Publish Directory:** `params.outdir_bams` (`mode: 'copy'`)

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple(sample_name, dedup_bam, dedup_bam_index, kit)` | `tuple` | `[val, *.bam, *.bai, val]` | Sample ID, deduplicated BAM/BAI, and capture kit (`"WGS"` or interval path, padded with `-ip 100`) |
| `gatkbundle` | `path` | Directory | Reference FASTA and known-sites VCFs (`dbsnp138`, `Mills_and_1000G`, `1000G_phase1`) |

## Outputs

| Output Channel | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `recal_table` | `tuple` | `[sample_name, ${sample_name}_table_bqsr]` | Sample ID and GATK BQSR recalibration table |

## Usage Example

```nextflow
include { bqsr_BaseRecalibrator } from '../modules/bqsr_BaseRecalibrator'

workflow {
    bqsr_BaseRecalibrator(bqsr_input_ch, gatk_bundle_ch)
}
```
