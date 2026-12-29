# bqsr_ApplyBQSR

Applies the BQSR recalibration table to produce analysis-ready BAM files with binned quality scores (`--static-quantized-quals 10 20 30`) and MD5 checksums.

## Tool & Resources
* **Container:** `docker://broadinstitute/gatk:4.6.2.0`
* **Resources:** `5 CPUs` · `10 GB RAM` (`-Xmx8g`)
* **Publish Directory:** `params.outdir_bams` (`mode: 'copy'`)

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple(sample_name, table_bqsr, dedup_bam, dedup_bam_index, kit)` | `tuple` | `[val, file, *.bam, *.bai, val]` | Sample ID, BQSR table, deduplicated BAM/BAI, and target kit (`"WGS"` or interval file) |
| `gatkbundle` | `path` | Directory | Reference directory containing `Homo_sapiens_assembly38.fasta` and WGS calling regions |

## Outputs

| Output Channel | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `bqsr_bam` | `tuple` | `[sample_name, ${sample_name}_bqsr.bam, ${sample_name}_bqsr.bai]` | Recalibrated BAM and BAI index |

## Usage Example

```nextflow
include { bqsr_ApplyBQSR } from '../modules/bqsr_ApplyBQSR'

workflow {
    bqsr_ApplyBQSR(apply_bqsr_input_ch, gatk_bundle_ch)
}
```
