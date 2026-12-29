# cnv_bam_to_txt

Collects per-interval read counts (`gatk CollectReadCounts --format TSV`) from recalibrated BAM files for downstream CNV detection.

## Tool & Resources
* **Container:** `docker://broadinstitute/gatk:4.6.2.0`
* **Resources:** `5 CPUs` · `20 GB RAM`
* **Publish Directory:** `params.outdir_cnvs` (`mode: 'copy'`)

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple(sample_name, bqsr_bam, bqsr_index, kit)` | `tuple` | `[val, *.bam, *.bai, val]` | Sample ID, recalibrated BAM/BAI, and capture kit (`"WGS"` or interval list) |
| `gatkbundle` | `path` | Directory | Reference FASTA and `wgs_calling_regions.hg38.interval_list` |

## Outputs

| Output Channel | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `read_counts` | `tuple` | `[sample_name, ${sample_name}.tsv]` | Sample ID and TSV table of read counts across target intervals |

## Usage Example

```nextflow
include { cnv_bam_to_txt } from '../modules/cnv_bam_to_txt'

workflow {
    cnv_bam_to_txt(cnv_input_ch, gatk_bundle_ch)
}
```
