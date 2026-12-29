# split_intervals

Divides target genomic intervals (padded with `-ip 100`) into `params.scatter_count` sub-interval lists using `gatk SplitIntervals` for parallel variant calling.

## Tool & Resources
* **Container:** `docker://broadinstitute/gatk:4.6.2.0`
* **Resources:** `1 CPU` · `4 GB RAM` (`-Xmx3g`)

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple(sample_name, dedup_bam, dedup_bam_index, kit)` | `tuple` | `[val, *.bam, *.bai, val]` | Sample ID, analysis-ready BAM/BAI (passed through), and target kit |
| `gatkbundle` | `path` | Directory | Reference FASTA and WGS calling regions |

## Outputs

| Output Channel | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `scattered_intervals` | `tuple` | `[sample_name, interval_files/*.interval_list, bam, bai]` | Sample ID, list of split `.interval_list` files, and associated BAM/BAI |

## Parameters

| Parameter | Description |
| :--- | :--- |
| `params.scatter_count` | Number of interval shards generated per sample |

## Usage Example

```nextflow
include { split_intervals } from '../modules/split_intervals'

workflow {
    split_intervals(split_intervals_data, gatk_bundle_ch)
}
```
