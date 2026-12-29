# haplotypecaller_scatter

Runs `gatk HaplotypeCaller` in `-ERC GVCF` mode on a single genomic interval shard (`--max-alternate-alleles 3 --read-filter OverclippedReadFilter`).

## Tool & Resources
* **Container:** `docker://broadinstitute/gatk:4.6.2.0`
* **Resources:** `5 CPUs` · `10 GB RAM` (`-Xmx8g`)

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple(sample_name, dedup_bam, dedup_bam_index, interval_file)` | `tuple` | `[val, *.bam, *.bai, *.interval_list]` | Sample ID, recalibrated BAM/BAI, and a single scattered interval file |
| `gatkbundle` | `path` | Directory | Reference directory containing `Homo_sapiens_assembly38.fasta` |

## Outputs

| Output Channel | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `gvcf_shard` | `tuple` | `[sample_name, ${sample_name}_${interval}.g.vcf.gz, *.g.vcf.gz.tbi]` | Per-interval GVCF and Tabix index |

## Usage Example

```nextflow
include { haplotypecaller_scatter } from '../modules/haplotypecaller_scatter'

workflow {
    haplotypecaller_scatter(haplo_input, gatk_bundle_ch)
}
```
