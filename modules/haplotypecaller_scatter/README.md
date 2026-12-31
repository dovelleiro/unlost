# haplotypecaller_scatter

Runs `gatk HaplotypeCaller` in `-ERC GVCF` mode on a single genomic interval shard (`--max-alternate-alleles 3 --read-filter OverclippedReadFilter`).
Local de-novo haplotype assembly is parallelized across interval splits produced by `split_intervals` to accelerate germline SNV and indel discovery.
Each scatter shard outputs a compressed, Tabix-indexed per-interval GVCF (`${sample_name}_${interval_file.baseName}.g.vcf.gz`) for subsequent consolidation in `merge_gvcfs`.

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

## Process Code

```nextflow
process haplotypecaller_scatter {
    container 'docker://broadinstitute/gatk:4.6.2.0'
    cpus 5
    memory 10.GB
    tag "HaplotypeCaller scatter on ${sample_name} - ${interval_file.baseName}"

    input:
    tuple val(sample_name), path(dedup_bam), path(dedup_bam_index), path(interval_file)
    path gatkbundle

    output:
    tuple val(sample_name), path("${sample_name}_${interval_file.baseName}.g.vcf.gz"),
            path("${sample_name}_${interval_file.baseName}.g.vcf.gz.tbi")

    script:
    """
    gatk --java-options "-Xmx8g" \
        HaplotypeCaller \
        -R "${gatkbundle}/Homo_sapiens_assembly38.fasta" \
        -I ${dedup_bam} \
        -O ${sample_name}_${interval_file.baseName}.g.vcf.gz \
        -ERC GVCF \
        -L ${interval_file} \
        --max-alternate-alleles 3 \
        --read-filter OverclippedReadFilter
    """
}
```

## Usage Example

```nextflow
include { haplotypecaller_scatter } from '../modules/haplotypecaller_scatter'

workflow {
    haplotypecaller_scatter(haplo_input, gatk_bundle_ch)
}
```
