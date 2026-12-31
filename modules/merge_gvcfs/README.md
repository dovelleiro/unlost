# merge_gvcfs

Combines scattered interval GVCF shards back into a single whole-sample indexed GVCF using `gatk MergeVcfs`.
Dynamically assembling `-I` flags from the grouped `gvcf_files` list reconstructs contiguous genome-wide variant and reference confidence blocks after parallel `HaplotypeCaller` execution.
Passing `--CREATE_INDEX true` generates the accompanying `.g.vcf.gz.tbi` index directly in `params.outdir_gvcfs` for downstream joint or single-sample genotyping.

## Tool & Resources
* **Container:** `docker://broadinstitute/gatk:4.6.2.0`
* **Resources:** `2 CPUs` · `5 GB RAM` (`-Xmx4g`)
* **Publish Directory:** `params.wes_outdir_gvcfs` (`mode: 'copy'`)

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple(sample_name, gvcf_files)` | `tuple` | `[val, path(gvcf_files)]` | Sample ID and grouped list of scattered `.g.vcf.gz` files |

## Outputs

| Output Channel | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `merged_gvcf` | `tuple` | `[sample_name, ${sample_name}.g.vcf.gz, ${sample_name}.g.vcf.gz.tbi]` | Whole-sample merged GVCF and index |

## Process Code

```nextflow
process merge_gvcfs {
    container 'docker://broadinstitute/gatk:4.6.2.0'
    publishDir params.wes_outdir_gvcfs, mode: 'copy'
    tag "Merge gVCFs on ${sample_name}"
    cpus 2
    memory 5.GB

    input:
    tuple val(sample_name), path(gvcf_files)

    output:
    tuple val(sample_name), path("${sample_name}.g.vcf.gz"), path("${sample_name}.g.vcf.gz.tbi")

    script:
    """
    gatk --java-options "-Xmx4g" \
        MergeVcfs \
        --CREATE_INDEX true \
        ${gvcf_files.collect { file -> "-I ${file}" }.join(' ')} \
        -O ${sample_name}.g.vcf.gz
    """
}
```

## Usage Example

```nextflow
include { merge_gvcfs } from '../modules/merge_gvcfs'

workflow {
    merge_gvcfs(merge_input)
}
```
