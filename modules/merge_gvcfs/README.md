# merge_gvcfs

Combines scattered interval GVCF shards back into a single whole-sample indexed GVCF using `gatk MergeVcfs`.

## Tool & Resources
* **Container:** `docker://broadinstitute/gatk:4.6.2.0`
* **Resources:** `2 CPUs` · `5 GB RAM` (`-Xmx4g`)
* **Publish Directory:** `params.outdir_gvcfs` (`mode: 'copy'`)

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple(sample_name, gvcf_files)` | `tuple` | `[val, path(gvcf_files)]` | Sample ID and grouped list of scattered `.g.vcf.gz` files |

## Outputs

| Output Channel | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `merged_gvcf` | `tuple` | `[sample_name, ${sample_name}.g.vcf.gz, ${sample_name}.g.vcf.gz.tbi]` | Whole-sample merged GVCF and index |

## Usage Example

```nextflow
include { merge_gvcfs } from '../modules/merge_gvcfs'

workflow {
    merge_gvcfs(merge_input)
}
```
