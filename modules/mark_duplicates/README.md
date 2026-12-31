# mark_duplicates

Flags PCR and optical duplicates (`--optical-duplicate-pixel-distance 2500`) using `gatk MarkDuplicatesSpark` with dynamic CPU/memory scaling for `WGS` vs targeted capture kits.
Executing locally via Spark (`--spark-master local[${task.cpus}]`) accelerates duplicate tagging and automatically reserves 2 GB of RAM overhead below `task.memory` for the JVM heap.
It emits an indexed, duplicate-marked BAM (`${sample_name}_dedup.bam`) alongside a duplicate metrics file (`${sample_name}_dedup_metrics.txt`) for MultiQC aggregation.

## Tool & Resources
* **Container:** `docker://broadinstitute/gatk:4.6.2.0`
* **Resources:** `10 CPUs / 40 GB RAM` for `WGS`; `4 CPUs / 12 GB RAM` for WES/targeted kits

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple(sample_name, sorted_bam, sorted_bam_index, kit)` | `tuple` | `[val, *.bam, *.bai, val]` | Sample ID, merged BAM/BAI, and capture kit string (`"WGS"` or BED/interval path) |

## Outputs

| Output Channel | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `dedup_bam` | `tuple` | `[sample_name, ${sample_name}_dedup.bam, ${sample_name}_dedup.bam.bai]` | Duplicate-marked BAM and index |

## Process Code

```nextflow
process mark_duplicates {
    container 'docker://broadinstitute/gatk:4.6.2.0'
    cpus { kit == 'WGS' ? 10 : 4 }
    memory { kit == 'WGS' ? 40.GB : 12.GB }
    tag "MarkDuplicates SPARK on ${sample_name}"

    input:
    tuple val(sample_name), path(sorted_bam), path(sorted_bam_index), val(kit)

    output:
    tuple val(sample_name), path("${sample_name}_dedup.bam"), 
          path("${sample_name}_dedup.bam.bai")
    
    script:
    """
    gatk --java-options "-Xmx${task.memory.toGiga() - 2}g" MarkDuplicatesSpark --spark-master local[${task.cpus}] \
        -I ${sorted_bam} \
        -O ${sample_name}_dedup.bam \
        --tmp-dir . \
        --create-output-bam-index true \
        --read-validation-stringency SILENT \
        --optical-duplicate-pixel-distance 2500 \
        --metrics-file ${sample_name}_dedup_metrics.txt
    """
}
```

## Usage Example

```nextflow
include { mark_duplicates } from '../modules/mark_duplicates'

workflow {
    mark_duplicates(mark_dup_input_ch)
}
```
