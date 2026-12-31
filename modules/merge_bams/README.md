# merge_bams

Merges multiple lane-level BAM files per sample using `samtools merge` (or copies single-lane BAMs directly) and generates a `.bai` index.
Because `bwa_align` preserves an identical `SM` read-group tag across lanes while distinguishing lane `ID`s, multi-lane alignments combine into a unified sample BAM without header collisions.
Skipping `samtools merge` when `bams.size() == 1` avoids unnecessary decompression and recompression overhead for single-lane libraries.

## Tool & Resources
* **Container:** `docker://dovelleiro/cbra.exome:0.1`
* **Resources:** `5 CPUs` · `20 GB RAM`

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple(sample_id, bams)` | `tuple` | `[val, path(bams)]` | Sample identifier and grouped list of lane BAM files |

## Outputs

| Output Channel | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `merged_bam` | `tuple` | `[sample_id, ${sample_id}.merged.bam, ${sample_id}.merged.bam.bai]` | Sample-level merged BAM and BAI index |

## Process Code

```nextflow
process merge_bams {
    container 'docker://dovelleiro/cbra.exom:0.1'
    tag "${sample_id}"
    cpus 5
    memory 20.GB   // For each cpu, 4 Gb of RAM


    input:
    tuple val(sample_id), path(bams)

    output:
    tuple   val(sample_id), path("${sample_id}.merged.bam"), 
            path("${sample_id}.merged.bam.bai")

    script:
    // If a sample only had 1 pair, just rename/copy; otherwise merge
    if (bams.size() == 1) {
        """
        cp ${bams[0]} ${sample_id}.merged.bam
        samtools index ${sample_id}.merged.bam
        """
    } else {
        """
        samtools merge -@ ${task.cpus} ${sample_id}.merged.bam ${bams}
        samtools index ${sample_id}.merged.bam
        """
    }
}
```

## Usage Example

```nextflow
include { merge_bams } from '../modules/merge_bams'

workflow {
    merge_bams(grouped_bams_ch)
}
```
