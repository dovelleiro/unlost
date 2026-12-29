process merge_bams {
    container 'docker://dovelleiro/cbra.exome:0.1'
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
