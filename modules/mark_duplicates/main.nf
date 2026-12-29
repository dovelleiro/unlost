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
