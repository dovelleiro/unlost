process split_intervals {
    container 'docker://broadinstitute/gatk:4.6.2.0'
    tag "Split intervals for ${sample_name}"
    cpus 1
    memory 4.GB

    input:
    tuple val(sample_name), path(dedup_bam), path(dedup_bam_index), val(kit)
    path gatkbundle

    output:
    tuple   val(sample_name), path("interval_files/*.interval_list"), 
            path(dedup_bam), path(dedup_bam_index)

    script:
    def intervals
    if(kit=="WGS"){
        intervals ="${gatkbundle}/wgs_calling_regions.hg38.interval_list"
        
    }
    else{
        intervals = kit 
    }
    """
    gatk --java-options "-Xmx3g" SplitIntervals \
        -R "${gatkbundle}/Homo_sapiens_assembly38.fasta" \
        -L ${intervals} \
        -ip 100 \
        --scatter-count ${params.scatter_count} \
        -O interval_files
    """
}
