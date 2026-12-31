process bqsr_ApplyBQSR {
    container 'docker://broadinstitute/gatk:4.6.2.0'
    publishDir params.wes_outdir_bams, mode: 'copy'
    cpus 5
    memory 10.GB
    tag "BQSR on ${sample_name}"

    input:
    tuple   val(sample_name), path (table_bqsr), 
            path (dedup_bam), path (dedup_bam_index), val(kit)
    path(gatkbundle)

    output:
    tuple val(sample_name), path ("${sample_name}_bqsr.bam"), path ("${sample_name}_bqsr.bai")
    
    script:
    def intervals
    if(kit=="WGS"){
        intervals ="${gatkbundle}/wgs_calling_regions.hg38.interval_list"
    }
    else{
        intervals = kit 
    }
    """
    gatk --java-options "-Xmx8g" \
            ApplyBQSR \
            --create-output-bam-md5 \
            --add-output-sam-program-record \
            --create-output-bam-index true \
            -R "${gatkbundle}/Homo_sapiens_assembly38.fasta" \
            -I ${dedup_bam} \
            --use-original-qualities \
            -O ${sample_name}_bqsr.bam \
            -bqsr ${table_bqsr} \
            -L ${intervals} -ip 100 \
            --static-quantized-quals 10 --static-quantized-quals 20 --static-quantized-quals 30

    """

}
