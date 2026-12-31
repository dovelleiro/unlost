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
