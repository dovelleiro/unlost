process bcftools_norm {
    container 'docker://broadinstitute/gatk:4.6.2.0'
    cpus 2
    memory 4.GB
    tag "bcftools norm on ${sample_name}"

    input:
    tuple val(sample_name), path(vcf), path(vcf_tbi)
    path gatkbundle

    output:
    tuple val(sample_name), path("${sample_name}.norm.vcf.gz"), path("${sample_name}.norm.vcf.gz.tbi")

    script:
    """
    bcftools norm \
        -m -any \
        -f "${gatkbundle}/Homo_sapiens_assembly38.fasta" \
        --check-ref w \
        -Oz -o ${sample_name}.norm.vcf.gz \
        ${vcf}

    tabix -p vcf ${sample_name}.norm.vcf.gz
    """
}
