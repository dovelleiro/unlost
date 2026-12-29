process haplotypecaller_scatter {
    container 'docker://broadinstitute/gatk:4.6.2.0'
    cpus 5
    memory 10.GB
    tag "HaplotypeCaller scatter on ${sample_name} - ${interval_file.baseName}"

    input:
    tuple val(sample_name), path(dedup_bam), path(dedup_bam_index), path(interval_file)
    path gatkbundle

    output:
    tuple val(sample_name), path("${sample_name}_${interval_file.baseName}.g.vcf.gz"),
            path("${sample_name}_${interval_file.baseName}.g.vcf.gz.tbi")

    script:
    """
    gatk --java-options "-Xmx8g" \
        HaplotypeCaller \
        -R "${gatkbundle}/Homo_sapiens_assembly38.fasta" \
        -I ${dedup_bam} \
        -O ${sample_name}_${interval_file.baseName}.g.vcf.gz \
        -ERC GVCF \
        -L ${interval_file} \
        --max-alternate-alleles 3 \
        --read-filter OverclippedReadFilter
    """
}
