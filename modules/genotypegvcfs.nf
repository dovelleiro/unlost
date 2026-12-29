process genotypegvcfs {
   container 'docker://broadinstitute/gatk:4.6.2.0'
   cpus 5
   memory 10.GB
   tag "Genotypegvcfs on ${sample_name}"

    input:
         tuple val(sample_name), path (gvcf), path (gvcb_tbi)
         path(gatkbundle)

    output:
        tuple val(sample_name), path ("${sample_name}.vcf.gz"), path ("${sample_name}.vcf.gz.tbi")
    
    script:
    """
        gatk --java-options "-Xmx8g" \
        GenotypeGVCFs \
        -R "${gatkbundle}/Homo_sapiens_assembly38.fasta" \
        -V ${gvcf} \
        -O "${sample_name}.vcf.gz"
    """
 }
