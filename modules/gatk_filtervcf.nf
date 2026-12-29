process gatk_filtervcf {
   container 'docker://broadinstitute/gatk:4.6.2.0'
    errorStrategy 'retry'
    maxRetries 3
    cpus 5
    memory 10.GB
    tag "GATK filter on ${sample_name}"

    input:
    tuple val(sample_name), path (vcf), path (vcf_tbi)

    output:
    tuple val(sample_name), path ("${sample_name}.filtered.vcf.gz"), path ("${sample_name}.filtered.vcf.gz.tbi") 
    
    script:
    """
    gatk --java-options "-Xmx8g" \
     SelectVariants \
    -V ${vcf} \
    -select-type SNP \
    -O ${sample_name}.snps.vcf.gz;

    gatk --java-options "-Xmx8g" \
     SelectVariants \
    -V ${vcf} \
    -select-type INDEL  \
    -O ${sample_name}.indels.vcf.gz;

    gatk --java-options "-Xmx8g" \
    VariantFiltration \
    -V ${sample_name}.snps.vcf.gz \
    -filter "QD < 2.0" --filter-name "QD2" \
    -filter "QUAL < 30.0" --filter-name "QUAL30" \
    -filter "SOR > 3.0" --filter-name "SOR3" \
    -filter "FS > 60.0" --filter-name "FS60" \
    -filter "MQ < 40.0" --filter-name "MQ40" \
    -filter "MQRankSum < -12.5" --filter-name "MQRankSum-12.5" \
    -filter "ReadPosRankSum < -8.0" --filter-name "ReadPosRankSum-8" \
    -O ${sample_name}.snps_filtered.vcf.gz;

    gatk --java-options "-Xmx8g" \
    VariantFiltration \
    -V ${sample_name}.indels.vcf.gz \
    -filter "QD < 2.0" --filter-name "QD2" \
    -filter "QUAL < 30.0" --filter-name "QUAL30" \
    -filter "FS > 200.0" --filter-name "FS200" \
    -filter "ReadPosRankSum < -20.0" --filter-name "ReadPosRankSum-20" \
    -O ${sample_name}.indels_filtered.vcf.gz;


    gatk --java-options "-Xmx8g" \
    MergeVcfs --VERBOSITY ERROR \
    -I ${sample_name}.snps_filtered.vcf.gz \
    -I ${sample_name}.indels_filtered.vcf.gz \
    -O ${sample_name}.filtered.vcf.gz; 
    """
 }
