process bqsr_BaseRecalibrator {
    container 'docker://broadinstitute/gatk:4.6.2.0'
    publishDir params.wes_outdir_bams, mode: 'copy'
    cpus 5
    memory 10.GB
    tag "BQSR on ${sample_name}"

    input:
    tuple val (sample_name), path (dedup_bam), path (dedup_bam_index), val (kit) 
    path gatkbundle // Pass reference fasta + bwa index files (.amb, .ann, .bwt, .pac, .sa)
                    // and also known_sites_1,2,3 with their indexes

    output:
    tuple val(sample_name), path ("${sample_name}_table_bqsr")
    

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
        BaseRecalibrator \
        -R "${gatkbundle}/Homo_sapiens_assembly38.fasta" \
        -I ${dedup_bam} \
        --use-original-qualities \
        -O ${sample_name}_table_bqsr \
        --known-sites "${gatkbundle}/Homo_sapiens_assembly38.dbsnp138.vcf" \
        --known-sites "${gatkbundle}/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz" \
        --known-sites "${gatkbundle}/1000G_phase1.snps.high_confidence.hg38.vcf.gz" \
        -L ${intervals} -ip 100
    """
}
