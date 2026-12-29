process cnv_bam_to_txt{
    container 'docker://broadinstitute/gatk:4.6.2.0'
    publishDir params.outdir_cnvs, mode: 'copy'
    cpus 5
    memory 20.GB
    tag "CNV bam to tsv on ${sample_name}"

    input:
        tuple val(sample_name), path (bqsr_bam), path (bqsr_index), val(kit)
        path gatkbundle
    
    output:
        tuple val(sample_name), path ("${sample_name}.tsv")
    
    script:
    def intervals
    if(kit=="WGS"){
        intervals ="${gatkbundle}/wgs_calling_regions.hg38.interval_list"
    }
    else{
        intervals = kit 
    }
    """
    gatk --java-options "-XX:ParallelGCThreads=1" \
    CollectReadCounts \
    -L ${intervals} \
    -R "${gatkbundle}/Homo_sapiens_assembly38.fasta" \
    -imr OVERLAPPING_ONLY \
    -I  ${bqsr_bam} \
    --format TSV \
    -O ${sample_name}.tsv;  
    """
}
