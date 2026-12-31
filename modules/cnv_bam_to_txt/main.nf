process cnv_bam_to_txt {
    container 'docker://broadinstitute/gatk:4.6.2.0'
    publishDir params.wes_outdir_cnvs, mode: 'copy'
    cpus 4
    memory 10.GB
    tag "CNV txt generation on ${sample_name}"

    input:
        tuple val(sample_name), path(bam), path(bai), val(kit)
        path(gatkbundle)

    output:
        tuple val(sample_name), path("${sample_name}.tsv")

    script:
    def intervals  = (kit == "WGS") ? "${gatkbundle}/wgs_calling_regions.hg38.interval_list" : kit
    def bin_length = (kit == "WGS") ? 1000 : 0
    def padding    = (kit == "WGS") ? 0 : 250
    """
    gatk PreprocessIntervals \
        -R "${gatkbundle}/Homo_sapiens_assembly38.fasta" \
        -L ${intervals} \
        --bin-length ${bin_length} \
        --padding ${padding} \
        -imr OVERLAPPING_ONLY \
        -O targets.preprocessed.interval_list

    gatk CollectReadCounts \
        -L targets.preprocessed.interval_list \
        -R "${gatkbundle}/Homo_sapiens_assembly38.fasta" \
        -imr OVERLAPPING_ONLY \
        -I ${bam} \
        --format TSV \
        -O ${sample_name}.tsv
    """
}

