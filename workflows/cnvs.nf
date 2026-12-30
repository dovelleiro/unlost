#!/usr/bin/env nextflow

// nextflow run dovelleiro/unlost -profile mipc -r dev -latest --workflow cnvs --samples cnvs_samples.txt -resume
nextflow.enable.dsl = 2

params.cnv_bed=""

process cnv_raw_counts {
    container 'docker://broadinstitute/gatk:4.6.2.0'
    publishDir params.outdir_vcfs, mode: 'copy'
    cpus 5
    memory 10.GB
    tag "CNV raw counts on ${sample_name}"

    input:
         tuple val(sample_name), path (bam)
         path(gatkbundle)

    output:
        tuple val(sample_name), path ("${sample_name}.vcf.gz"), path ("${sample_name}.vcf.gz.tbi")
    
    script:
    """
        gatk PreprocessIntervals \
        -R "${gatkbundle}/Homo_sapiens_assembly38.fasta" \
        -L ${params.cnv_bed} \
        --bin-length 0 \
        --padding 250 \
        -imr OVERLAPPING_ONLY \
        -O ${sample_name}.targets.preprocessed.interval_list


    ##  Count reads per bin using CollectReadCounts

    gatk CollectReadCounts \
    -L ${sample_name}.targets.preprocessed.interval_list \
    -R "${gatkbundle}/Homo_sapiens_assembly38.fasta" \
    -imr OVERLAPPING_ONLY \
    -I $bam \
    --format TSV \
    -O ${sample_name}.tsv;
    """

}

workflow cnvs {
    
    // 1. Parse TSV once
    ch_rows = channel.fromPath(params.samples)
        .splitCsv(sep: '\t', header: true)
    // Only sample and hpos
    ch_hpos = ch_rows
        .map { row -> tuple(row.name, row.hpos) }
        .unique()

    cnv_raw_counts(ch_rows.map { row -> tuple(row.name, row.bam)}, params.gatkbundle)
    
    
    
}
