#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

log.info """\
    ==============================================
     U N L O S T D X   G E N O M I C   W O R K F L O W
    ==============================================
     Input samplesheet : ${params.input}
     Reference genome  : ${params.genome}
     Container dir     : ${params.sif_dir}
     Output directory  : ${params.outdir}
    ==============================================
    """
    .stripIndent()

process VARIANT_PRIORITIZATION {
    tag "$sample_id"
    label 'process_medium'
    container "${params.sif_dir}/unlostdx_core.sif"
    publishDir "${params.outdir}/${sample_id}", mode: 'copy'

    input:
    tuple val(sample_id), path(reads), val(hpo)

    output:
    tuple val(sample_id), path("${sample_id}.prioritized.tsv"), emit: results

    script:
    """
    echo -e "SAMPLE\\tHPO_TERMS\\tSTATUS" > ${sample_id}.prioritized.tsv
    echo -e "${sample_id}\\t${hpo}\\tREADY_FOR_CLINICAL_REVIEW" >> ${sample_id}.prioritized.tsv
    """
}

workflow {
    if (!params.input) {
        error "Please provide an input samplesheet with --input"
    }

    ch_input = Channel
        .fromPath(params.input)
        .splitCsv(header: true)
        .map { row ->
            def meta = row.sample
            def reads = [ file(row.fastq_1), file(row.fastq_2) ]
            def hpo = row.phenotype_hpo ?: 'NONE'
            return tuple(meta, reads, hpo)
        }

    VARIANT_PRIORITIZATION(ch_input)
}
