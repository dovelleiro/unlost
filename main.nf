#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { wes        } from './workflows/wes.nf'
include { rnaseq     } from './workflows/rnaseq.nf'
include { wes_rnaseq } from './workflows/wes_rnaseq.nf'


// Params inside main.nf (runs after CLI flags are parsed)
params.outdir_qc             = "${params.outdir}/01.QC"
params.outdir_bams           = "${params.outdir}/02.bams"
params.outdir_gvcfs          = "${params.outdir}/03.gvcfs"
params.outdir_vcfs           = "${params.outdir}/04.vcfs"
params.outdir_cnvs           = "${params.outdir}/05.cnvs"
params.outdir_prioritization = "${params.outdir}/06.prioritization"
params.merged_results        = "${params.outdir}/07.merged_results"
params.tempdir               = "${params.outdir}/temp"


// Default unnamed workflow (used when running without -entry)
workflow {
    if (!params.workflow) {
        error "Please specify a workflow with --workflow [wes | rnaseq | wes_rnaseq] or -entry [wes | rnaseq | wes_rnaseq]"
    }

    def selected_wf = params.workflow.toLowerCase()

    if (selected_wf == 'wes') {
        wes()
    } else if (selected_wf == 'rnaseq') {
        rnaseq()
    } else if (selected_wf == 'wes_rnaseq') {
        wes_rnaseq()
    } else {
        error "Unknown workflow '${params.workflow}'. Valid options: wes, rnaseq, wes_rnaseq"
    }
}

// nextflow run main.nf -profile workstation --workflow wes --samples samplesheet.tsv
// nextflow run main.nf -profile workstation -entry wes --samples samplesheet.tsv
