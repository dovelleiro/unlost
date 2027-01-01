#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { wes        } from './workflows/wes.nf'
include { rnaseq     } from './workflows/rnaseq.nf'
include { wes_rnaseq } from './workflows/wes_rnaseq.nf'
include { cnvs }       from './workflows/cnvs.nf'
include { cnvs_just_txt } from './workflows/cnvs_just_txt.nf'

// Default unnamed workflow (used when running without -entry)
workflow {
    if (!params.workflow) {
        error "Please specify a workflow with --workflow [wes | rnaseq | wes_rnaseq | cnvs | cnvs_just_txt] or -entry [wes | rnaseq | wes_rnaseq | cnvs | cnvs_just_txt]"
    }

    def selected_wf = params.workflow.toLowerCase()

    if (selected_wf == 'wes') {
        wes()
    } else if (selected_wf == 'rnaseq') {
        rnaseq()
    } else if (selected_wf == 'wes_rnaseq') {
        wes_rnaseq()
    } else if (selected_wf == 'cnvs') {
        cnvs()
    } else if (selected_wf == 'cnvs_just_txt') {
        cnvs_just_txt()
    } else {
        error "Unknown workflow '${params.workflow}'. Valid options: wes, rnaseq, wes_rnaseq"
    }
}

// nextflow run dovelleiro/unlost -profile mipc -latest --workflow wes --samples samples.txt
// nextflow run dovelleiro/unlost -profile franklin -latest --workflow wes --samples samples.txt
