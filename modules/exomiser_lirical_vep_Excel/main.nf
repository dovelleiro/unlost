process exomiser_lirical_vep_Excel {
    container 'docker://dovelleiro/rbase'
    publishDir params.wes_merged_results, mode: 'copy'
    cpus 4
    memory 8.GB
    tag "Excel report Exomiser + LIRICAL + VEP on ${sample_name}"

    input:
    tuple val(sample_name), path(tsv)

    output:
    tuple val(sample_name), path("${sample_name}.master_annotated.xlsx")

    script:
    """
    report_merged.R ${tsv} ${sample_name}.master_annotated.xlsx
    """

}
