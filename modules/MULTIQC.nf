process MULTIQC {
    container 'docker://dovelleiro/cbra.qc_trimm:0.1'
    publishDir params.output_qc, mode: 'copy'
    cpus 1
    memory 2.GB
    tag "MultiQC ${suffix} fastqs"

    input:
    path '*'
    val(suffix)

    output:
    path "multiqc_report_${suffix}.html"

    script:
    """
    multiqc --filename multiqc_report_${suffix}.html .
    """
}
