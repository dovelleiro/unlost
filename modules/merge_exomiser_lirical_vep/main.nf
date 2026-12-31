process merge_exomiser_lirical_vep {
    container 'docker://dovelleiro/rbase'
    publishDir params.wes_merged_results, mode: 'copy'
    cpus 4
    memory 8.GB
    tag "Merge Exomiser + LIRICAL + VEP on ${sample_name}"

    input:
    tuple val(sample_name),
          path(phenix_variants),
          path(hiphive_variants),
          path(phenix_genes),
          path(hiphive_genes),
          path(lirical_tsv),
          path(vep_txt)

    output:
    tuple val(sample_name),
          path("${sample_name}.master_annotated.tsv")

    script:
    """
   
    merge_exomiser_lirical_vep.R \
        "${sample_name}" \
        "${phenix_variants}" \
        "${hiphive_variants}" \
        "${phenix_genes}" \
        "${hiphive_genes}" \
        "${lirical_tsv}" \
        "${vep_txt}"
    """
}
