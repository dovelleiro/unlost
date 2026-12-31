process lirical {
    container 'docker://dovelleiro/cbra.exomiser.lirical:0.2'
    publishDir params.wes_outdir_prioritization, mode: 'copy'
    cpus 4
    memory 8.GB
    tag "LIRICAL on ${sample_name}"

    input:
    tuple val(sample_name), path(vcf), path(vcf_tbi), val(hpos)
    path lirical_data
    path exomiser_data
    val  exomiser_data_version


    output:
    tuple val(sample_name),
          path("${sample_name}_lirical.tsv"),
          path("${sample_name}_lirical.html"), emit: results

    script:
   
     """
    java -jar /lirical/lirical-cli-2.4.2.jar prioritize \
    --assembly hg38 \
    --data ${lirical_data} \
    --exomiser-hg38-dir ${exomiser_data}/${exomiser_data_version}_hg38 \
    --exomiser-hg38 ${exomiser_data}/${exomiser_data_version}_hg38/${exomiser_data_version}_hg38_variants.mv.db \
    --prefix ${sample_name}_lirical \
    --observed-phenotypes ${hpos} \
    -f html -f tsv \
    --vcf ${vcf}
    """
}
