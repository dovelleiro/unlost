process annotate_vcf{
    container 'docker://ensemblorg/ensembl-vep:release_116.2'
    publishDir params.wes_outdir_vcfs, mode: 'copy'
    cpus 6
    memory 20.GB
    tag "Annotation on ${sample_name}"


    input:
    tuple val(sample_name), path (vcf), path (vcf_tbi)
    path gatkbundle
    path vep_data
    path cadd
    path spliceai
    path dbnsfp


    output:
    tuple val(sample_name), path ("${sample_name}.ann.vcf.gz"), 
                            path ("${sample_name}.ann.vcf.gz.tbi")

    script:
   
    """
    vep --fork "${task.cpus}" --dir ${vep_data} \
    --fasta "${gatkbundle}/Homo_sapiens_assembly38.fasta" \
    --cache --offline --format vcf --vcf \
    --force_overwrite --everything --hgvsg --hgvs \
    --compress_output bgzip --assembly GRCh38 --no_escape --no_stats \
    --pick --pick_order rank,mane_select,canonical,biotype,tsl,length \
    --plugin CADD,snv="${cadd}/whole_genome_SNVs.tsv.gz",indels="${cadd}/InDels.tsv.gz" \
    --plugin dbNSFP,"${dbnsfp}/dbNSFP5.4a_grch38.gz",gnomAD4.1_joint_AC,gnomAD4.1_joint_AF,rs_dbSNP,HGVSc_snpEff,HGVSp_VEP,Ensembl_transcriptid,genename,clinvar_clnsig,clinvar_trait,clinvar_id,REVEL_score,AlphaMissense_score,AlphaMissense_rankscore,REVEL_rankscore,VEST4_rankscore,MetaRNN_rankscore,BayesDel_addAF_rankscore,ClinPred_rankscore,phyloP100way_vertebrate_rankscore,phyloP470way_mammalian_rankscore,GERP++_RS_rankscore,phyloP17way_primate_rankscore \
    --plugin SpliceAI,snv="${spliceai}/spliceai_scores.raw.snv.hg38.vcf.gz",indel="${spliceai}/spliceai_scores.raw.indel.hg38.vcf.gz",cutoff=0.5 \
    --input_file ${vcf} \
    --output_file ${sample_name}.ann.vcf.gz
    tabix -p vcf ${sample_name}.ann.vcf.gz
    """
}
