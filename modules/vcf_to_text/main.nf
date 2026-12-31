process vcf_to_text{
    container 'docker://dovelleiro/cbra.bcftools:1.23'
    publishDir params.wes_outdir_vcfs, mode: 'copy'
    cpus 5
    memory 5.GB
    tag "VCF to TXT on ${sample_name}"

    input:
    tuple val(sample_name), path (vcf), path (vcf_tbi)

    output:
    tuple val(sample_name), path ("${sample_name}.txt")

    script:

    """
    bcftools +split-vep "${vcf}" -H -d -s mane \\
    -c MAX_AF:Float \\
    -e 'FILTER!="PASS" || (MAX_AF > 0.05 && CLIN_SIG !~ "[Pp]athogenic")' \\
    -f '%SYMBOL\\t%STRAND\\t%CHROM\\t%CHROM:%POS\\t%REF\\t%ALT\\t%CHROM\\_%POS\\_%REF\\_%ALT\\t%FILTER\\t%VARIANT_CLASS\\t%Consequence\\t%IMPACT\\t%rs_dbSNP\\t%HGVSc\\t%HGVSp\\t%Feature\\t%Gene\\t%MANE_SELECT\\t%EXON\\t%INTRON\\t%gnomADe_AF\\t%gnomADg_AF\\t%MAX_AF\\t%gnomAD4.1_joint_AC\\t%gnomAD4.1_joint_AF\\t%clinvar_clnsig\\t%clinvar_trait\\t%clinvar_id\\t%CADD_PHRED\\t%REVEL_score\\t%AlphaMissense_score\\t%AlphaMissense_rankscore\\t%REVEL_rankscore\\t%VEST4_rankscore\\t%MetaRNN_rankscore\\t%BayesDel_addAF_rankscore\\t%ClinPred_rankscore\\t%phyloP100way_vertebrate_rankscore\\t%phyloP470way_mammalian_rankscore\\t%phyloP17way_primate_rankscore\\t%SpliceAI_cutoff\\t%SpliceAI_pred_DP_AG\\t%SpliceAI_pred_DP_AL\\t%SpliceAI_pred_DP_DG\\t%SpliceAI_pred_DP_DL\\t%SpliceAI_pred_DS_AG\\t%SpliceAI_pred_DS_AL\\t%SpliceAI_pred_DS_DG\\t%SpliceAI_pred_DS_DL[\\t%GT\\t%AD\\t%DP\\t%GQ\\t%PL\\t%PGT\\t%PID\\t%PS]\\n' 2> >(grep -v '^pass=' >&2) | \\
    tr ',' '/' | \\
    awk -F'\\t' 'BEGIN { OFS="\\t" }
        NR == 1 {
            gsub(/^#|\\[[0-9]+\\]/, "")
            for (i=1; i<=NF; i++) {
                if (\$i == "HGVSc") c_col = i
                if (\$i == "HGVSp") p_col = i
                if (\$i == "MAX_AF") maxaf_col = i
                if (\$i ~ /(^|:)GT\$/) gt_cols[i] = 1
            }
            print
            next
        }
        {
            for (i=1; i<=NF; i++) if (\$i == ".") \$i = ""
            for (col in gt_cols) gsub(/\\|/, "/", \$col)
            if (c_col && \$c_col != "") sub(/^[^:]+:/, "", \$c_col)
            if (p_col && \$p_col != "") {
                sub(/^[^:]+:/, "", \$p_col)
                gsub(/%3D/, "=", \$p_col)
            }
            if (maxaf_col && (\$maxaf_col == "" || \$maxaf_col == "." || \$maxaf_col == "NA")) \$maxaf_col = 0
            print
        }' > "${sample_name}.txt"
    """

}
