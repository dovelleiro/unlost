# vcf_to_text

Parses MANE-selected VEP annotations and sample genotype fields (`GT`, `AD`, `DP`, `GQ`, `PL`, `PGT`, `PID`, `PS`) into a clean tab-separated table using `bcftools +split-vep` and `awk`.
It filters out non-`PASS` calls and common polymorphisms (`MAX_AF > 0.05`) while retaining any clinically significant ClinVar pathogenic variants regardless of population frequency.
Post-processing via `awk` strips bracketed header indices and transcript prefixes from `HGVSc`/`HGVSp`, standardizes genotype separators, and converts missing values into clean empty fields or `0` for `MAX_AF`.

## Tool & Resources
* **Container:** `docker://dovelleiro/cbra.bcftools:1.23`
* **Resources:** `5 CPUs` · `5 GB RAM`
* **Publish Directory:** `params.wes_outdir_vcfs` (`mode: 'copy'`)

## Filtering & Formatting Rules
* Excludes non-`PASS` variants (`FILTER!="PASS"`).
* Excludes common variants (`MAX_AF > 0.05`) unless flagged as pathogenic in ClinVar (`CLIN_SIG !~ "[Pp]athogenic"`).
* Normalizes phased genotypes (`|`) to `/`, strips transcript prefixes from `HGVSc`/`HGVSp`, and replaces missing `MAX_AF` values with `0`.

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple(sample_name, vcf, vcf_tbi)` | `tuple` | `[val, *.ann.vcf.gz, *.ann.vcf.gz.tbi]` | Sample ID, VEP-annotated VCF, and Tabix index |

## Outputs

| Output Channel | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tsv` | `tuple` | `[sample_name, ${sample_name}.txt]` | Sample ID and cleaned tab-separated variant table |

## Process Code

```nextflow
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
    bcftools +split-vep "${vcf}" -H -d -s mane \
    -c MAX_AF:Float \
    -e 'FILTER!="PASS" || (MAX_AF > 0.05 && CLIN_SIG !~ "[Pp]athogenic")' \
    -f '%SYMBOL\t%STRAND\t%CHROM\t%CHROM:%POS\t%REF\t%ALT\t%CHROM\_%POS\_%REF\_%ALT\t%FILTER\t%VARIANT_CLASS\t%Consequence\t%IMPACT\t%rs_dbSNP\t%HGVSc\t%HGVSp\t%Feature\t%Gene\t%MANE_SELECT\t%EXON\t%INTRON\t%gnomADe_AF\t%gnomADg_AF\t%MAX_AF\t%gnomAD4.1_joint_AC\t%gnomAD4.1_joint_AF\t%clinvar_clnsig\t%clinvar_trait\t%clinvar_id\t%CADD_PHRED\t%REVEL_score\t%AlphaMissense_score\t%AlphaMissense_rankscore\t%REVEL_rankscore\t%VEST4_rankscore\t%MetaRNN_rankscore\t%BayesDel_addAF_rankscore\t%ClinPred_rankscore\t%phyloP100way_vertebrate_rankscore\t%phyloP470way_mammalian_rankscore\t%phyloP17way_primate_rankscore\t%SpliceAI_cutoff\t%SpliceAI_pred_DP_AG\t%SpliceAI_pred_DP_AL\t%SpliceAI_pred_DP_DG\t%SpliceAI_pred_DP_DL\t%SpliceAI_pred_DS_AG\t%SpliceAI_pred_DS_AL\t%SpliceAI_pred_DS_DG\t%SpliceAI_pred_DS_DL[\t%GT\t%AD\t%DP\t%GQ\t%PL\t%PGT\t%PID\t%PS]\n' 2> >(grep -v '^pass=' >&2) | \
    tr ',' '/' | \
    awk -F'\t' 'BEGIN { OFS="\t" }
        NR == 1 {
            gsub(/^#|\[[0-9]+\]/, "")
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
            for (col in gt_cols) gsub(/\|/, "/", \$col)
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
```

## Usage Example

```nextflow
include { vcf_to_text } from '../modules/vcf_to_text'

workflow {
    vcf_to_text(annotate_vcf_ch)
}
```
