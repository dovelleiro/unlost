# annotate_vcf

Annotates GRCh38 variants offline using **Ensembl VEP (`release_116.2`)** with `--everything`, MANE/canonical transcript prioritization (`--pick`), and **CADD**, **dbNSFP 5.4a** (gnomAD 4.1, ClinVar, REVEL, AlphaMissense, etc.), and **SpliceAI** plugins.
Parallel execution across `--fork` workers speeds up consequence prediction, HGVS nomenclature (`--hgvsg`, `--hgvs`), and clinical/in-silico deleteriousness scoring across whole-exome or whole-genome callsets.
The resulting bgzipped VCF (`${sample_name}.ann.vcf.gz`) is indexed with Tabix to support downstream tabular extraction (`vcf_to_text`) and phenotype-driven variant prioritization.

## Tool & Resources
* **Container:** `docker://ensemblorg/ensembl-vep:release_116.2`
* **Resources:** `6 CPUs` · `20 GB RAM`
* **Publish Directory:** `params.wes_outdir_vcfs` (`mode: 'copy'`)

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple(sample_name, vcf, vcf_tbi)` | `tuple` | `[val, *.vcf.gz, *.vcf.gz.tbi]` | Sample ID, filtered VCF, and Tabix index |
| `gatkbundle` | `path` | Directory | Reference directory containing `Homo_sapiens_assembly38.fasta` |
| `vep_data` | `path` | Directory | Offline Ensembl VEP cache directory |
| `cadd` | `path` | Directory | CADD SNV and InDel score files (`whole_genome_SNVs.tsv.gz`, `InDels.tsv.gz`) |
| `spliceai` | `path` | Directory | SpliceAI raw SNV and indel VCFs (`cutoff=0.5`) |
| `dbnsfp` | `path` | Directory | dbNSFP 5.4a GRCh38 database (`dbNSFP5.4a_grch38.gz`) |

## Outputs

| Output Channel | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `annotated_vcf` | `tuple` | `[sample_name, ${sample_name}.ann.vcf.gz, ${sample_name}.ann.vcf.gz.tbi]` | Bgzipped VEP-annotated VCF and Tabix index |

## Process Code

```nextflow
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
```

## Usage Example

```nextflow
include { annotate_vcf } from '../modules/annotate_vcf'

workflow {
    annotate_vcf(
        gatk_filtervcf_ch,
        gatk_bundle_ch,
        params.vep_data,
        params.cadd,
        params.spliceai,
        params.dbnsfp
    )
}
```
