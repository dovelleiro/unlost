# annotate_vcf

Annotates GRCh38 variants offline using **Ensembl VEP (`release_116.2`)** with `--everything`, MANE/canonical transcript prioritization (`--pick`), and **CADD**, **dbNSFP 5.4a** (gnomAD 4.1, ClinVar, REVEL, AlphaMissense, etc.), and **SpliceAI** plugins.

## Tool & Resources
* **Container:** `docker://ensemblorg/ensembl-vep:release_116.2`
* **Resources:** `6 CPUs` · `20 GB RAM`
* **Publish Directory:** `params.outdir_vcfs` (`mode: 'copy'`)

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
