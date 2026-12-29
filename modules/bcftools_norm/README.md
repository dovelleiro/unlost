# bcftools_norm

Splits multiallelic records (`-m -any`) and left-aligns indels against GRCh38 (`--check-ref w`) prior to variant hard-filtering.

## Tool & Resources
* **Container:** `docker://broadinstitute/gatk:4.6.2.0`
* **Resources:** `2 CPUs` · `4 GB RAM`

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple(sample_name, vcf, vcf_tbi)` | `tuple` | `[val, *.vcf.gz, *.vcf.gz.tbi]` | Sample ID, genotyped VCF, and index |
| `gatkbundle` | `path` | Directory | Reference directory containing `Homo_sapiens_assembly38.fasta` |

## Outputs

| Output Channel | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `norm_vcf` | `tuple` | `[sample_name, ${sample_name}.norm.vcf.gz, ${sample_name}.norm.vcf.gz.tbi]` | Normalized, biallelic VCF and Tabix index |

## Usage Example

```nextflow
include { bcftools_norm } from '../modules/bcftools_norm'

workflow {
    bcftools_norm(genotypegvcfs_ch, gatk_bundle_ch)
}
```
