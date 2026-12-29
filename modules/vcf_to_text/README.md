# vcf_to_text

Parses MANE-selected VEP annotations and sample genotype fields (`GT`, `AD`, `DP`, `GQ`, `PL`, `PGT`, `PID`, `PS`) into a clean tab-separated table using `bcftools +split-vep` and `awk`.

## Tool & Resources
* **Container:** `docker://dovelleiro/cbra.bcftools:1.23`
* **Resources:** `5 CPUs` · `5 GB RAM`
* **Publish Directory:** `params.outdir_vcfs` (`mode: 'copy'`)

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

## Usage Example

```nextflow
include { vcf_to_text } from '../modules/vcf_to_text'

workflow {
    vcf_to_text(annotate_vcf_ch)
}
```
