# gatk_filtervcf

Splits SNPs and indels (`SelectVariants`), applies GATK best-practice hard filters (`VariantFiltration`), and merges the filtered calls (`MergeVcfs`).

## Tool & Resources
* **Container:** `docker://broadinstitute/gatk:4.6.2.0`
* **Resources:** `5 CPUs` · `10 GB RAM` (`-Xmx8g`, `errorStrategy 'retry'`, `maxRetries 3`)

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple(sample_name, vcf, vcf_tbi)` | `tuple` | `[val, *.vcf.gz, *.vcf.gz.tbi]` | Sample ID, normalized VCF, and index |

## Outputs

| Output Channel | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `filtered_vcf` | `tuple` | `[sample_name, ${sample_name}.filtered.vcf.gz, ${sample_name}.filtered.vcf.gz.tbi]` | Filtered VCF containing `PASS` and filter-annotated SNPs/indels |

## Applied Filter Thresholds
* **SNPs:** `QD < 2.0`, `QUAL < 30.0`, `SOR > 3.0`, `FS > 60.0`, `MQ < 40.0`, `MQRankSum < -12.5`, `ReadPosRankSum < -8.0`
* **Indels:** `QD < 2.0`, `QUAL < 30.0`, `FS > 200.0`, `ReadPosRankSum < -20.0`

## Usage Example

```nextflow
include { gatk_filtervcf } from '../modules/gatk_filtervcf'

workflow {
    gatk_filtervcf(norm_vcf_ch)
}
```
