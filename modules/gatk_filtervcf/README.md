# gatk_filtervcf

Splits SNPs and indels (`SelectVariants`), applies GATK best-practice hard filters (`VariantFiltration`), and merges the filtered calls (`MergeVcfs`).
Separating variant classes allows applying tailored quality, strand bias, mapping quality, and read-position rank-sum thresholds without penalizing indels with SNP-specific metrics.
Variants failing any expression receive explicit `FILTER` tags rather than being dropped outright, preserving full callset provenance for downstream VEP annotation and Exomiser `PASS_ONLY` filtering.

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

## Process Code

```nextflow
process gatk_filtervcf {
   container 'docker://broadinstitute/gatk:4.6.2.0'
    errorStrategy 'retry'
    maxRetries 3
    cpus 5
    memory 10.GB
    tag "GATK filter on ${sample_name}"

    input:
    tuple val(sample_name), path (vcf), path (vcf_tbi)

    output:
    tuple val(sample_name), path ("${sample_name}.filtered.vcf.gz"), path ("${sample_name}.filtered.vcf.gz.tbi") 
    
    script:
    """
    gatk --java-options "-Xmx8g" \
     SelectVariants \
    -V ${vcf} \
    -select-type SNP \
    -O ${sample_name}.snps.vcf.gz;

    gatk --java-options "-Xmx8g" \
     SelectVariants \
    -V ${vcf} \
    -select-type INDEL  \
    -O ${sample_name}.indels.vcf.gz;

    gatk --java-options "-Xmx8g" \
    VariantFiltration \
    -V ${sample_name}.snps.vcf.gz \
    -filter "QD < 2.0" --filter-name "QD2" \
    -filter "QUAL < 30.0" --filter-name "QUAL30" \
    -filter "SOR > 3.0" --filter-name "SOR3" \
    -filter "FS > 60.0" --filter-name "FS60" \
    -filter "MQ < 40.0" --filter-name "MQ40" \
    -filter "MQRankSum < -12.5" --filter-name "MQRankSum-12.5" \
    -filter "ReadPosRankSum < -8.0" --filter-name "ReadPosRankSum-8" \
    -O ${sample_name}.snps_filtered.vcf.gz;

    gatk --java-options "-Xmx8g" \
    VariantFiltration \
    -V ${sample_name}.indels.vcf.gz \
    -filter "QD < 2.0" --filter-name "QD2" \
    -filter "QUAL < 30.0" --filter-name "QUAL30" \
    -filter "FS > 200.0" --filter-name "FS200" \
    -filter "ReadPosRankSum < -20.0" --filter-name "ReadPosRankSum-20" \
    -O ${sample_name}.indels_filtered.vcf.gz;


    gatk --java-options "-Xmx8g" \
    MergeVcfs --VERBOSITY ERROR \
    -I ${sample_name}.snps_filtered.vcf.gz \
    -I ${sample_name}.indels_filtered.vcf.gz \
    -O ${sample_name}.filtered.vcf.gz; 
    """
 }
```

## Usage Example

```nextflow
include { gatk_filtervcf } from '../modules/gatk_filtervcf'

workflow {
    gatk_filtervcf(norm_vcf_ch)
}
```
