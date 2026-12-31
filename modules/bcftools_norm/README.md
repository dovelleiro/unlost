# bcftools_norm

Splits multiallelic records (`-m -any`) and left-aligns indels against GRCh38 (`--check-ref w`) prior to variant hard-filtering.
Decomposing complex or multiallelic sites into standardized biallelic representations ensures consistent allele-specific filtering and accurate matching against external annotation databases (such as VEP, CADD, and gnomAD).
Warnings are emitted for any reference allele mismatches (`--check-ref w`) without aborting execution, and the compressed output VCF is indexed with Tabix.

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

## Process Code

```nextflow
process bcftools_norm {
    container 'docker://broadinstitute/gatk:4.6.2.0'
    cpus 2
    memory 4.GB
    tag "bcftools norm on ${sample_name}"

    input:
    tuple val(sample_name), path(vcf), path(vcf_tbi)
    path gatkbundle

    output:
    tuple val(sample_name), path("${sample_name}.norm.vcf.gz"), path("${sample_name}.norm.vcf.gz.tbi")

    script:
    """
    bcftools norm \
        -m -any \
        -f "${gatkbundle}/Homo_sapiens_assembly38.fasta" \
        --check-ref w \
        -Oz -o ${sample_name}.norm.vcf.gz \
        ${vcf}

    tabix -p vcf ${sample_name}.norm.vcf.gz
    """
}
```


## Usage Example

```nextflow
include { bcftools_norm } from '../modules/bcftools_norm'

workflow {
    bcftools_norm(genotypegvcfs_ch, gatk_bundle_ch)
}
```
