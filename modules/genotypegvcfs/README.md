# genotypegvcfs

Performs genotyping on merged sample GVCFs against GRCh38 (`Homo_sapiens_assembly38.fasta`) using `gatk GenotypeGVCFs`.
This step converts reference confidence blocks and candidate alleles from the combined GVCF into concrete diploid genotype calls (`GT`) and quality annotations.
It produces a standard compressed, Tabix-indexed VCF (`${sample_name}.vcf.gz`) ready for multiallelic splitting and left-alignment in `bcftools_norm`.

## Tool & Resources
* **Container:** `docker://broadinstitute/gatk:4.6.2.0`
* **Resources:** `5 CPUs` · `10 GB RAM` (`-Xmx8g`)

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple(sample_name, gvcf, gvcb_tbi)` | `tuple` | `[val, *.g.vcf.gz, *.g.vcf.gz.tbi]` | Sample ID, merged GVCF, and Tabix index |
| `gatkbundle` | `path` | Directory | Reference directory containing `Homo_sapiens_assembly38.fasta` |

## Outputs

| Output Channel | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `vcf` | `tuple` | `[sample_name, ${sample_name}.vcf.gz, ${sample_name}.vcf.gz.tbi]` | Genotyped VCF and Tabix index |

## Process Code

```nextflow
process genotypegvcfs {
   container 'docker://broadinstitute/gatk:4.6.2.0'
   cpus 5
   memory 10.GB
   tag "Genotypegvcfs on ${sample_name}"

    input:
         tuple val(sample_name), path (gvcf), path (gvcb_tbi)
         path(gatkbundle)

    output:
        tuple val(sample_name), path ("${sample_name}.vcf.gz"), path ("${sample_name}.vcf.gz.tbi")
    
    script:
    """
        gatk --java-options "-Xmx8g" \
        GenotypeGVCFs \
        -R "${gatkbundle}/Homo_sapiens_assembly38.fasta" \
        -V ${gvcf} \
        -O "${sample_name}.vcf.gz"
    """
 }
```

## Usage Example

```nextflow
include { genotypegvcfs } from '../modules/genotypegvcfs'

workflow {
    genotypegvcfs(merged_gvcf_ch, gatk_bundle_ch)
}
```
