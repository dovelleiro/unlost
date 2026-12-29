# genotypegvcfs

Performs genotyping on merged sample GVCFs against GRCh38 (`Homo_sapiens_assembly38.fasta`) using `gatk GenotypeGVCFs`.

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

## Usage Example

```nextflow
include { genotypegvcfs } from '../modules/genotypegvcfs'

workflow {
    genotypegvcfs(merged_gvcf_ch, gatk_bundle_ch)
}
```
