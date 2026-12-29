# bwa_align

Aligns trimmed paired-end reads per lane to GRCh38 (`Homo_sapiens_assembly38.fasta`) using `bwa mem` with lane-specific `@RG` headers and pipes output directly to `samtools sort`.

## Tool & Resources
* **Container:** `docker://dovelleiro/cbra.exome:0.1`
* **Resources:** `5 CPUs` · `15 GB RAM`

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple(name, lane, r1, r2)` | `tuple` | `[val, val, *.fq.gz, *.fq.gz]` | Sample name, lane ID (used for `@RG ID`), and trimmed FASTQs |
| `gatkbundle` | `path` | Directory | Reference directory containing `Homo_sapiens_assembly38.fasta` and BWA index files |

## Outputs

| Output Channel | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `bam` | `tuple` | `[name, ${name}_${lane}.bam]` | Sample name and coordinate-sorted lane-level BAM file |

## Usage Example

```nextflow
include { bwa_align } from '../modules/bwa_align'

workflow {
    bwa_align(trim_galore_ch, gatk_bundle_ch)
}
```
