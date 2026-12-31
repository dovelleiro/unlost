# bwa_align

Aligns trimmed paired-end reads per lane to GRCh38 (`Homo_sapiens_assembly38.fasta`) using `bwa mem` with lane-specific `@RG` headers and pipes output directly to `samtools sort`.
Each read group assigns a unique `ID` (`${name}_${lane}`) while maintaining a shared sample identifier (`SM:${name}`) and `ILLUMINA` platform tag so multi-lane BAMs merge cleanly downstream.
Streaming directly into coordinate-sorted BAM generation eliminates intermediate uncompressed SAM disk I/O across `${task.cpus}` parallel threads.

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

## Process Code

```nextflow
process bwa_align {
    container 'docker://dovelleiro/cbra.exome:0.1'
    tag "\({name}_\){lane}"
    cpus 5
    memory 15.GB   // For each cpu, 4 Gb of RAM

    input:
    tuple val(name), val(lane), path(r1), path(r2)
    path gatkbundle // Pass reference fasta + bwa index files (.amb, .ann, .bwt, .pac, .sa)

    output:
    tuple val(name), path("\({name}_\){lane}.bam")

    script:
    // Assign unique ID per lane, but keep SM (Sample) identical for merging
    def rg = "@RG\\tID:\${name}_\({lane}\tSM:\){name}\\tPL:ILLUMINA"
    def fasta = "\${gatkbundle}/Homo_sapiens_assembly38.fasta" 
    """
    bwa mem -t \${task.cpus} -R "rg" {fasta} r1 {r2} | \
        samtools sort -@ \${task.cpus} -o \({name}_\){lane}.bam -
    """
}
```

## Usage Example

```nextflow
include { bwa_align } from '../modules/bwa_align'

workflow {
    bwa_align(trim_galore_ch, gatk_bundle_ch)
}
```
