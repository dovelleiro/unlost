# trim_galore

Performs adapter and quality trimming (`--stringency 3`) on paired-end FASTQ reads using Trim Galore.
It wraps Cutadapt and FastQC in paired-end mode (`--paired`) to remove low-quality 3' bases and sequencing adapters requiring at least a 3 bp overlap before retaining validated read pairs.
Standardizing output filenames with `--basename ${name}_${lane}` ensures predictable `*_val_1.fq.gz` and `*_val_2.fq.gz` pairs for downstream post-trimming QC and `bwa_align`.

## Tool & Resources
* **Container:** `docker://dovelleiro/cbra.qc_trimm:0.1`
* **Resources:** `6 CPUs` (`--cores 2`) · `4 GB RAM`

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple(name, lane, fastq1, fastq2)` | `tuple` | `[val, val, *.fastq.gz, *.fastq.gz]` | Sample identifier, lane ID, and raw paired-end FASTQ files |

## Outputs

| Output Channel | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `trimmed_reads` | `tuple` | `[name, lane, *_val_1.fq.gz, *_val_2.fq.gz]` | Sample/lane metadata and validated trimmed paired-end FASTQ files |

## Process Code

```nextflow
process trim_galore{
    container 'docker://dovelleiro/cbra.qc_trimm:0.1'
    cpus 6
    memory 4.GB
    tag "Trim_galore raw on ${name}_${lane}"

    input:
    tuple val(name), val(lane),path(fastq1), path(fastq2)

    output:
    tuple val(name), val(lane), path("${name}_${lane}_val_1.fq.gz"), 
          path("${name}_${lane}_val_2.fq.gz")

    script:
    """
    trim_galore --cores 2 --stringency 3 --basename ${name}_${lane} \
    --paired  ${fastq1} ${fastq2} 
    """

}
```

## Usage Example

```nextflow
include { trim_galore } from '../modules/trim_galore'

workflow {
    trim_galore(ch_raw_reads)
}
```
