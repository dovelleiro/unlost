# fastqc

Runs FastQC on paired-end FASTQ files (used for both raw and trimmed reads) to generate per-lane quality control reports.
It evaluates base call quality distributions, GC content, sequence duplication levels, and residual adapter contamination across `${task.cpus}` threads.
Tagging output folders with `suffix` (`raw` vs. `trimmed`) isolates pre- and post-trimming metrics so `MULTIQC` can aggregate both stages cleanly.

## Tool & Resources
* **Container:** `docker://dovelleiro/cbra.qc_trimm:0.1`
* **Resources:** `2 CPUs` · `2 GB RAM`

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple(name, lane, fastq1, fastq2)` | `tuple` | `[val, val, *.fastq.gz, *.fastq.gz]` | Sample identifier, lane ID, and paired-end FASTQ files |
| `suffix` | `val` | `"raw"` / `"trimmed"` | Label appended to output directory names to distinguish QC stages |

## Outputs

| Output Channel | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `logs` | `path` | `fastqc_${name}_${lane}_${suffix}_logs` | Directory containing FastQC HTML and ZIP reports |

## Process Code

```nextflow
process fastqc {
    container 'docker://dovelleiro/cbra.qc_trimm:0.1'
    cpus 2
    memory 2.GB
    tag "FastQC ${suffix} on ${name}_${lane}"

    input:
    tuple val(name), val(lane),path(fastq1), path(fastq2)
    val(suffix)

    output:
    path "fastqc_${name}_${lane}_${suffix}_logs"
    
    script:
   
    """
    mkdir fastqc_${name}_${lane}_${suffix}_logs
    fastqc -t $task.cpus -o fastqc_${name}_${lane}_${suffix}_logs -f fastq -q ${fastq1} ${fastq2}
    """
    
}
```

## Usage Example

```nextflow
include { fastqc } from '../modules/fastqc'

workflow {
    fastqc(ch_reads, "raw")
}
```
