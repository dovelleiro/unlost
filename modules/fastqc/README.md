# fastqc

Runs FastQC on paired-end FASTQ files (used for both raw and trimmed reads) to generate per-lane quality control reports.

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

## Usage Example

```nextflow
include { fastqc } from '../modules/fastqc'

workflow {
    fastqc(ch_reads, "raw")
}
```
