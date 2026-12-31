# cnv_bam_to_txt

Standardizes target genomic intervals and collects per-interval read counts from recalibrated BAM files on GRCh38 (`Homo_sapiens_assembly38.fasta`) using GATK `PreprocessIntervals` and `CollectReadCounts`.
Depending on `kit`, it dynamically switches between WGS binning (`1,000 bp` bins, `0 bp` padding) and targeted capture padding (`0 bp` bins, `250 bp` padding) while merging overlapping regions (`-imr OVERLAPPING_ONLY`).
It emits a tab-separated read-count matrix (`${sample_name}.tsv`) copied directly to `params.outdir_cnvs` for downstream germline CNV segmentation and calling.

## Tool & Resources
* **Container:** `docker://broadinstitute/gatk:4.6.2.0`
* **Resources:** `4 CPUs` · `10 GB RAM`
* **Publish Directory:** `params.outdir_cnvs` (`mode: 'copy'`)

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple(sample_name, bam, bai, kit)` | `tuple` | `[val, *.bam, *.bai, val]` | Sample ID, recalibrated BAM/BAI, and capture kit (`"WGS"` or target BED/interval path) |
| `gatkbundle` | `path` | Directory | Reference directory containing `Homo_sapiens_assembly38.fasta` and WGS calling regions |

## Outputs

| Output Channel | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `read_counts` | `tuple` | `[sample_name, ${sample_name}.tsv]` | Sample ID and TSV file of per-interval read counts |

## Process Code

```nextflow
process cnv_bam_to_txt {
    container 'docker://broadinstitute/gatk:4.6.2.0'
    publishDir params.outdir_cnvs, mode: 'copy'
    cpus 4
    memory 10.GB
    tag "CNV txt generation on \${sample_name}"

    input:
        tuple val(sample_name), path(bam), path(bai), val(kit)
        path(gatkbundle)

    output:
        tuple val(sample_name), path("\${sample_name}.tsv")

    script:
    def intervals  = (kit == "WGS") ? "\${gatkbundle}/wgs_calling_regions.hg38.interval_list" : kit
    def bin_length = (kit == "WGS") ? 1000 : 0
    def padding    = (kit == "WGS") ? 0 : 250
    """
    gatk PreprocessIntervals \
        -R "\${gatkbundle}/Homo_sapiens_assembly38.fasta" \
        -L \${intervals} \
        --bin-length \${bin_length} \
        --padding \${padding} \
        -imr OVERLAPPING_ONLY \
        -O targets.preprocessed.interval_list

    gatk CollectReadCounts \
        -L targets.preprocessed.interval_list \
        -R "\${gatkbundle}/Homo_sapiens_assembly38.fasta" \
        -imr OVERLAPPING_ONLY \
        -I \${bam} \
        --format TSV \
        -O \${sample_name}.tsv
    """
}
```

## Usage Example

```nextflow
include { cnv_bam_to_txt } from '../modules/cnv_bam_to_txt'

workflow {
    cnv_bam_to_txt(
        bqsr_ApplyBQSR_ch.join(ch_unique.map { tuple -> tuple[0,2] }, by: 0),
        gatk_bundle_ch
    )
}
```
