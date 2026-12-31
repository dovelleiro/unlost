# cnv_bam_to_txt

Preprocesses target capture intervals (`cnv_bed`) against GRCh38 (`Homo_sapiens_assembly38.fasta`) using `gatk PreprocessIntervals` for germline CNV calling.
It pads target regions by `250 bp` (`--padding 250`) without sub-binning (`--bin-length 0`) and merges overlapping intervals (`-imr OVERLAPPING_ONLY`) to standardize exome or panel target definitions.
The resulting `targets.preprocessed.interval_list` is copied to `params.outdir_vcfs` and provides clean, non-overlapping genomic intervals for downstream read-count collection and CNV segmentation.

## Tool & Resources
* **Container:** `docker://broadinstitute/gatk:4.6.2.0`
* **Resources:** `2 CPUs` · `6 GB RAM`
* **Publish Directory:** `params.outdir_vcfs` (`mode: 'copy'`)

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `gatkbundle` | `path` | Directory | Reference directory containing `Homo_sapiens_assembly38.fasta` and sequence dictionary/index |
| `cnv_bed` | `path` | `*.bed` | Target capture regions BED file for CNV interval preprocessing |

## Outputs

| Output Channel | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `preprocessed_intervals` | `path` | `targets.preprocessed.interval_list` | Padded, non-overlapping Picard-style interval list ready for CNV read counting |

## Process Code

```nextflow
process cnv_bam_to_txt {
    container 'docker://broadinstitute/gatk:4.6.2.0'
    publishDir params.outdir_vcfs, mode: 'copy'
    cpus 2
    memory 6.GB
    tag "Preprocess intervals"

    input:
        path(gatkbundle)
        path(cnv_bed)

    output:
        path("targets.preprocessed.interval_list")

    script:
    """
    gatk PreprocessIntervals \
        -R "\${gatkbundle}/Homo_sapiens_assembly38.fasta" \
        -L \${cnv_bed} \
        --bin-length 0 \
        --padding 250 \
        -imr OVERLAPPING_ONLY \
        -O targets.preprocessed.interval_list
    """
}
```

## Usage Example

```nextflow
include { cnv_bam_to_txt } from '../modules/cnv_bam_to_txt'

workflow {
    cnv_bam_to_txt(gatk_bundle_ch, params.cnv_bed)
}
```
