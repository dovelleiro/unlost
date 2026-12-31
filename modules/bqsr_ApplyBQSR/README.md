# bqsr_ApplyBQSR

Applies the BQSR recalibration table to produce analysis-ready BAM files with binned quality scores (`--static-quantized-quals 10 20 30`) and MD5 checksums.
This second pass of GATK Base Quality Score Recalibration adjusts empirical base qualities while preserving original scores (`--use-original-qualities`) and recording processing metadata (`--add-output-sam-program-record`).
Target genomic regions are dynamically restricted with `-ip 100` padding using either the bundled WGS calling regions or a custom capture kit interval file.

## Tool & Resources
* **Container:** `docker://broadinstitute/gatk:4.6.2.0`
* **Resources:** `5 CPUs` · `10 GB RAM` (`-Xmx8g`)
* **Publish Directory:** `params.wes_outdir_bams` (`mode: 'copy'`)

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple(sample_name, table_bqsr, dedup_bam, dedup_bam_index, kit)` | `tuple` | `[val, file, *.bam, *.bai, val]` | Sample ID, BQSR table, deduplicated BAM/BAI, and target kit (`"WGS"` or interval file) |
| `gatkbundle` | `path` | Directory | Reference directory containing `Homo_sapiens_assembly38.fasta` and WGS calling regions |

## Outputs

| Output Channel | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `bqsr_bam` | `tuple` | `[sample_name, ${sample_name}_bqsr.bam, ${sample_name}_bqsr.bai]` | Recalibrated BAM and BAI index |

## Process Code

```nextflow
process bqsr_ApplyBQSR {
    container 'docker://broadinstitute/gatk:4.6.2.0'
    publishDir params.wes_outdir_bams, mode: 'copy'
    cpus 5
    memory 10.GB
    tag "BQSR on ${sample_name}"

    input:
    tuple   val(sample_name), path (table_bqsr), 
            path (dedup_bam), path (dedup_bam_index), val(kit)
    path(gatkbundle)

    output:
    tuple val(sample_name), path ("${sample_name}_bqsr.bam"), path ("${sample_name}_bqsr.bai")
    
    script:
    def intervals
    if(kit=="WGS"){
        intervals ="${gatkbundle}/wgs_calling_regions.hg38.interval_list"
    }
    else{
        intervals = kit 
    }
    """
    gatk --java-options "-Xmx8g" \
            ApplyBQSR \
            --create-output-bam-md5 \
            --add-output-sam-program-record \
            --create-output-bam-index true \
            -R "${gatkbundle}/Homo_sapiens_assembly38.fasta" \
            -I ${dedup_bam} \
            --use-original-qualities \
            -O ${sample_name}_bqsr.bam \
            -bqsr ${table_bqsr} \
            -L ${intervals} -ip 100 \
            --static-quantized-quals 10 --static-quantized-quals 20 --static-quantized-quals 30

    """

}
```

## Usage Example

```nextflow
include { bqsr_ApplyBQSR } from '../modules/bqsr_ApplyBQSR'

workflow {
    bqsr_ApplyBQSR(apply_bqsr_input_ch, gatk_bundle_ch)
}
```
