# split_intervals

Divides target genomic intervals (padded with `-ip 100`) into `params.scatter_count` sub-interval lists using `gatk SplitIntervals` for parallel variant calling.
Depending on `kit`, it automatically selects either the bundled GRCh38 WGS calling regions or a custom capture panel BED/interval file before partitioning regions into balanced shards.
The sample's recalibrated BAM and BAI are passed directly through the output tuple to pair cleanly with each generated `.interval_list` shard in `haplotypecaller_scatter`.

## Tool & Resources
* **Container:** `docker://broadinstitute/gatk:4.6.2.0`
* **Resources:** `1 CPU` · `4 GB RAM` (`-Xmx3g`)

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple(sample_name, dedup_bam, dedup_bam_index, kit)` | `tuple` | `[val, *.bam, *.bai, val]` | Sample ID, analysis-ready BAM/BAI (passed through), and target kit |
| `gatkbundle` | `path` | Directory | Reference FASTA and WGS calling regions |

## Outputs

| Output Channel | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `scattered_intervals` | `tuple` | `[sample_name, interval_files/*.interval_list, bam, bai]` | Sample ID, list of split `.interval_list` files, and associated BAM/BAI |

## Parameters

| Parameter | Description |
| :--- | :--- |
| `params.scatter_count` | Number of interval shards generated per sample |

## Process Code

```nextflow
process split_intervals {
    container 'docker://broadinstitute/gatk:4.6.2.0'
    tag "Split intervals for ${sample_name}"
    cpus 1
    memory 4.GB

    input:
    tuple val(sample_name), path(dedup_bam), path(dedup_bam_index), val(kit)
    path gatkbundle

    output:
    tuple   val(sample_name), path("interval_files/*.interval_list"), 
            path(dedup_bam), path(dedup_bam_index)

    script:
    def intervals
    if(kit=="WGS"){
        intervals ="${gatkbundle}/wgs_calling_regions.hg38.interval_list"
        
    }
    else{
        intervals = kit 
    }
    """
    gatk --java-options "-Xmx3g" SplitIntervals \
        -R "${gatkbundle}/Homo_sapiens_assembly38.fasta" \
        -L ${intervals} \
        -ip 100 \
        --scatter-count ${params.scatter_count} \
        -O interval_files
    """
}
```

## Usage Example

```nextflow
include { split_intervals } from '../modules/split_intervals'

workflow {
    split_intervals(split_intervals_data, gatk_bundle_ch)
}
```
