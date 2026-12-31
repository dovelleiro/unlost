# bqsr_BaseRecalibrator

Generates a Base Quality Score Recalibration (BQSR) model table using GATK `BaseRecalibrator` against dbSNP138, Mills/1000G indels, and 1000G phase 1 high-confidence SNPs.
By masking known polymorphic sites, the tool models systematic sequencing errors across read groups, reported quality scores, and machine cycle/dinucleotide contexts.
Evaluation is scoped to either `wgs_calling_regions.hg38.interval_list` or a sample-specific capture kit interval file with `100 bp` padding (`-ip 100`).

## Tool & Resources
* **Container:** `docker://broadinstitute/gatk:4.6.2.0`
* **Resources:** `5 CPUs` · `10 GB RAM` (`-Xmx8g`)
* **Publish Directory:** `params.wes_outdir_bams` (`mode: 'copy'`)

## Inputs

| Channel / Param | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `tuple(sample_name, dedup_bam, dedup_bam_index, kit)` | `tuple` | `[val, *.bam, *.bai, val]` | Sample ID, deduplicated BAM/BAI, and capture kit (`"WGS"` or interval path, padded with `-ip 100`) |
| `gatkbundle` | `path` | Directory | Reference FASTA and known-sites VCFs (`dbsnp138`, `Mills_and_1000G`, `1000G_phase1`) |

## Outputs

| Output Channel | Type | Pattern / Format | Description |
| :--- | :--- | :--- | :--- |
| `recal_table` | `tuple` | `[sample_name, ${sample_name}_table_bqsr]` | Sample ID and GATK BQSR recalibration table |

## Process Code

```nextflow
process bqsr_BaseRecalibrator {
    container 'docker://broadinstitute/gatk:4.6.2.0'
    publishDir params.wes_outdir_bams, mode: 'copy'
    cpus 5
    memory 10.GB
    tag "BQSR on ${sample_name}"

    input:
    tuple val (sample_name), path (dedup_bam), path (dedup_bam_index), val (kit) 
    path gatkbundle // Pass reference fasta + bwa index files (.amb, .ann, .bwt, .pac, .sa)
                    // and also known_sites_1,2,3 with their indexes

    output:
    tuple val(sample_name), path ("${sample_name}_table_bqsr")
    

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
        BaseRecalibrator \
        -R "${gatkbundle}/Homo_sapiens_assembly38.fasta" \
        -I ${dedup_bam} \
        --use-original-qualities \
        -O ${sample_name}_table_bqsr \
        --known-sites "${gatkbundle}/Homo_sapiens_assembly38.dbsnp138.vcf" \
        --known-sites "${gatkbundle}/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz" \
        --known-sites "${gatkbundle}/1000G_phase1.snps.high_confidence.hg38.vcf.gz" \
        -L ${intervals} -ip 100
    """
}
```

## Usage Example

```nextflow
include { bqsr_BaseRecalibrator } from '../modules/bqsr_BaseRecalibrator'

workflow {
    bqsr_BaseRecalibrator(bqsr_input_ch, gatk_bundle_ch)
}
```
