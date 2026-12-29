#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { fastqc as fastqc_raw    } from '../modules/fastqc.nf'
include { fastqc as fastqc_trim   } from '../modules/fastqc.nf'
include { MULTIQC as MULTIQC_raw  } from '../modules/MULTIQC.nf'
include { MULTIQC as MULTIQC_trim } from '../modules/MULTIQC.nf'
include { trim_galore } from '../modules/trim_galore.nf'
include { bwa_align } from '../modules/bwa_align.nf'
include { merge_bams } from '../modules/merge_bams.nf'
include { mark_duplicates } from '../modules/mark_duplicates.nf'
include { bqsr_BaseRecalibrator } from '../modules/bqsr_BaseRecalibrator.nf'
include { bqsr_ApplyBQSR } from '../modules/bqsr_ApplyBQSR.nf'
include { split_intervals } from '../modules/split_intervals.nf'
include { haplotypecaller_scatter } from '../modules/haplotypecaller_scatter.nf'
include { merge_gvcfs } from '../modules/merge_gvcfs.nf'
include { genotypegvcfs } from '../modules/genotypegvcfs.nf'
include { bcftools_norm } from '../modules/bcftools_norm.nf'
include { gatk_filtervcf } from '../modules/gatk_filtervcf.nf'
include { annotate_vcf } from '../modules/annotate_vcf.nf'
include { vcf_to_text } from '../modules/vcf_to_text.nf'
include { cnv_bam_to_txt } from '../modules/cnv_bam_to_txt.nf'
include { exomiser_params } from '../modules/exomiser_params.nf'
include { exomiser } from '../modules/exomiser.nf'
include { lirical } from '../modules/lirical.nf'
include { merge_exomiser_lirical_vep } from '../modules/merge_exomiser_lirical_vep.nf'
include { exomiser_lirical_vep_Excel } from '../modules/exomiser_lirical_vep_Excel.nf'

// Params inside main.nf (runs after CLI flags are parsed)
params.outdir                = "./results"
params.outdir_qc             = "${params.outdir}/01.QC"
params.outdir_bams           = "${params.outdir}/02.bams"
params.outdir_gvcfs          = "${params.outdir}/03.gvcfs"
params.outdir_vcfs           = "${params.outdir}/04.vcfs"
params.outdir_cnvs           = "${params.outdir}/05.cnvs"
params.outdir_prioritization = "${params.outdir}/06.prioritization"
params.merged_results        = "${params.outdir}/07.merged_results"
params.tempdir               = "${params.outdir}/temp"

workflow wes {
    ////////////////////        Samples file info       ////////////////////////////

    // 1. Parse TSV once
    ch_rows = channel.fromPath(params.samples)
        .splitCsv(sep: '\t', header: true)

    // 2. Full channel: all columns as a tuple (name, lane, name_lane fastq1, fastq2, hpos, kit)
    ch_full = ch_rows
        .map { row -> tuple(row.name, row.lane, row.fastq1, row.fastq2, row.hpos, row.kit) }

    // 3. Reduced channel: drop lane, fastq1, fastq2 -> (name, hpos, kit), unique rows
    ch_unique = ch_rows
        .map { row -> tuple(row.name, row.hpos, row.kit) }
        .unique()

    // 4. Only sample name and Kit
    sample_kit_ch = ch_unique.map { row -> tuple(row[0], row[2]) }

    ////////////////////        QC and Trimming         ////////////////////////////

    // FastQC_raw: only sample, fast1 anf fastq2
    fastqc_raw_ch = fastqc_raw(ch_full.map { row -> [ row[0], row[1], row[2], row[3] ]},"raw")

    // MultiQC_raw
    MULTIQC_raw(fastqc_raw_ch.collect(),"Raw")
        
    // Trim galore
    trim_galore_ch = trim_galore(ch_full.map { row -> [ row[0], row[1], row[2], row[3] ]})
        
    // FastQC_trimmed
    fastqc_trimmed_ch = fastqc_trim(trim_galore_ch,"trimmed")
       
    // MultiQC_trimmed 
    MULTIQC_trim(fastqc_trimmed_ch.collect(),"Trimmed")

    ////////////////////        ALIGN and MERGE bams         ///////////////////////

    // GATK bundle as DIR in a channel
    gatk_bundle_ch = file(params.gatkbundle, checkIfExists: true)

    // BWA align
    aligned_ch = bwa_align(trim_galore_ch, gatk_bundle_ch)

    // Group BAMs
    // Count lanes per sample
    // Calculate the lane count per sample from your sample sheet and pass it using groupKey. 
    // This allows single-lane samples like NMDR07 to move forward immediately without waiting for NMDR09.
    lane_counts_ch = ch_rows
        .map { row -> tuple(row.name, 1) }
        .groupTuple()
        .map { name, ones -> tuple(name, ones.size()) }

    // Attach groupKey before grouping
    grouped_bams_ch = aligned_ch
        .combine(lane_counts_ch, by: 0)
        .map { name, bam, count -> tuple(groupKey(name, count), bam) }
        .groupTuple()

    merged_bams_ch = merge_bams(grouped_bams_ch)

    ////////////////               Mark Duplicates                 /////////////////

    // To manage memory fow WGS, I pass the kit
    mark_dup_input_ch = merged_bams_ch.join(sample_kit_ch, by: 0)
    mark_duplicates_ch = mark_duplicates(mark_dup_input_ch)

    ////////////////////                BQSR                 ///////////////////////

    // bqsr_BaseRecalibrator
    bqsr_BaseRecalibrator_data = ch_unique.join(mark_duplicates_ch, by:0)
    bqsr_BaseRecalibrator_data = bqsr_BaseRecalibrator_data.map { tuple -> tuple[0,3,4,2] }
    bqsr_BaseRecalibrator_ch=bqsr_BaseRecalibrator(bqsr_BaseRecalibrator_data,gatk_bundle_ch)

    // bqsr_ApplyBQSR 
    bqsr_ApplyBQSR_data = bqsr_BaseRecalibrator_ch.join(mark_duplicates_ch, by:0)
    bqsr_ApplyBQSR_data = bqsr_ApplyBQSR_data.join(ch_unique.map { tuple -> tuple[0,2] }, by:0)
    // bqsr_ApplyBQSR_data.view()
    bqsr_ApplyBQSR_ch = bqsr_ApplyBQSR(bqsr_ApplyBQSR_data, gatk_bundle_ch)
    // bqsr_ApplyBQSR_ch.view()

    ///////////////////              HAPLOTYPECALLER             ///////////////////

    // split_intervals
    split_intervals_data = bqsr_ApplyBQSR_ch.join(ch_unique.map { tuple -> tuple[0,2] }, by:0)
    split_intervals_ch = split_intervals(split_intervals_data, gatk_bundle_ch)

    // Expand split files into individual channels
    haplo_input = split_intervals_ch.flatMap { sample, interval_files, bam, bai ->
        interval_files.collect { interval_file ->
            tuple(sample, bam, bai, interval_file)
        }
    }

    // Run HaplotypeCaller scatter
    haplo_scatter_ch = haplotypecaller_scatter(haplo_input, gatk_bundle_ch)


    ///////////////////              GENOTYPEGVCF                ///////////////////
    // Group by sample and merge
    merge_input = haplo_scatter_ch
        .map { row -> tuple(row[0], row[1]) }
        .groupTuple(size: params.scatter_count)

    merged_gvcf_ch = merge_gvcfs(merge_input)

    // GenotypeGVCFs
    genotypegvcfs_ch =genotypegvcfs(merged_gvcf_ch,gatk_bundle_ch)
    // genotypegvcfs_ch.view()

    //////////        VCF Normalization, Filtering and TXT generation      /////////

    // Normalize & split multi-allelics before hard-filtering
    norm_vcf_ch = bcftools_norm(genotypegvcfs_ch, gatk_bundle_ch)

    // Hard filtering with GATK
    gatk_filtervcf_ch = gatk_filtervcf(norm_vcf_ch)

    // Annotate with VEP
    annotate_vcf_ch = annotate_vcf( gatk_filtervcf_ch,gatk_bundle_ch, params.vep_data, 
                    params.cadd, params.spliceai, params.dbnsfp)

    // Annotated-vcf to tab sepparated with bcftools
    vcf_to_text (annotate_vcf_ch)

    // CNV BAM to TXT
    cnv_bam_to_txt(bqsr_ApplyBQSR_ch.join(ch_unique.map { tuple -> tuple[0,2] }, by:0),
                                        gatk_bundle_ch)

    ///////////////////               EXOMISER                   ///////////////////

    exomiser_params_ch = exomiser_params(gatk_filtervcf_ch.join(ch_unique).map { tuple -> tuple[0,3] }
                        .combine(channel.of('phenixPrioritiser', 'hiPhivePrioritiser')),
            params.exomiser_data,
            params.exomiser_data_version)

    exomiser_ch = exomiser(exomiser_params_ch.combine(gatk_filtervcf_ch, by:0), params.exomiser_data)

    grouped_exomiser_ch = exomiser_ch
            .groupTuple(size: 2)
            .map { sample_name, algos, variants, genes, _htmls ->
                def p_idx = algos.indexOf('phenixPrioritiser')
                def h_idx = algos.indexOf('hiPhivePrioritiser')
                return [
                    sample_name,
                    variants[p_idx],
                    variants[h_idx],
                    genes[p_idx],
                    genes[h_idx]
                ]
            }
    ///////////////////               LIRICAL                   ///////////////////

    lirical_input_ch = gatk_filtervcf_ch
            .join(ch_unique)
            .map { row -> [row[0], row[1], row[2], row[3]] } // [sample_name, vcf, vcf_tbi, hpos]

    lirical_ch = lirical(lirical_input_ch, params.lirical_data, params.exomiser_data,params.exomiser_data_version)

    //////////////         Exomiser + LIRICAL TSV + VEP-TSV            //////////////

    merge_input_ch = grouped_exomiser_ch
        .join(lirical_ch.map { sample_name, tsv, _html -> [sample_name, tsv] }, by: 0)
        .join(vcf_to_text.out, by: 0)

    merge_results_ch=merge_exomiser_lirical_vep(merge_input_ch)

    // Excel report
    exomiser_lirical_vep_Excel(merge_results_ch)
    
    
    
    
}
