#!/usr/bin/env nextflow

// nextflow run /home/david/git/unlost/main.nf -profile mipc --workflow cnvs --samples cnvs_samples.txt --cnv_bed /media/david/Data1Tb/DB/Twist_Exome_Core_Covered_Targets_hg38.bed -resume
// nextflow run dovelleiro/unlost -profile franklin -r dev -latest --workflow cnvs --samples cnvs_samples.txt --cnv_bed /mnt/DB/Twist_Exome_Core_Covered_Targets_hg38.bed -resume

nextflow.enable.dsl = 2


process preprocess_intervals {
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
        -R "${gatkbundle}/Homo_sapiens_assembly38.fasta" \
        -L ${cnv_bed} \
        --bin-length 0 \
        --padding 250 \
        -imr OVERLAPPING_ONLY \
        -O targets.preprocessed.interval_list
    """
}

process collect_read_counts {
    container 'docker://broadinstitute/gatk:4.6.2.0'
    publishDir "${params.outdir_vcfs}/cnvs/counts", mode: 'copy'
    cpus 4
    memory 10.GB
    tag "CollectReadCounts on ${sample_name}"

    input:
        tuple val(sample_name), path(bam), path(bai)
        path(gatkbundle)
        path(preprocessed_intervals)

    output:
        tuple val(sample_name), path("${sample_name}.tsv")

    script:
    """
    gatk CollectReadCounts \
        -L ${preprocessed_intervals} \
        -R "${gatkbundle}/Homo_sapiens_assembly38.fasta" \
        -imr OVERLAPPING_ONLY \
        -I ${bam} \
        --format TSV \
        -O ${sample_name}.tsv
    """
}

process annotate_and_filter_intervals {
    container 'docker://broadinstitute/gatk:4.6.2.0'
    publishDir "${params.outdir_vcfs}/cnvs/intervals", mode: 'copy'
    cpus 4
    memory 12.GB
    tag "Annotate and Filter cohort intervals"

    input:
        path(preprocessed_intervals)
        path(tsv_files)
        path(gatkbundle)
        path(mappability_track)
        path(mappability_idx)   
        path(segdup_track)
        path(segdup_idx)

    output:
        path("targets.annotated.tsv"), emit: annotated
        path("targets.cohort.gc.filtered.interval_list"), emit: filtered

    script:
    def input_tsvs = tsv_files.sort { it.name }.collect { "-I ${it}" }.join(' ')
    """
    gatk AnnotateIntervals \
        -L ${preprocessed_intervals} \
        -R "${gatkbundle}/Homo_sapiens_assembly38.fasta" \
        --mappability-track ${mappability_track} \
        --segmental-duplication-track ${segdup_track} \
        -imr OVERLAPPING_ONLY \
        -O targets.annotated.tsv

    gatk FilterIntervals \
        -L ${preprocessed_intervals} \
        --annotated-intervals targets.annotated.tsv \
        ${input_tsvs} \
        -imr OVERLAPPING_ONLY \
        -O targets.cohort.gc.filtered.interval_list
    """
}



workflow cnvs {
    // 1. Validate required parameters
    if (!params.samples)           error "ERROR: Missing required parameter '--samples'."
    if (!params.cnv_bed)           error "ERROR: Missing required parameter '--cnv_bed'."
    if (!params.cnv_mappability_track) error "ERROR: Missing required parameter '--cnv_mappability_track'."
    if (!params.cnv_segdup_track)      error "ERROR: Missing required parameter '--cnv_segdup_track'."
    if (!params.cnv_ploidy_priors)     error "ERROR: Missing required parameter '--cnv_ploidy_priors'."
    if (!params.gatkbundle)        error "ERROR: Missing required parameter '--gatkbundle'."
    if (!params.cnv_annotsv_db) error "ERROR: Missing required parameter '--cnv_annotsv_db'."

    // 2. Validate files on disk
        // 2. Validate files on disk
    def samples_file    = file(params.samples, checkIfExists: true)
    def cnv_bed_file    = file(params.cnv_bed, checkIfExists: true)
    def map_file        = file(params.cnv_mappability_track, checkIfExists: true)
    def map_idx_file    = file("${params.cnv_mappability_track}.idx", checkIfExists: true) // add index
    def segdup_file     = file(params.cnv_segdup_track, checkIfExists: true)
    def segdup_idx_file = file("${params.cnv_segdup_track}.idx", checkIfExists: true) // add index
    def priors_file     = file(params.cnv_ploidy_priors, checkIfExists: true)
    def gatkbundle_dir  = file(params.gatkbundle, checkIfExists: true)
    def annotsv_db_dir = file(params.cnv_annotsv_db, checkIfExists: true)
    file("${gatkbundle_dir}/Homo_sapiens_assembly38.fasta", checkIfExists: true)
    file("${gatkbundle_dir}/Homo_sapiens_assembly38.dict", checkIfExists: true)


    // 3. Parse the sample sheet once (name, bam, hpos, sex) and validate BAM + BAI files
    ch_rows = channel.fromPath(samples_file)
        .splitCsv(sep: '\t', header: true, strip: true)
        .filter { row -> row.name || row.bam }
        .map { row ->
            if (!row.name || !row.bam) {
                error "ERROR: Every row in '${params.samples}' must contain 'name' and 'bam' columns."
            }
            def bam_file = file(row.bam, checkIfExists: true)
            def bai_file = file("${row.bam}.bai").exists() ? file("${row.bam}.bai") : file(row.bam.replaceAll(/\.bam$/, '.bai'))
            if (!bai_file.exists()) {
                error "ERROR: Missing BAM index (.bai) for sample '${row.name}' (${row.bam})."
            }
            def raw_sex = row.sex?.toString()?.toUpperCase()
            def sex = (raw_sex in ['1', 'M', 'MALE']) ? '1' :
                      (raw_sex in ['2', 'F', 'FEMALE']) ? '2' :
                      error("ERROR: Invalid or missing 'sex' ('${row.sex}') for sample '${row.name}'. Use 1/M or 2/F.")
            def hpos = row.hpos?.toString()?.replaceAll(/['"]/, '')?.trim() ?: ""
            [ name: row.name, bam: bam_file, bai: bai_file, hpos: hpos, sex: sex ]
        }

    ch_hpos = ch_rows.map { row -> tuple(row.name, row.hpos) }
    ch_sex_table = ch_rows
        .map { row -> "${row.name}\t${row.sex}" }
        .collectFile(name: 'sex_table.tsv', newLine: true, sort: true)

    // 4. Preprocess intervals once
    ch_preproc_intervals = preprocess_intervals(gatkbundle_dir, cnv_bed_file)

    // 5. Collect read counts per sample
    ch_counts = collect_read_counts(
        ch_rows.map { row -> tuple(row.name, row.bam, row.bai) },
        gatkbundle_dir,
        ch_preproc_intervals
    )

    // 6. Sort TSVs deterministically so sample indices match across all cohort steps
    ch_sorted_counts = ch_counts
        .toSortedList { a, b -> a[0] <=> b[0] }

    ch_all_tsvs = ch_sorted_counts
        .map { list -> list.collect { it[1] } }

    // Build (sample_name, sample_index) pairs matching the exact sorted TSV order
    ch_sample_indices = ch_sorted_counts
        .flatMap { list ->
            list.withIndex().collect { item, idx -> tuple(item[0], idx) }
        }

    // 7. Annotate & Filter intervals across cohort
    ch_intervals = annotate_and_filter_intervals(
        ch_preproc_intervals,
        ch_all_tsvs,
        gatkbundle_dir,
        map_file,
        map_idx_file,
        segdup_file,
        segdup_idx_file
    )


  
}
