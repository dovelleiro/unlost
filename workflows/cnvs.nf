#!/usr/bin/env nextflow

// nextflow run /home/david/git/unlost/main.nf -profile mipc --workflow cnvs --samples cnvs_samples.txt --cnv_bed /media/david/Data1Tb/DB/Twist_Exome_Core_Covered_Targets_hg38.bed -resume
// nextflow run dovelleiro/unlost -profile franklin -r dev -latest --workflow cnvs --samples cnvs_samples.txt --cnv_bed /mnt/DB/Twist_Exome_Core_Covered_Targets_hg38.bed -resume

nextflow.enable.dsl = 2


process preprocess_intervals {
    container 'docker://broadinstitute/gatk:4.6.2.0'
    publishDir params.cnv_outdir_intervals, mode: 'copy'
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
    publishDir params.cnv_read_counts, mode: 'copy'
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
    publishDir params.cnv_filt_ann_intervals, mode: 'copy'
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

process determine_contig_ploidy {
    container 'docker://broadinstitute/gatk:4.6.2.0'
    publishDir params.cnv_determine_contig_ploidy, mode: 'copy'
    cpus 8
    memory 16.GB
    tag "DetermineGermlineContigPloidy (Cohort)"

    input:
        path(filtered_intervals)
        path(tsv_files)
        path(ploidy_priors)

    output:
        path("ploidy-model"), emit: model
        path("ploidy-calls"), emit: calls

    script:
    def input_tsvs = tsv_files.collect { "-I ${it}" }.join(' ')
    """
    export PYTENSOR_FLAGS="base_compiledir=\$PWD/.pytensor"
    export OMP_NUM_THREADS=${task.cpus}
    export OPENBLAS_NUM_THREADS=${task.cpus}
    export MKL_NUM_THREADS=${task.cpus}
    export NUMEXPR_NUM_THREADS=${task.cpus}

    # Down-weight XXX / XYY in WES. Fails loudly if the expected columns are absent.
    awk -F'\\t' 'BEGIN { OFS="\\t" }
        NR==1 {
            for (i=1; i<=NF; i++) { sub(/\\r\$/, "", \$i); c[\$i]=i }
            if (!("PLOIDY_PRIOR_2" in c) || !("PLOIDY_PRIOR_3" in c)) {
                print "ERROR: priors need PLOIDY_PRIOR_2 and PLOIDY_PRIOR_3 columns" > "/dev/stderr"
                exit 1
            }
            print; next
        }
        \$1=="chrX" { \$(c["PLOIDY_PRIOR_3"])="0.0001" }
        \$1=="chrY" { \$(c["PLOIDY_PRIOR_2"])="0.0001" }
        { print }
    ' ${ploidy_priors} > adjusted_ploidy_priors.tsv

    gatk DetermineGermlineContigPloidy \
        -L ${filtered_intervals} \
        --interval-merging-rule OVERLAPPING_ONLY \
        ${input_tsvs} \
        --contig-ploidy-priors adjusted_ploidy_priors.tsv \
        --output . \
        --output-prefix ploidy
    """
}

process check_ploidy_vs_sex {
    container 'docker://dovelleiro/cbra.bcftools:1.23'
    publishDir params.cnv_determine_contig_ploidy, mode: 'copy'
    cpus 1
    memory 1.GB
    tag "Check ploidy vs reported sex"

    input:
        path(ploidy_calls)
        path(sex_table)

    output:
        path("sex_check.tsv")

    script:
    """
    printf "Sample\\tReported_sex\\tchrX\\tchrY\\tStatus\\n" > sex_check.tsv
    for d in ${ploidy_calls}/SAMPLE_*; do
        name=\$(cat \$d/sample_name.txt)
        sex=\$(awk -F'\\t' -v n="\$name" '\$1==n { print \$2 }' ${sex_table})
        x=\$(awk -F'\\t' '\$1=="chrX" { print \$2 }' \$d/contig_ploidy.tsv)
        y=\$(awk -F'\\t' '\$1=="chrY" { print \$2 }' \$d/contig_ploidy.tsv)
        expected="2,0"
        if [ "\$sex" = "1" ]; then expected="1,1"; fi
        status=OK
        if [ -z "\$sex" ]; then
            status=NAME_NOT_IN_SHEET
        elif [ "\$sex" = "U" ]; then
            case "\$x,\$y" in
                1,1) status=INFERRED_MALE ;;
                2,0) status=INFERRED_FEMALE ;;
                *)   status=ATYPICAL_REVIEW ;;
            esac
        elif [ "\$x,\$y" != "\$expected" ]; then
            status=MISMATCH
            echo "WARNING: \$name ploidy X=\$x Y=\$y does not match reported sex" >&2
        fi
        printf "%s\\t%s\\t%s\\t%s\\t%s\\n" "\$name" "\$sex" "\$x" "\$y" "\$status" >> sex_check.tsv
    done
    """
}

process germline_cnv_caller {
    container 'docker://broadinstitute/gatk:4.6.2.0'
    publishDir "${params.outdir_vcfs}/cnvs/gcnv_calls", mode: 'copy'
    cpus 20
    memory 80.GB
    tag "GermlineCNVCaller (Cohort)"

    input:
        path(filtered_intervals)
        path(annotated_intervals)
        path(tsv_files)
        path(ploidy_calls)

    output:
        path("cohort-model"), emit: model
        path("cohort-calls"), emit: calls

    script:
    def input_tsvs = tsv_files.collect { "-I ${it}" }.join(' ')
    // Exome tuning (GATK tutorial values), on by default. Disable with --gcnv_sensitive false
    def tuning = "${params.gcnv_sensitive}" != 'false' ? [
        '--class-coherence-length 1000',
        '--cnv-coherence-length 1000',
        '--enable-bias-factors false',
        '--interval-psi-scale 1.0E-6',
        '--log-mean-bias-standard-deviation 0.01',
        '--sample-psi-scale 1.0E-6'
    ].join(' ') : ''
    """
    export PYTENSOR_FLAGS="base_compiledir=\$PWD/.pytensor"
    export OMP_NUM_THREADS=${task.cpus}
    export OPENBLAS_NUM_THREADS=${task.cpus}
    export MKL_NUM_THREADS=${task.cpus}
    export NUMEXPR_NUM_THREADS=${task.cpus}

    gatk GermlineCNVCaller \
        --run-mode COHORT \
        -L ${filtered_intervals} \
        ${input_tsvs} \
        --contig-ploidy-calls ${ploidy_calls} \
        --annotated-intervals ${annotated_intervals} \
        --interval-merging-rule OVERLAPPING_ONLY \
        ${tuning} \
        --output . \
        --output-prefix cohort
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
            def sex =   (raw_sex in ['1', 'M', 'MALE']) ? '1' :
                        (raw_sex in ['2', 'F', 'FEMALE']) ? '2' :
                        (raw_sex in [null, '', 'U', 'UNKNOWN', 'NA', '0']) ? 'U' :
                        error("ERROR: Invalid 'sex' ('${row.sex}') for sample '${row.name}'. Use 1/M, 2/F or U.")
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

    // 8. Determine contig ploidy across cohort
    ch_ploidy = determine_contig_ploidy(
        ch_intervals.filtered,
        ch_all_tsvs,
        priors_file
    )
    
    check_ploidy_vs_sex(ch_ploidy.calls, ch_sex_table)

    // 9. Call CNVs across cohort
    ch_gcnv = germline_cnv_caller(
        ch_intervals.filtered,
        ch_intervals.annotated,
        ch_all_tsvs,
        ch_ploidy.calls
    )

}
