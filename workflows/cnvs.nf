#!/usr/bin/env nextflow

// nextflow run dovelleiro/unlost -profile mipc -r dev -latest --workflow cnvs --samples cnvs_samples.txt -resume --cnv_bed /media/david/Data1Tb/DB/Twist_Exome_Core_Covered_Targets_hg38.bed --umap_k100 /home/david/Desktop/00.00.CBRA/01.Exome/07.cnvs/hg38_umap_k100_single_merged.bed --ploidy_priors /home/david/Desktop/00.00.CBRA/01.Exome/07.cnvs/contig_ploidy_priors_hg38.tsv --mappability_track /home/david/Desktop/00.00.CBRA/01.Exome/07.cnvs/hg38_umap_k100_single_merged.bed --segdup_track /home/david/Desktop/00.00.CBRA/01.Exome/07.cnvs/hg38_segdups_merged.bed
// nextflow run /home/david/git/unlost/main.nf -profile mipc --workflow cnvs --samples cnvs_samples.txt -resume --cnv_bed /media/david/Data1Tb/DB/Twist_Exome_Core_Covered_Targets_hg38.bed  --umap_k100 /home/david/Desktop/00.00.CBRA/01.Exome/07.cnvs/hg38_umap_k100_single_merged.bed --ploidy_priors /home/david/Desktop/00.00.CBRA/01.Exome/07.cnvs/contig_ploidy_priors_hg38.tsv --mappability_track /home/david/Desktop/00.00.CBRA/01.Exome/07.cnvs/hg38_umap_k100_single_merged.bed --segdup_track /home/david/Desktop/00.00.CBRA/01.Exome/07.cnvs/hg38_segdups_merged.bed


// nextflow run /home/david/git/unlost/main.nf -profile mipc --workflow cnvs   --samples cnvs_samples.txt --cnv_bed /media/david/Data1Tb/DB/Twist_Exome_Core_Covered_Targets_hg38.bed --umap_k100 /media/david/Data1Tb/cnvs_annotations/hg38_umap_k100_single_merged.bed --ploidy_priors /media/david/Data1Tb/cnvs_annotations/contig_ploidy_priors_hg38.tsv --mappability_track /media/david/Data1Tb/cnvs_annotations/hg38_umap_k100_single_merged.bed --segdup_track /media/david/Data1Tb/cnvs_annotations/hg38_segdups_merged.bed --annotsv_db /media/david/Data1Tb/cnvs_annotations/annotsv_db -resume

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

process determine_contig_ploidy {
    container 'docker://broadinstitute/gatk:4.6.2.0'
    publishDir "${params.outdir_vcfs}/cnvs/ploidy", mode: 'copy'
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
    """
    export PYTENSOR_FLAGS="base_compiledir=\$PWD/.pytensor"
    export OMP_NUM_THREADS=8
    export OPENBLAS_NUM_THREADS=8
    export MKL_NUM_THREADS=8
    export NUMEXPR_NUM_THREADS=8

    # Prevent false XXX (chrX=3) or XYY (chrY=2) ploidy assignments in WES
    awk -F'\\t' 'BEGIN{OFS="\\t"}
        NR==1 {
            for(i=1;i<=NF;i++) c[\$i]=i;
            print; next
        }
        \$1=="chrX" && ("PLOIDY_3" in c) { \$(c["PLOIDY_3"])="0.0001" }
        \$1=="chrY" && ("PLOIDY_2" in c) { \$(c["PLOIDY_2"])="0.0001" }
        { print }
    ' contig_ploidy_priors_hg38.tsv > adjusted_ploidy_priors_hg38.tsv

    gatk DetermineGermlineContigPloidy \\
        -L targets.cohort.gc.filtered.interval_list \\
        --interval-merging-rule OVERLAPPING_ONLY \\
        -I NMD04.tsv -I NMD05.tsv -I NMD06.tsv -I NMD07.tsv -I NMD08.tsv -I NMD10.tsv -I NMD11.tsv -I NMD12.tsv -I NMD13.tsv -I NMD14.tsv -I NMD16.tsv -I NMD17.tsv -I NMD18.tsv -I NMD19.tsv -I NMD21.tsv -I NMD23.tsv -I NMD24.tsv -I NMD25.tsv -I NMD26.tsv -I NMD27.tsv -I NMD28.tsv -I NMD29.tsv -I NMD30.tsv -I NMD31.tsv -I NMD35.tsv -I NMD37.tsv -I NMD39.tsv \\
        --contig-ploidy-priors adjusted_ploidy_priors_hg38.tsv \\
        --output . \\
        --output-prefix ploidy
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
    def input_tsvs = tsv_files.sort { it.name }.collect { "-I ${it}" }.join(' ')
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
        --output . \
        --output-prefix cohort
    """
}

process postprocess_germline_cnv {
    container 'docker://broadinstitute/gatk:4.6.2.0'
    publishDir "${params.outdir_vcfs}/cnvs/vcfs", mode: 'copy'
    cpus 4
    memory 12.GB
    tag "PostprocessGermlineCNVCalls on ${sample_name}"

    input:
        tuple val(sample_name), val(sample_index)
        path(gcnv_calls)
        path(gcnv_model)
        path(ploidy_calls)
        path(gatkbundle)

    output:
        tuple val(sample_name),
              path("${sample_name}.genotyped_intervals.vcf.gz"),
              path("${sample_name}.genotyped_intervals.vcf.gz.tbi"),
              path("${sample_name}.genotyped_segments.vcf.gz"),
              path("${sample_name}.genotyped_segments.vcf.gz.tbi"),
              path("${sample_name}.denoised_copy_ratios.tsv")

    script:
    """
    gatk PostprocessGermlineCNVCalls \
        --model-shard-path ${gcnv_model} \
        --calls-shard-path ${gcnv_calls} \
        --allosomal-contig chrX \
        --allosomal-contig chrY \
        --contig-ploidy-calls ${ploidy_calls} \
        --sample-index ${sample_index} \
        --output-genotyped-intervals ${sample_name}.genotyped_intervals.vcf.gz \
        --output-genotyped-segments ${sample_name}.genotyped_segments.vcf.gz \
        --output-denoised-copy-ratios ${sample_name}.denoised_copy_ratios.tsv \
        --sequence-dictionary "${gatkbundle}/Homo_sapiens_assembly38.dict"
    """
}

// Add Cohort Frequency Filtering (JointGermlineCNVSegmentation)
// Before annotating individual samples, cluster the segments across the batch to flag capture-kit artifacts (variants appearing at high frequency in the internal cohort).
process joint_cnv_segmentation {
    container 'docker://broadinstitute/gatk:4.6.2.0'
    publishDir "${params.outdir_vcfs}/cnvs/cohort_vcf", mode: 'copy'
    cpus 4
    memory 16.GB
    tag "JointGermlineCNVSegmentation"

    input:
        path(seg_vcfs)
        path(seg_tbis)
        path(filtered_intervals)
        path(gatkbundle)
        path(ped_file)

    output:
        path("cohort.clustered.vcf.gz"), emit: vcf
        path("cohort.clustered.vcf.gz.tbi"), emit: tbi

    script:
    def vcf_inputs = seg_vcfs.sort { f -> f.name }.collect { f -> "-V ${f}" }.join(' ')
    """
    gatk JointGermlineCNVSegmentation \
        -R "${gatkbundle}/Homo_sapiens_assembly38.fasta" \
        ${vcf_inputs} \
        --model-call-intervals ${filtered_intervals} \
        --pedigree ${ped_file} \
        -O cohort.clustered.vcf.gz
    """
}



// Pre-filter Normal Diploid Segments (CN == 2)
// PostprocessGermlineCNVCalls outputs every reference segment in the genome (ALT="." or GT="0"). 
// Strip those out per sample so AnnotSV runs in seconds instead of minutes and only scores actual deletions/duplications.
//      # Filter non-reference CNV segments using GATK-gCNV recommended WES quality thresholds:
//    # 1. GATK PostprocessGermlineCNVCalls default QS cutoffs by copy number state:
//    #    - Duplications (CN >= 3):           QS >= 50  (--duplication-qs-threshold 50)
//    #    - Heterozygous deletions (CN == 1): QS >= 100 (--het-deletion-qs-threshold 100)
//    #    - Homozygous deletions (CN == 0):   QS >= 400 (--hom-deletion-qs-threshold 400)
//    #    Docs: https://broadinstitute.org
//    #
//    # 2. Clinical WES sensitivity adjustment for 1-2 exon calls (NP = 1 or 2) per Babadi et al. (Nat Genet 2023):
//    #    - Single/two-exon deletions in neuromuscular genes (e.g. DMD, SMN1) often score between QS 50-100;
//    #      requiring QS >= 50 for CN <= 1 when NP <= 2 preserves diagnostic sensitivity while suppressing noise.
//    #    Ref: https://nih.gov


// UPDATED filter_nonref_cnvs
//==============================
// The updated filter_nonref_cnvs keeps your existing copy-number sensitivity rules while adding per-exon quality (FORMAT/QA) 
//    and breakpoint sharpness (FORMAT/QSS, FORMAT/QSE) checks to block flat-coverage false positives.
// Specifically, for a CNV segment to pass, it must meet three layers of criteria:
//  • Non-reference genotype: Excludes normal diploid (0, 0/0, 0|0) and missing (., ./.) calls.
//  • Sharp segment boundaries (QSS >= 5 and QSE >= 5): Requires an abrupt copy-number jump at both the start (QSS) and 
//      end (QSE) of the CNV, filtering out gradual exome GC-bias waves.
//  • Copy-number-specific total (QS) + per-exon (QA) confidence:
//	  • Duplications (CN >= 3): Requires total segment quality QS >= 50 and average per-exon quality QA >= 12.
//	  • Heterozygous deletions (CN == 1): Requires QS >= 100 and QA >= 15 (so a 100-exon region with tiny QA = 2 
//        noise can no longer pass just by adding up QS).
//	  • Homozygous deletions (CN == 0): Requires QS >= 400 and QA >= 20.
//	  • Small 1–2 exon deletions (CN <= 1 and NP <= 2): Preserves sensitivity for single/two-exon neuromuscular 
//         deletions (like DMD or SMN1) with QS >= 50 and QA >= 25.
    
    
process filter_nonref_cnvs {
    container 'quay.io/biocontainers/bcftools:1.21--h8b25389_0'
    publishDir "${params.outdir_vcfs}/cnvs/filtered_vcfs", mode: 'copy'
    cpus 2
    memory 4.GB
    tag "Filter non-ref CNVs on ${sample_name}"

    input:
        tuple val(sample_name), path(seg_vcf), path(seg_tbi)

    output:
        tuple val(sample_name), path("${sample_name}.cnvs.nonref.vcf.gz")

    script:
    """
    bcftools view -i '
        GT!="0" && GT!="0/0" && GT!="0|0" && GT!="." && GT!="./." &&
        FORMAT/QSS >= 5 && FORMAT/QSE >= 5 && (
            (FORMAT/CN >= 3 && FORMAT/QS >= 50  && FORMAT/QA >= 12) ||
            (FORMAT/CN == 1 && FORMAT/QS >= 100 && FORMAT/QA >= 15) ||
            (FORMAT/CN == 0 && FORMAT/QS >= 400 && FORMAT/QA >= 20) ||
            (FORMAT/CN <= 1 && FORMAT/NP <= 2 && FORMAT/QS >= 60 && FORMAT/QA >= 30)
        )
    ' ${seg_vcf} -Oz -o ${sample_name}.cnvs.nonref.vcf.gz
    """
}




// Run AnnotSV with Native HPO Prioritization
// AnnotSV natively supports HPO terms via its -hpo flag (powered by Exomiser/PhenoDigm gene-phenotype matching), 
// which ranks CNVs overlapping genes associated with the patient's symptoms.

process run_annotsv {
    container 'docker://ghcr.io/kchennen/annotsv:3.5.5'
    publishDir "${params.outdir_vcfs}/cnvs/annotsv", mode: 'copy'
    cpus 1
    memory 4.GB
    tag "AnnotSV on ${sample_name}"

    input:
        tuple val(sample_name), path(nonref_vcf), val(hpos)
        path(annotsv_db)

    output:
        tuple val(sample_name), path("${sample_name}.annotsv.tsv")

    script:
    def clean_hpos = hpos ? hpos.replaceAll(/['"]/, '').trim() : ""
    def hpo_arg = (clean_hpos != "" && clean_hpos != "NA") ? "-hpo '${clean_hpos}'" : ""
    """
    if [ \$(zgrep -vc "^#" ${nonref_vcf}) -eq 0 ]; then
        printf "AnnotSV_ID\\tNote\\n" > ${sample_name}.annotsv.tsv
        printf "NONE\\tNo non-reference CNVs passing QS>=20\\n" >> ${sample_name}.annotsv.tsv
    else
        AnnotSV \
            -SVinputFile ${nonref_vcf} \
            -genomeBuild GRCh38 \
            -annotationsDir ${annotsv_db} \
            -SVminSize 50 \
            -reciprocal 1 \
            -overlap 50 \
            ${hpo_arg} \
            -outputDir . \
            -outputFile ${sample_name}.annotsv.tsv
    fi
    """
}


// merge the internal cohort AF from JointGermlineCNVSegmentation directly into the AnnotSV TSV
// Because AnnotSV only knows public population frequencies (gnomAD, DGV, 1000G)—it has zero visibility into technical artifacts specific to your Twist Exome capture kit or local lab pipeline.
// Merging your internal cohort AF directly into the AnnotSV TSV gives you a single, unified table for clinical triage instead of forcing you to manually cross-reference two separate files for every candidate variant.

// Concrete Reasons This Matters for Your WES Pipeline

// 1. Catching Capture-Kit & Reference Artifacts: Even after GATK's FilterIntervals and GC-correction, certain Twist Exome targets 
//     (high-GC regions, segmental duplications, or pseudogenes like SMN1/SMN2 or STRC) systematically produce false-positive CNV calls 
//     across unrelated samples in the same sequencing batch. If a CNV appears in 15 out of 40 samples (Cohort_AF = 0.375), 
//     it is almost certainly technical noise—even if AnnotSV scores it as ACMG_class = 3 or 4 because it is rare in gnomAD WGS.
// 2. One-Pass Filtering in Excel/R/Python: Without merging, your workflow leaves you with two disconnected outputs:
// 	• cohort.clustered.vcf.gz (has your internal Cohort_AC / Cohort_AF, but no gene names, HPO scores, or gnomAD data).
// 	• ${sample_name}.annotsv.tsv (has HPO scores, gnomAD, and ACMG classes, but no idea how many other patients in your batch share the exact same call).
// Merging them lets you apply a single compound filter (e.g., ACMG_class >= 3 AND gnomAD_AF < 0.01 AND Cohort_AF <= 0.05).
// 3. Spotting Shared Disease Signals vs. Noise: Because your cohort contains neuromuscular patients, seeing Cohort_AC = 2 (Cohort_AF = 0.05) 
//     on a known neuromuscular gene (like DMD or PMP22) tells you two patients share a real pathogenic hit, 
//     whereas seeing Cohort_AC = 12 (Cohort_AF = 0.30) across unrelated phenotypes immediately flags a recurrent batch artifact.

// Because JointGermlineCNVSegmentation outputs both deletions (DEL) and duplications (DUP) in the same VCF—and a locus might have 
// a deletion in one sample and a duplication in another—the script below matches both coordinates (≥ 50% reciprocal overlap) AND CNV type (DEL vs DUP) 
// so deletions are only counted against cohort deletions, and duplications against cohort duplications.

// Comentarios de arriba eran para joint_cnv_segmentation

// Replacing joint_cnv_segmentation with the bcftools + bedtools reciprocal-overlap calculation inside merge_cohort_af (from the previous step) 
// completely bypasses GATK's SV JointGermlineCNVSegmentation walker while giving you the exact same Cohort_AC, Cohort_AN, and Cohort_AF columns across all 27 samples.



process merge_cohort_af {
    container 'docker://dovelleiro/cbra.bcftools:1.23'
    publishDir "${params.outdir_vcfs}/cnvs/final_annotated", mode: 'copy'
    cpus 2
    memory 4.GB
    tag "Merge Cohort AF on ${sample_name}"

    input:
        tuple val(sample_name), path(annotsv_tsv)
        path(all_nonref_vcfs)

    output:
        tuple val(sample_name), path("${sample_name}.annotsv.cohort_af.tsv")

    script:
    """
    # Extract normalized BED-like cohort intervals: chrom(no chr), start, end, svtype, sample
    rm -f cohort_calls.tsv
    total_samples=0
    for vcf in *.cnvs.nonref.vcf.gz; do
        total_samples=\$((total_samples + 1))
        sname=\$(basename "\$vcf" .cnvs.nonref.vcf.gz)
        zcat "\$vcf" | awk -F'\\t' -v s="\$sname" '
            !/^#/ {
                chr = \$1; sub(/^chr/, "", chr);
                start = \$2 + 0;
                end = start;
                if (match(\$8, /END=[0-9]+/)) {
                    end = substr(\$8, RSTART+4, RLENGTH-4) + 0;
                }
                svtype = (\$5 ~ /DEL/) ? "DEL" : ((\$5 ~ /DUP/) ? "DUP" : \$5);
                print chr "\\t" start "\\t" end "\\t" svtype "\\t" s;
            }
        ' >> cohort_calls.tsv
    done
    touch cohort_calls.tsv
    cohort_an=\$((total_samples * 2))

    awk -F'\\t' -v an="\$cohort_an" 'BEGIN { OFS="\\t" }
    NR == FNR {
        n++;
        c_chr[n]  = \$1;
        c_s[n]    = \$2 + 0;
        c_e[n]    = \$3 + 0;
        c_type[n] = \$4;
        c_samp[n] = \$5;
        next;
    }
    FNR == 1 {
        print \$0, "Cohort_AC", "Cohort_AN", "Cohort_AF";
        next;
    }
    {
        if (\$1 == "NONE" || NF < 6) {
            printf "%s\\t0\\t%d\\t0.0000\\n", \$0, an;
            next;
        }
        q_chr = \$2; sub(/^chr/, "", q_chr);
        q_s   = \$3 + 0;
        q_e   = \$4 + 0;
        raw_t = \$6;
        q_t   = (raw_t ~ /DEL|LOSS/) ? "DEL" : ((raw_t ~ /DUP|GAIN/) ? "DUP" : raw_t);
        len1  = (q_e - q_s > 0) ? (q_e - q_s) : 1;

        delete seen;
        ac = 0;
        for (i = 1; i <= n; i++) {
            if (c_chr[i] == q_chr && c_type[i] == q_t) {
                ov_s = (q_s > c_s[i]) ? q_s : c_s[i];
                ov_e = (q_e < c_e[i]) ? q_e : c_e[i];
                ov   = ov_e - ov_s;
                if (ov > 0) {
                    len2 = (c_e[i] - c_s[i] > 0) ? (c_e[i] - c_s[i]) : 1;
                    if ((ov / len1) >= 0.5 && (ov / len2) >= 0.5) {
                        if (!(c_samp[i] in seen)) {
                            seen[c_samp[i]] = 1;
                            ac++;
                        }
                    }
                }
            }
        }
        af = (an > 0) ? (ac / an) : 0;
        printf "%s\\t%d\\t%d\\t%.4f\\n", \$0, ac, an, af;
    }' cohort_calls.tsv ${annotsv_tsv} > ${sample_name}.annotsv.cohort_af.tsv
    """
}



process summarize_cohort_candidates {
    container 'docker://dovelleiro/cbra.bcftools:1.23'
    publishDir "${params.outdir_vcfs}/cnvs", mode: 'copy'
    cpus 1
    memory 2.GB
    tag "Summarize cohort CNV candidates"

    input:
        path(all_cohort_tsvs)

    output:
        path("cohort_candidate_cnvs.summary.tsv")

    script:
    """
    awk -F'\\t' 'BEGIN { OFS="\\t" }
    FNR == 1 {
        for (i = 1; i <= NF; i++) col[\$i] = i;
        next;
    }
    {
        mode  = \$(col["Annotation_mode"]);
        ac    = \$(col["Cohort_AC"]) + 0;
        qual  = \$(col["QUAL"]) + 0;
        acmg  = \$(col["ACMG_class"]);
        gsub(/^full=/, "", acmg);

        if (mode == "full" && ac <= 2 && qual >= 50 && (acmg == "3" || acmg == "4" || acmg == "5")) {
            locus = "chr" \$(col["SV_chrom"]) ":" \$(col["SV_start"]) "-" \$(col["SV_end"]);
            printf "%s\\t%s\\t%s\\t%s\\t%s\\t%.2f\\t%s\\t%s\\t%d\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n",
                \$(col["Samples_ID"]),
                locus,
                \$(col["SV_type"]),
                \$(col["SV_length"]),
                \$(col["CytoBand"]),
                qual,
                acmg,
                \$(col["AnnotSV_ranking_score"]),
                ac,
                \$(col["Cohort_AN"]),
                \$(col["Cohort_AF"]),
                \$(col["Gene_count"]),
                \$(col["Gene_name"]),
                \$(col["OMIM_ID"]),
                \$(col["OMIM_phenotype"]),
                \$(col["GenCC_disease"]);
        }
    }' *.annotsv.cohort_af.tsv | sort -t\$'\\t' -k7,7nr -k8,8gr -k9,9n -k6,6gr > body.tsv

    printf "Sample_ID\\tLocus\\tSV_type\\tSV_length\\tCytoBand\\tQUAL\\tACMG_class\\tAnnotSV_ranking_score\\tCohort_AC\\tCohort_AN\\tCohort_AF\\tGene_count\\tGene_name\\tOMIM_ID\\tOMIM_phenotype\\tGenCC_disease\\n" > cohort_candidate_cnvs.summary.tsv
    cat body.tsv >> cohort_candidate_cnvs.summary.tsv
    """
}




workflow cnvs {
    // 1. Validate required parameters
    if (!params.samples)           error "ERROR: Missing required parameter '--samples'."
    if (!params.cnv_bed)           error "ERROR: Missing required parameter '--cnv_bed'."
    if (!params.mappability_track) error "ERROR: Missing required parameter '--mappability_track'."
    if (!params.segdup_track)      error "ERROR: Missing required parameter '--segdup_track'."
    if (!params.ploidy_priors)     error "ERROR: Missing required parameter '--ploidy_priors'."
    if (!params.gatkbundle)        error "ERROR: Missing required parameter '--gatkbundle'."
    if (!params.annotsv_db) error "ERROR: Missing required parameter '--annotsv_db'."

    // 2. Validate files on disk
        // 2. Validate files on disk
    def samples_file    = file(params.samples, checkIfExists: true)
    def cnv_bed_file    = file(params.cnv_bed, checkIfExists: true)
    def map_file        = file(params.mappability_track, checkIfExists: true)
    def map_idx_file    = file("${params.mappability_track}.idx", checkIfExists: true) // add index
    def segdup_file     = file(params.segdup_track, checkIfExists: true)
    def segdup_idx_file = file("${params.segdup_track}.idx", checkIfExists: true) // add index
    def priors_file     = file(params.ploidy_priors, checkIfExists: true)
    def gatkbundle_dir  = file(params.gatkbundle, checkIfExists: true)
    def annotsv_db_dir = file(params.annotsv_db, checkIfExists: true)
    file("${gatkbundle_dir}/Homo_sapiens_assembly38.fasta", checkIfExists: true)
    file("${gatkbundle_dir}/Homo_sapiens_assembly38.dict", checkIfExists: true)

    // 3. Parse TSV and validate BAM + BAI files
    ch_rows = channel.fromPath(samples_file)
        .splitCsv(sep: '\t', header: true)
        .map { row ->
            if (!row.name || !row.bam) {
                error "ERROR: Every row in '${params.samples}' must contain 'name' and 'bam' columns."
            }
            def bam_file = file(row.bam, checkIfExists: true)
            def bai_file = file("${row.bam}.bai").exists() ? file("${row.bam}.bai") : file(row.bam.replaceAll(/\.bam$/, '.bai'))
            if (!bai_file.exists()) {
                error "ERROR: Missing BAM index (.bai) for sample '${row.name}' (${row.bam})."
            }
            return [ name: row.name, bam: bam_file, bai: bai_file, hpos: row.hpos ]
        }

    // Keep HPO terms channel ready for downstream clinical prioritization
    ch_hpos = ch_rows
        .map { row -> tuple(row.name, row.hpos) }
        .unique()
    
    // Parse sample sheet (name, bam, hpos, sex)
    ch_samples_meta = Channel
        .fromPath(params.samples, checkIfExists: true)
        .splitCsv(header: true, sep: '\t', strip: true)
        .filter { row -> row.name || row.bam }
        .map { row ->
            def sid = row.name?.toString()?.trim()
            if (!sid) error "ERROR: Missing 'name' column in ${params.samples}. Found headers: ${row.keySet()}"

            def bam_path = row.bam?.toString()?.trim()
            if (!bam_path) error "ERROR: Missing 'bam' path for sample '${sid}' in ${params.samples}."

            // Strip surrounding single/double quotes from hpos
            def hpo_str = row.hpos?.toString()?.replaceAll(/['"]/, '')?.trim() ?: ""

            def raw_sex = row.sex?.toString()?.trim()?.toUpperCase()
            def ped_sex = (raw_sex in ['1', 'M', 'MALE']) ? '1' :
                          (raw_sex in ['2', 'F', 'FEMALE']) ? '2' :
                          error("ERROR: Invalid or missing 'sex' ('${row.sex}') for sample '${sid}'. Use 1/M or 2/F.")

            tuple(sid, file(bam_path, checkIfExists: true), hpo_str, ped_sex)
        }

    // Split channels for downstream processes
    ch_input_bams = ch_samples_meta.map { sid, bam, hpos, sex -> tuple(sid, bam) }
    ch_hpos       = ch_samples_meta.map { sid, bam, hpos, sex -> tuple(sid, hpos) }
    ch_ped_lines  = ch_samples_meta.map { sid, bam, hpos, sex -> "FAM\t${sid}\t0\t0\t${sex}\t0" }


    
    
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

    // 9. Call CNVs across cohort
    ch_gcnv = germline_cnv_caller(
        ch_intervals.filtered,
        ch_intervals.annotated,
        ch_all_tsvs,
        ch_ploidy.calls
    )

    // 10. Generate final per-sample VCFs and denoised copy ratios
    ch_cnv_vcfs = postprocess_germline_cnv(
        ch_sample_indices,
        ch_gcnv.calls,
        ch_gcnv.model,
        ch_ploidy.calls,
        gatkbundle_dir
    )

    // 11. Filter out 0/0 reference blocks and low-quality calls
    ch_nonref_vcfs = filter_nonref_cnvs(
        ch_cnv_vcfs.map { sample_name, int_vcf, int_tbi, seg_vcf, seg_tbi, ratios ->
            tuple(sample_name, seg_vcf, seg_tbi)
        }
    )

    // 12. Collect all filtered per-sample VCFs for internal cohort frequency calculation
    ch_all_nonref_vcfs = ch_nonref_vcfs.map { sample_name, vcf -> vcf }.collect()

    // 13. Join with ch_hpos and annotate with AnnotSV
    ch_annotsv_in  = ch_nonref_vcfs.join(ch_hpos)
    ch_annotsv_out = run_annotsv(ch_annotsv_in, annotsv_db_dir)

    // 14. Append internal Cohort_AC, Cohort_AN, and Cohort_AF to each sample's AnnotSV table
    ch_final_tsv = merge_cohort_af(
        ch_annotsv_out,
        ch_all_nonref_vcfs
    )

    // 15. Generate cohort-wide prioritized candidate CNV summary table
    ch_all_cohort_tsvs = ch_final_tsv.map { sample_name, tsv -> tsv }.collect()
    summarize_cohort_candidates(ch_all_cohort_tsvs)





    


//     Once run_annotsv finishes, each ${sample_name}.annotsv.tsv contains both full (whole-CNV) and split (gene-by-gene) rows. Filter your final table on:
//      • Annotation_mode == "split": Gives per-gene impact and HPO similarity scores.
//      • ACMG_class: Keep 3 (VUS), 4 (Likely Pathogenic), and 5 (Pathogenic).
//      • B_gain_AF / B_loss_AF (and gnomAD_pLI / HI / TS): AnnotSV checks gnomAD SV, DGV, and 1000 Genomes automatically—filter < 0.01 (1%), 
            // while double-checking known neuromuscular recessive genes (e.g., SMN1, DMD, STRC) even if low-frequency carriers exist.
//  • Exomiser_gene_pheno_score: Ranks how closely the disrupted gene matches the patient's hpos input (scores > 0.5–0.7 highlight strong neuromuscular phenotype matches).
    
}
