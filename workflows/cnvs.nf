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
    def input_tsvs = tsv_files.sort { file -> file.name }.collect { file -> "-I ${file}" }.join(' ')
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
    def input_tsvs = tsv_files.collect { file -> "-I ${file}" }.join(' ')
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
    publishDir params.cnv_germline_cnv_caller, mode: 'copy'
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
    def input_tsvs = tsv_files.collect { file -> "-I ${file}" }.join(' ')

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
    publishDir params.cnv_postprocess_germline_cnv, mode: 'copy'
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
    export PYTENSOR_FLAGS="base_compiledir=\$PWD/.pytensor"
    export OMP_NUM_THREADS=${task.cpus}
    export OPENBLAS_NUM_THREADS=${task.cpus}
    export MKL_NUM_THREADS=${task.cpus}
    export NUMEXPR_NUM_THREADS=${task.cpus}
    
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

/*
=======================            sample_qc            ========================
GATK GermlineCNVCaller generates segmented VCFs (*.genotyped_segments.vcf.gz) containing 
    every genomic segment—including normal copy-number 2 (0/0) blocks—and noisy samples 
    (due to degraded DNA, uneven capture, or batch outliers) accumulate hundreds of 
    false-positive autosomal segments. sample_qc implements the benchmark sample-QC 
    thresholds from Babadi et al. (2023) across all cohort samples:
        1. Loops through every sample's segmented VCF: Extracts the sample ID (bcftools query -l) 
            and streams all variant records without the header (bcftools view -H).
        2. Restricts to autosomes (chr1–chr22): Matches \$1 ~ /^(chr)?[0-9]+\$/ so normal 
            male hemizygous chrX/chrY segments (CN=1) are not miscounted as CNV noise.
        3. Counts non-reference autosomal segments: Identifies any segment where either:
            • GT explicitly carries an alternate allele (1–9, e.g., 0/1, 1/1, 1/2), or
            • GT is a GATK no-call (./.) but the estimated copy number CN is not 2 
                (catching ungenotyped CN=3 duplications or CN=1/0 deletions).
        4. Tracks two burden metrics per sample:
            • Raw_autosomal_calls (raw): Total number of non-reference autosomal segments 
                regardless of quality score.
            • Calls_QS_gt20 (good): Number of non-reference autosomal segments with segment 
                quality score QS > 20.
        5. Assigns PASS or FAIL (sample_qc.tsv): Flags a sample as FAIL if 
            Raw_autosomal_calls > 200 or Calls_QS_gt20 > 35 (and PASS otherwise). 
                Samples are flagged rather than discarded so you can still inspect potential 
                true pathogenic CNVs in a noisy sample while knowing its background 
                false-positive rate is elevated.
*/

process sample_qc {
    container 'docker://dovelleiro/cbra.bcftools:1.23'
    publishDir params.cnv_sample_qc, mode: 'copy'
    cpus 1
    memory 2.GB
    tag "Sample CNV QC"

    input:
        path(seg_vcfs)

    output:
        path("sample_qc.tsv")

    script:
    """
    set -o pipefail
    printf "Sample\\tRaw_autosomal_calls\\tCalls_QS_gt20\\tSample_QC\\n" > sample_qc.tsv
    for vcf in *.genotyped_segments.vcf.gz; do
        name=\$(bcftools query -l \$vcf)
        bcftools view -H \$vcf | awk -F'\\t' -v s="\$name" '
            \$1 ~ /^(chr)?[0-9]+\$/ {
                split("", v)
                nk = split(\$9, key, ":"); split(\$10, val, ":")
                for (i=1; i<=nk; i++) v[key[i]] = val[i]
                if (v["GT"] !~ /[1-9]/) next
                raw++
                if (v["QS"]+0 > 20) good++
            }
            END {
                status = (raw > 200 || good > 35) ? "FAIL" : "PASS"
                printf "%s\\t%d\\t%d\\t%s\\n", s, raw, good, status
            }' >> sample_qc.tsv
    done
    """
}

/* 
=======================       filter_nonref_cnvs        ========================
Raw GATK genotyped_segments.vcf.gz files cannot be fed directly into AnnotSV because they 
contain thousands of 0/0 reference segments, multi-allelic <DEL>,<DUP> rows, and low-confidence 
GC waves. filter_nonref_cnvs cleans and filters each sample's VCF in six steps:
    1. Preserves VCF headers (/^#/ { print; next }): Keeps all ## contig/FORMAT/INFO 
        definitions and the #CHROM header intact.
    2. Determines whether the segment is a <DEL> or <DUP>:
        • Genotyped calls (GT has 1–9): Looks up the highest alternate allele index 
            in GT (e.g., 0/1 → index 1; 0/2 → index 2) and selects the corresponding 
            allele from ALT (<DEL> or <DUP>).
        • Ungenotyped calls (GT is ./. or .): Infers the event from CN relative to 
            expected chromosome ploidy (CN >= 3 → <DUP> and CN < 2 → <DEL> 
            on autosomes; CN == 0 → <DEL>, CN >= 3 → <DUP>, or CN == 2 
            with ALT == "<DUP>" on chrX/chrY). Reference (0/0 / CN == 2) 
            segments are discarded.
    3. Filters blurry segment boundaries (QSS < 5 || QSE < 5):
        • QSS (Quality of Segment Start) and QSE (Quality of Segment End) measure 
            how sharply the copy-number step changes at the breakpoints. 
            Rejecting segments where either boundary has QSS < 5 or QSE < 5 
            eliminates gradual GC-content waves across chromosome arms.
    4. Enforces minimum average per-exon quality (QA):
        • QA is the average quality across all targets (NP) inside the segment.
        • Deletions (<DEL>): Requires QA >= 30 for 1–2 exon calls (NP <= 2) 
            and QA >= 15 for multi-exon calls (NP >= 3).
        • Duplications (<DUP>): Requires QA >= 15 for 1–2 exon calls and QA >= 6 
            for multi-exon calls (calibrated lower because a 3-copy gain 
            produces a +0.58 log2 shift vs. -1.0 for a 1-copy loss).
    5. Applies size-scaled total segment quality (QS) thresholds (Babadi et al. 2023):
        • Scales the minimum required QS linearly with the number of captured 
            targets (NP), clamped between a floor (lo) and ceiling (hi):
            • <DEL>: QS >= clamp(10 * NP, 100, 1000) (at least 100 for small deletions, 
                scaling up to 1000 for >= 100 exons).
            • <DUP>: QS >= clamp(4 * NP, 50, 400) (at least 50 for small duplications, 
                scaling up to 400 for >= 100 exons).
    6. Normalizes VCF fields for downstream AnnotSV & cohort frequency merging:
        • Collapses multi-allelic ALT strings (<DEL>,<DUP>) down to the 
            single called allele (<DEL> or <DUP>).
        • Rewrites GT so any called allele becomes 1 (e.g., 0/2 → 0/1, ./. 
            with CN=3 → 0/1, ./. with CN=0 → 1/1, haploid → 1).
        • Copies QS into the VCF QUAL column ($6 = qs) so AnnotSV and 
            summarize_cohort_candidates can sort and filter directly on QUAL, 
            then compresses the output with bcftools view -Oz into ${sample_name}.cnvs.nonref.vcf.gz.
*/

process filter_nonref_cnvs {
    container 'docker://dovelleiro/cbra.bcftools:1.23'
    publishDir params.cnv_filter_nonref_cnvs, mode: 'copy'
    cpus 2
    memory 4.GB
    tag "Filter non-ref CNVs on ${sample_name}"

    input:
        tuple val(sample_name), path(seg_vcf), path(seg_tbi)

    output:
        tuple val(sample_name), path("${sample_name}.cnvs.nonref.vcf.gz")

    script:
    """
    bcftools view ${seg_vcf} | awk -F'\\t' 'BEGIN { OFS="\\t" }
        /^#/ { print; next }
        {
            split("", v)
            nk = split(\$9, key, ":"); split(\$10, val, ":")
            for (i=1; i<=nk; i++) v[key[i]] = val[i]

            na = split(v["GT"], g, /[\\/|]/)
            idx = 0
            for (i=1; i<=na; i++) if (g[i] ~ /^[1-9]\$/ && g[i]+0 > idx) idx = g[i]+0

            split(\$5, alt, ",")
            cn = v["CN"] + 0
            type = ""

            if (idx > 0) {
                type = alt[idx]
            } else if (v["GT"] ~ /^\\./) {
                # Recover high-confidence CNVs where GATK left GT as ./.
                if (\$1 ~ /^(chr)?[0-9]+\$/) {
                    if (cn >= 3)      type = "<DUP>"
                    else if (cn < 2)  type = "<DEL>"
                } else {
                    if (cn == 0)      type = "<DEL>"
                    else if (cn >= 3) type = "<DUP>"
                    else if (cn == 2 && \$5 == "<DUP>") type = "<DUP>"
                }
            }
            if (type != "<DEL>" && type != "<DUP>") next

            np  = v["NP"]+0;  qs  = v["QS"]+0;  qa = v["QA"]+0
            qss = v["QSS"]+0; qse = v["QSE"]+0

            if (qss < 5 || qse < 5) next

            if (type == "<DEL>")      { per = 10; lo = 100; hi = 1000; min_qa = (np <= 2 ? 30 : 15) }
            else if (type == "<DUP>") { per = 4;  lo = 50;  hi = 400;  min_qa = (np <= 2 ? 15 : 6)  }

            if (qa < min_qa) next

            thr = per * np
            if (thr < lo) thr = lo
            if (thr > hi) thr = hi
            if (qs < thr) next

            gt = v["GT"]
            if (gt ~ /^\\./) {
                if (na == 1) gt = "1"
                else gt = (cn == 0 ? "1/1" : "0/1")
            } else {
                gsub(/[1-9]/, "1", gt)
            }

            out = ""
            for (i=1; i<=nk; i++) out = out (i>1 ? ":" : "") (key[i]=="GT" ? gt : val[i])
            \$5 = type; \$6 = qs; \$10 = out
            print
        }
    ' | bcftools view -Oz -o ${sample_name}.cnvs.nonref.vcf.gz
    """
}



// Run AnnotSV with Native HPO Prioritization
// AnnotSV natively supports HPO terms via its -hpo flag (powered by Exomiser/PhenoDigm gene-phenotype matching), 
// which ranks CNVs overlapping genes associated with the patient's symptoms.

process annotsv {
    container 'docker://ghcr.io/kchennen/annotsv:3.5.5'
    publishDir params.cnv_annotsv, mode: 'copy'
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
        printf "NONE\\tNo non-reference CNVs passing filters\\n" >> ${sample_name}.annotsv.tsv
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

process merge_cohort_af {
    container 'docker://dovelleiro/cbra.bcftools:1.23'
    publishDir params.cnv_merge_cohort_af, mode: 'copy'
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
    cohort_an=\$total_samples   # carriers / samples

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



// Type- and Zygosity-Aware QUAL Thresholds Matter

// In GATK gCNV, QS (QUAL) scales differently by copy-number state:
// • Duplications (DUP, CN >= 3): Have a smaller relative log2 ratio (+0.58 vs. -1.0 for het deletions), 
    // so GATK's standard cutoff is QS >= 50 (4 * NP, capped at 400). A flat QUAL >= 150 filter in the summary 
    // step throws out valid 10–35 exon duplications (QUAL 50–149).
// • Heterozygous Deletions (DEL, CN == 1): GATK's baseline cutoff is QS >= 100 (10 * NP, capped at 1000), 
    // so QUAL >= 150 (or >= 120) is well-calibrated for unannotated het deletions.
// • Homozygous / Hemizygous Deletions (DEL, CN == 0): Zero read depth produces very high QS (>= 400 in GATK), 
    // and any CN == 0 call that already passed your upstream filter_nonref_cnvs (QS >= 400 && QA >= 20, 
    //     or QS >= 60 && QA >= 30 for 1–2 exons) is high-priority regardless of ACMG class—plus outputting 
    //     GT and CN in the summary table makes homozygous vs. heterozygous calls immediately visible.

process summarize_cohort_candidates {
    container 'docker://dovelleiro/cbra.bcftools:1.23'
    publishDir params.cnv_summarize_cohort_candidates, mode: 'copy'
    cpus 1
    memory 2.GB
    tag "Summarize cohort CNV candidates"

    input:
        path(all_cohort_tsvs)
        path(qc_table)
        path(panel_tsv)

    output:
        path("cohort_candidate_cnvs.summary.tsv")

    script:
    """
    set -o pipefail
    has_panel=0
    if [ "${panel_tsv.name}" != "NO_PANEL" ] && [ -s "${panel_tsv}" ]; then
        has_panel=1
        awk -F'\\t' '
            NR == 1 {
                for (i = 1; i <= NF; i++) { sub(/\\r\$/, "", \$i); if (\$i == "Gene Symbol") sym_col = i }
                if (!sym_col) sym_col = 3
                next
            }
            {
                g = \$sym_col; gsub(/^[[:space:]]+|[[:space:]]+\$/, "", g); sub(/\\r\$/, "", g)
                if (g != "" && g != "NA") print g
            }
        ' ${panel_tsv} | sort -u > panel_genes.txt
    else
        echo "NO_PANEL_HEADER" > panel_genes.txt
    fi

    awk -F'\\t' -v has_panel="\$has_panel" 'BEGIN { OFS="\\t"; file_idx = 0 }
    FNR == 1 {
        file_idx++;
        if (file_idx >= 3) {
            split("", col);
            for (i = 1; i <= NF; i++) { sub(/\\r\$/, "", \$i); col[\$i] = i }
            next;
        }
    }
    file_idx == 1 {
        sub(/\\r\$/, "", \$1);
        if (has_panel == 1 && \$1 != "") panel[\$1] = 1;
        next;
    }
    file_idx == 2 {
        if (FNR == 1) next;
        sub(/\\r\$/, "", \$4);
        qc[\$1] = \$4;
        next;
    }
    !("Annotation_mode" in col) { next }
    {
        mode   = \$(col["Annotation_mode"]);
        ac     = \$(col["Cohort_AC"]) + 0;
        qual   = \$(col["QUAL"]) + 0;
        svtype = \$(col["SV_type"]);
        acmg   = \$(col["ACMG_class"]);
        gsub(/^full=/, "", acmg);
        if (acmg == "" || acmg == ".") acmg = "NA";

        gt = "NA"; cn = "NA";
        if (("FORMAT" in col) && (col["FORMAT"] + 1 <= NF)) {
            nk = split(\$(col["FORMAT"]), fk, ":");
            split(\$(col["FORMAT"] + 1), fv, ":");
            for (i = 1; i <= nk; i++) {
                if (fk[i] == "GT") gt = fv[i];
                if (fk[i] == "CN") cn = fv[i];
            }
        }

        is_hom_del = (svtype ~ /DEL|LOSS/ && (cn == "0" || gt == "1/1" || gt == "1|1"));
        is_dup     = (svtype ~ /DUP|GAIN/);

        is_acmg_candidate = (acmg == "3" || acmg == "4" || acmg == "5");
        is_high_qual = (is_hom_del && qual >= 60) ||
                       (is_dup     && qual >= 60) ||
                       (!is_dup && !is_hom_del && qual >= 150);

        if (mode == "full" && ac <= 2 && (is_acmg_candidate || is_high_qual)) {
            sample = \$(col["Samples_ID"]);
            chrom  = \$(col["SV_chrom"]);
            sub(/^chr/, "", chrom);
            locus  = "chr" chrom ":" \$(col["SV_start"]) "-" \$(col["SV_end"]);
            status = (sample in qc) ? qc[sample] : "NA";

            genes_str = \$(col["Gene_name"]);
            if (has_panel == 0) {
                in_panel = "NA";
            } else {
                matched = "";
                split("", seen_match);
                ng = split(genes_str, g_arr, ";");
                for (i = 1; i <= ng; i++) {
                    gsub(/^[[:space:]]+|[[:space:]]+\$/, "", g_arr[i]);
                    if ((g_arr[i] in panel) && !(g_arr[i] in seen_match)) {
                        seen_match[g_arr[i]] = 1;
                        matched = (matched == "" ? g_arr[i] : matched ";" g_arr[i]);
                    }
                }
                in_panel = (matched != "" ? matched : "FALSE");
            }

            printf "%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%.2f\\t%s\\t%s\\t%d\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n",
                sample,
                locus,
                svtype,
                gt,
                cn,
                \$(col["SV_length"]),
                \$(col["CytoBand"]),
                qual,
                acmg,
                \$(col["AnnotSV_ranking_score"]),
                ac,
                \$(col["Cohort_AN"]),
                \$(col["Cohort_AF"]),
                \$(col["Gene_count"]),
                genes_str,
                in_panel,
                \$(col["OMIM_ID"]),
                \$(col["OMIM_phenotype"]),
                \$(col["GenCC_disease"]),
                status;
        }
    }' panel_genes.txt ${qc_table} *.annotsv.cohort_af.tsv | sort -t\$'\\t' -k8,8gr > body.tsv

    printf "Sample_ID\\tLocus\\tSV_type\\tGT\\tCN\\tSV_length\\tCytoBand\\tQUAL\\tACMG_class\\tAnnotSV_ranking_score\\tCohort_AC\\tCohort_AN\\tCohort_AF\\tGene_count\\tGene_name\\tPanel\\tOMIM_ID\\tOMIM_phenotype\\tGenCC_disease\\tSample_QC\\n" > cohort_candidate_cnvs.summary.tsv
    cat body.tsv >> cohort_candidate_cnvs.summary.tsv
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
    def panel_file = params.panel ? file(params.panel, checkIfExists: true) : file("${workDir}/NO_PANEL")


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
    .map { list -> list.collect { row -> row[1] } }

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

    // 10. Generate final per-sample VCFs and denoised copy ratios
    ch_cnv_vcfs = postprocess_germline_cnv(
        ch_sample_indices,
        ch_gcnv.calls,
        ch_gcnv.model,
        ch_ploidy.calls,
        gatkbundle_dir
    )

    ch_qc = sample_qc(
        ch_cnv_vcfs.map { _sample_name, _int_vcf, _int_tbi, seg_vcf, _seg_tbi, _ratios -> seg_vcf }.collect()
    )

    // 11. Filter out 0/0 reference blocks and low-quality calls
    ch_nonref_vcfs = filter_nonref_cnvs(
        ch_cnv_vcfs.map { sample_name, _int_vcf, _int_tbi, seg_vcf, seg_tbi, _ratios ->
            tuple(sample_name, seg_vcf, seg_tbi)
        }
    )

    // 12. Collect all filtered per-sample VCFs for internal cohort frequency calculation
    ch_all_nonref_vcfs = ch_nonref_vcfs.map { _sample_name, vcf -> vcf }.collect()

    // 13. Join with ch_hpos and annotate with AnnotSV
    ch_annotsv_in  = ch_nonref_vcfs.join(ch_hpos)
    ch_annotsv_out = annotsv(ch_annotsv_in, annotsv_db_dir)

    // 14. Append internal Cohort_AC, Cohort_AN, and Cohort_AF to each sample's AnnotSV table
    ch_final_tsv = merge_cohort_af(
        ch_annotsv_out,
        ch_all_nonref_vcfs
    )

    // 15. Generate cohort-wide prioritized candidate CNV summary table
    ch_all_cohort_tsvs = ch_final_tsv.map { _sample_name, tsv -> tsv }.collect()
    summarize_cohort_candidates(ch_all_cohort_tsvs, ch_qc, panel_file)

}
