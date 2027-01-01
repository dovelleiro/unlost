

########    Why a real duplication looks flat in IGV

#1. Auto-scaling. IGV scales the coverage track to the maximum in the visible window. 
    # If there is a high-coverage exon nearby (or a repeat, or a paralog), the y-axis is 
    # set by that peak, and a 1.3–1.5× gain over 2–10 exons becomes a few pixels, visually 
    # indistinguishable from the neighbouring samples. This is the most common reason a 
    # real DUP "looks the same."

#2. Log vs linear and normalization. IGV's coverage track is linear raw depth. 
    # A heterozygous duplication (CN=3) is a 1.5× increase, not 2×. On a track 
    # spanning 0–200×, 150× vs 100× is a 25% pixel difference. 
    # On a track spanning 0–400× because of one high exon, it's 12%. 
    # You will not see it by eye.

#3. BAM-level vs model-level. gCNV calls are based on the denoised copy ratio, which removes 
    # GC/capture bias per interval. The raw depth in IGV includes that bias. A region with 
    # a duplication can have raw depth only slightly above the cohort median (because the 
    # interval's expected coverage is already high), while the denoised ratio is clearly 
    # +0.5 (log2). IGV shows raw; the call is denoised. They are not the same number.

#4. Read-length and mapping. Duplications in segmental duplications or paralogous regions 
    # (e.g., SMN1/SMN2, STRC, PMS2) often have multi-mapping reads that get assigned ambiguously. 
        # The raw depth at the locus looks "normal" because the extra copies' reads map elsewhere 
        # or are filtered as low-MAPQ. gCNV's mappability and segdup annotations correct for this; 
        # IGV's raw view does not.

##########################################################################################
#           Check 1 — Raw depth ratio vs. cohort (the ground-truth check)
##########################################################################################
    # What it answers: Is the raw read depth in the query sample actually different from 
    # the other samples at the exact segment coordinates?
    # Then compute the ratio: query_mean / median(other_means).
    # Expected for a real call:
        # Called state	Real call: raw ratio vs. cohort
        # Het deletion (CN=1)	≤ 0.80 (theoretical 0.5, but WES noise and normal-cell contamination push it to 0.6–0.8)
        # Hom deletion (CN=0)	≤ 0.30 (near-zero, only background/mis-mapping)
        # Duplication (CN=3)	≥ 1.20 (theoretical 1.5, real 1.25–1.5)
        # Duplication (CN≥4)	≥ 1.50
        
# For a segment chr1:100000-105000 in SAMPLE
bam1=/mnt/data8Ta/cbra_exomes_2026.2/output/bams/NMD28_bqsr.bam
bam2=/mnt/data8Ta/cbra_exomes_2026.2/output/bams/NMD29_bqsr.bam
bam3=/mnt/data8Ta/cbra_exomes_2026.2/output/bams/NMD30_bqsr.bam
bam4=/mnt/data8Ta/cbra_exomes_2026.2/output/bams/NMD31_bqsr.bam
bam5=/mnt/data8Ta/cbra_exomes_2026.2/output/bams/NMD35_bqsr.bam

interval=chr6:132538040-132589936

for bam in "$bam1" "$bam2" "$bam3" "$bam4" "$bam5"; do
    name=$(basename "$bam")
    printf "%s\t" "$name"
    samtools depth -a -r "$interval" "$bam" 2> >(grep -v "The index file is older than the data file" >&2) | \
    awk '{s+=$3; n++} END{if (n>0) printf "%.1f\n", s/n; else print "0.0"}'
done

##########################################################################################
#        Check 2 — Denoised copy ratio (what the model actually called on)
##########################################################################################
# (in 07.postprocess_germline_cnv)
# The TSV columns are typically CONTIG START END LOG2_COPY_RATIO (or COPY_RATIO, check the header once with head -1).
    # Expected for a real call:
    # Called state	Denoised log2 ratio	Linear copy ratio
    # Het deletion (CN=1)	−1.0 to −0.6	0.5–0.66
    # Hom deletion (CN=0)	≤ −1.5 (often −2 to −3, floored)	≤ 0.35
    # Duplication (CN=3)	+0.3 to +0.6	1.23–1.5
    # Duplication (CN≥4)	+0.8 to +1.2	1.74–2.3

# Key comparison: if denoised ratio says −0.8 but Check 1 raw ratio says 1.0, the model is inventing
 # the deletion from a biased baseline → false call. If denoised says −0.8 and raw says 0.7, 
 # the call is real and IGV's auto-scale hid it. Same logic for DUP: denoised +0.5 with raw 1.3 = real; 
 # denoised +0.5 with raw 1.0 = false.
# Caveat: the denoised ratio is per-interval; average it over the segment's intervals 
# (as in Check 1) before comparing to the raw ratio.

awk -F'\t' '$1=="chr1" && $2>=100000 && $3<=105000' SAMPLE.denoised_copy_ratios.tsv

##########################################################################################
#           Check 3 — Per-segment quality scores (QS / QA / QSS / QSE / NP)
##########################################################################################
# What it answers: Is the call strong, borderline, or noise that barely passed your filter?
#Expected for a call that passed your filter_nonref_cnvs:
#Your filter requires, for NP ≥ 3:
    # QSS ≥ 5 and QSE ≥ 5 (sharp breakpoints at both ends)
    # DEL (CN=1): QS ≥ min(1000, max(100, 10×NP)) and QA ≥ 15
    # DUP (CN≥3): QS ≥ min(400, max(50, 4×NP)) and QA ≥ 12
    # HOMDEL (CN=0): QS ≥ min(1000, max(100, 10×NP)) and QA ≥ 15 (note: CN=0 uses the DEL branch in your awk)
#For NP ≤ 2:
    # DEL (CN≤1): QS ≥ 100 and QA ≥ 30
    # DUP: QS ≥ 50 and QA ≥ 25

# Interpretation:
# QS position	Meaning
# QS well above threshold (e.g., DUP QS 150 for NP=5 → thr 50)	Strong call, trust it if Check 1/2 agree
# QS near threshold (DUP QS 55 for NP=5)	Borderline — real but weak; needs split-read/orthogonal confirmation
# QA < 10 even if QS is high	Red flag — high QS may be inflated by many low-quality exons; 
    # the call is driven by exon count, not per-exon signal
# QSS or QSE < 5	Gradual boundary — likely GC-bias wave, not a real breakpoint. 
    # Your filter should already drop these; if one slipped through, the filter is not doing its job.

#For DUP specifically: duplications have a smaller log2 ratio (+0.58 vs −1.0 for het del), 
    # so QS is systematically lower for the same NP. A DUP with QS 50–80 and NP 3–8 is 
    # expected to be borderline — it's not necessarily false, but it needs orthogonal support (Check 4).


bcftools query -f '%CHROM\t%POS\t%END\t%ALT\t[%GT\t%CN\t%NP\t%QS\t%QA\t%QSS\t%QSE]\n' \
    ${SAMPLE%.bam}.genotyped_segments.vcf.gz \
    | awk -F'\t' '$1=="'"$SEG_CHR"'" && $2<='"$SEG_END"'" && $3>='"$SEG_START"'"'


##########################################################################################
#    Check 4 — Orthogonal evidence: split reads, read pairs, and annotation context
##########################################################################################
# What it answers: Does an independent signal (not read depth) confirm the CNV? 
# This is the tie-breaker when Checks 1–3 are ambiguous, and it is required for calls in segdups, 
# low-mappability, or paralogous regions where raw depth is unreliable.

# 4a — Split-read / discordant read-pair support (Manta/Lumpy, or quick samtools check).

#For a quick check without a caller:
# Look for soft-clipped reads at the two breakpoints
samtools view ${SAMPLE%.bam}.bam ${SEG_CHR}:${SEG_START}-${SEG_START}+200 \
    | awk '{if (length($10) > 0 && $6 ~ /S/) print}' | wc -l
samtools view ${SAMPLE%.bam}.bam ${SEG_CHR}:${SEG_END}-200-${SEG_END} \
    | awk '{if (length($10) > 0 && $6 ~ /S/) print}' | wc -l

#Expected: a real deletion or duplication has clustered soft-clipped reads (≥5–10) at both breakpoints. 
    # Zero split reads at both ends → the call is depth-only and may be a bias artifact.
#For a proper answer, run Manta or Lumpy on the BAM and check whether the segment's 
    # breakpoints appear in the SV callset. A DUP that is real at CN=3 will usually have 
    # supporting read pairs (discordant orientation) and/or split reads; a baseline-bias DUP will have none.

# 4b — Annotation context (why this locus might be a false positive).

# Cross-check the segment against the tracks the model used:
# Overlap with segdups
bedtools intersect -a <(echo -e "${SEG_CHR}\t${SEG_START}\t${SEG_END}") \
    -b ${SEGDUP_TRACK} | wc -l

# Overlap with low-mappability regions
bedtools intersect -a <(echo -e "${SEG_CHR}\t${SEG_START}\t${SEG_END}") \
    -b ${MAPPABILITY_TRACK} | wc -l

#Interpretation:
#Overlap	
    # Segdup	->DUP calls here are suspicious by default — paralogous sequence inflates depth. 
            # Require split-read support (4a) before trusting. 
            # DEL calls here are also unreliable (mapping ambiguity).
    # Low mappability	-> Raw depth is unreliable; the model's correction is doing the work. 
            # Check 1/2 may disagree with the truth. Trust QS/QA less; rely on 4a.
    # Neither ->	Raw depth is reliable; Checks 1 and 2 should agree. 
            # Disagreement means baseline bias (false call).

# 4 c — Gene/region dosage sensitivity (for clinical triage, not validation).

# For the candidate that survives 1–4a, check whether the overlapped gene is haploinsufficient 
# (for DEL) or triplosensitive (for DUP) — e.g., ClinGen dosage map, gnomAD pLI, DECIPHER. 
# This doesn't validate the call, but it tells you whether the call matters and therefore 
# whether it's worth the split-read effort. A DUP over a gene with no dosage sensitivity and 
# no split-read support is almost certainly noise; a DEL over a HI gene with QS 100 and 
# raw ratio 0.7 deserves confirmation even if QS is borderline.



#=========================================================================================
#           SUMMARY TABLE: REAL vs FALSE CNV CALLS (GATK gCNV, WES cohort)
#=========================================================================================

# Check                                         | Real het DEL (CN=1)      | Real hom DEL (CN=0)      | Real DUP (CN=3)          | False call (either)
# ----------------------------------------------|--------------------------|--------------------------|--------------------------|--------------------------
# 1. Raw depth ratio vs cohort median           | 0.50 - 0.80              | <= 0.30                  | 1.20 - 1.50              | 0.85 - 1.15
# 2. Denoised log2 copy ratio                   | -1.0 to -0.6             | <= -1.5                  | +0.3 to +0.6             | -0.8 (DEL) or +0.5 (DUP)
                                              # |                          |                          |                          |   WITH raw ratio ~1.0
# 3. QS (total segment quality)                 | >= 10*NP, cap 1000       | >= 10*NP, cap 1000       | >= 4*NP, cap 400         | near threshold or
                                              # |                          |                          |                          |   QA < 10
# 3. QA (per-exon mean quality)                 | >= 15                    | >= 15                    | >= 12                    | < 10
# 3. QSS / QSE (breakpoint sharpness)           | >= 5 both ends           | >= 5 both ends           | >= 5 both ends           | < 5 either end
# 4a. Split reads at breakpoints                | >= 5-10 both ends        | >= 5-10 both ends        | >= 5-10 both ends        | 0 at both ends
# 4b. Segdup / low-mappability overlap          | unreliable -> need 4a    | unreliable -> need 4a    | unreliable -> need 4a    | often overlaps segdup

# NP = number of exons/intervals in the segment.
# QS thresholds for NP <= 2 (small CNVs): DEL QS >= 100, QA >= 30; DUP QS >= 50, QA >= 25.


# DECISION RULE
# -------------
# - Checks 1 + 2 agree AND 3 comfortably above threshold
    # -> REAL call. Trust it; IGV auto-scale was hiding it.

# - Checks 1 + 2 disagree (raw ~1.0, denoised deviates)
    # -> FALSE call from biased cohort baseline.
       # Fix: cohort homogeneity (split by batch or CASE mode) + raw-concordance gate.

# - Checks 1 + 2 agree BUT 3 is borderline
    # -> REAL but weak. Require 4a (split reads) before reporting.

# - 4b says segdup or low-mappability
    # -> Depth-based checks unreliable. 4a is MANDATORY regardless of QS.


# MOST INFORMATIVE CHECK
# ----------------------
# Check 1 vs Check 2 agreement:
  # Real call  = raw depth AND denoised ratio move in the SAME direction.
  # False call = model (denoised) moves, raw depth stays flat (~1.0).


#================================================================================
#                       REFERENCES (by check)
#================================================================================

# CHECK 1 - Raw depth ratio vs cohort
# -----------------------------------
# - GATK GermlineCNVCaller documentation (coverage model learned from cohort;
  # same capture kit required for WES):
  # https://gatk.broadinstitute.org/hc/en-us/articles/360037224451-GermlineCNVCaller
# - GATK CNV tutorial (bias factor modeling; FilterIntervals segdup/mappability):
  # https://gatk.broadinstitute.org/hc/en-us/articles/360035531152--How-to-Use-the-GATK-for-CNV-Calling
# - Babadi et al., Nat Genet 2023 (orthogonal validation with microarray/genome
  # sequencing; 95% recall at >2 exons):
  # https://www.nature.com/articles/s41588-023-01392-0

#  CHECK 2 - Denoised copy ratio
# -----------------------------
# - GATK GermlineCNVCaller documentation (denoising model; systematic bias and
  # CNV modeled simultaneously):
  # https://gatk.broadinstitute.org/hc/en-us/articles/360037224451-GermlineCNVCaller
# - Babadi et al., bioRxiv preprint (denoised copy ratio; QS as highest PPV
  # filter):
  # https://www.biorxiv.org/content/10.1101/2021.06.23.449571v1

# CHECK 3 - QS / QA / QSS / QSE / NP
# ----------------------------------
# - Babadi et al., bioRxiv preprint (definitions of QA, QS, QSS, QSE;
  # size-scaled QS thresholds; sample QC thresholds <=200 autosomal calls and
  # <=35 with QS>20):
  # https://www.biorxiv.org/content/10.1101/2021.06.23.449571v1
# - Babadi et al., Nat Genet 2023 (QS thresholds; precision ~22% raw vs ~96% at
  # QS>1000; sample QC):
  # https://www.nature.com/articles/s41588-023-01392-0
# - GATK CNV tutorial (parameter effects: --interval-psi-scale,
  # --cnv-coherence-length; QS as primary filter):
  # https://gatk.broadinstitute.org/hc/en-us/articles/360035531152--How-to-Use-the-GATK-for-CNV-Calling

# CHECK 4 - Split reads, read pairs, annotation context
# ------------------------------------------------------
# - GATK GermlineCNVCaller documentation (same capture kit requirement;
  # FilterIntervals drops segdup/low-mappability intervals, which removes many
  # disease-relevant CNVs):
  # https://gatk.broadinstitute.org/hc/en-us/articles/360037224451-GermlineCNVCaller
# - GATK CNV tutorial (FilterIntervals segdup/mappability caveat):
  # https://gatk.broadinstitute.org/hc/en-us/articles/360035531152--How-to-Use-the-GATK-for-CNV-Calling
# - Babadi et al., Nat Genet 2023 (orthogonal validation against matched genome
  # sequencing and microarray):
  # https://www.nature.com/articles/s41588-023-01392-0
# - Babadi et al., bioRxiv preprint (high-quality call definition; batch artifact
  # logic: calls in >50% samples with QS<=5 are low quality):
  # https://www.biorxiv.org/content/10.1101/2021.06.23.449571v1
# - ClinGen Dosage Sensitivity Map (HI/TS scoring for Check 4c clinical
  # prioritization):
  # https://dosage.clinicalgenome.org/

# CAVEAT ON LITERATURE
# --------------------
# QS thresholds in this table come from Babadi et al.'s association-level
# filtering recommendations, tuned for large cohorts (UK Biobank, 197,306
# individuals). For a 50-sample clinical cohort these are a reasonable starting
# point but may be conservative; the paper itself describes GATK-gCNV as "a
# tunable approach". The raw-depth concordance check (Check 1 vs Check 2) is the
# safeguard that catches calls passing QS thresholds but not supported by raw
# data.














