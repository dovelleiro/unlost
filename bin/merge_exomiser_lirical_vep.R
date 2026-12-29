#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 7) {
    stop(
        "Usage: merge_results.R <sample_name> <phenix_variants> <hiphive_variants> <phenix_genes> <hiphive_genes> <lirical_tsv> <vep_txt>",
        call. = FALSE
    )
}

sample_name      <- args[1]
phenix_variants  <- args[2]
hiphive_variants <- args[3]
phenix_genes     <- args[4]
hiphive_genes    <- args[5]
lirical_tsv      <- args[6]
vep_txt          <- args[7]

read_tsv <- function(f) {
    lines <- readLines(f, warn = FALSE)
    lines <- lines[!grepl("^(##|!)", lines)]
    if (length(lines) == 0) return(data.frame())
    df <- read.delim(text = paste(lines, collapse = "\n"), sep = "\t",
                     header = TRUE, check.names = FALSE, stringsAsFactors = FALSE, quote = "")
    colnames(df)[1] <- sub("^#", "", colnames(df)[1])
    return(df)
}

norm_chr <- function(x) ifelse(grepl("^chr", x), x, paste0("chr", x))

# ==========================================
# 1. MERGE EXOMISER GENES (PHENIX + HIPHIVE)
# ==========================================
g_phenix  <- read_tsv(phenix_genes)
g_hiphive <- read_tsv(hiphive_genes)

phenix_gene_cols <- g_phenix[, c("ID", "RANK", "P-VALUE", "EXOMISER_GENE_COMBINED_SCORE", "EXOMISER_GENE_PHENO_SCORE")]
colnames(phenix_gene_cols) <- c("ID", "PHENIX_RANK", "PHENIX_PVALUE", "PHENIX_COMBINED_SCORE", "PHENIX_PHENO_SCORE")

colnames(g_hiphive)[colnames(g_hiphive) == "RANK"]                        <- "HIPHIVE_RANK"
colnames(g_hiphive)[colnames(g_hiphive) == "P-VALUE"]                     <- "HIPHIVE_PVALUE"
colnames(g_hiphive)[colnames(g_hiphive) == "EXOMISER_GENE_COMBINED_SCORE"] <- "HIPHIVE_COMBINED_SCORE"
colnames(g_hiphive)[colnames(g_hiphive) == "EXOMISER_GENE_PHENO_SCORE"]    <- "HIPHIVE_PHENO_SCORE"

merged_genes <- merge(g_hiphive, phenix_gene_cols, by = "ID", all = TRUE)
merged_genes$BEST_EXOMISER_RANK <- pmin(merged_genes$HIPHIVE_RANK, merged_genes$PHENIX_RANK, na.rm = TRUE)
merged_genes <- merged_genes[order(merged_genes$BEST_EXOMISER_RANK, merged_genes$HIPHIVE_RANK), ]

write.table(merged_genes, paste0(sample_name, ".exomiser_merged_genes.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE, na = "")

# =============================================
# 2. MERGE EXOMISER VARIANTS (PHENIX + HIPHIVE)
# =============================================
v_phenix  <- read_tsv(phenix_variants)
v_hiphive <- read_tsv(hiphive_variants)

phenix_var_cols <- v_phenix[, c("ID", "VCF_ID", "CONTIG", "START", "REF", "ALT",
                                "RANK", "P-VALUE", "EXOMISER_GENE_COMBINED_SCORE", "EXOMISER_GENE_PHENO_SCORE")]
colnames(phenix_var_cols) <- c("ID", "VCF_ID", "CONTIG", "START", "REF", "ALT",
                               "PHENIX_RANK", "PHENIX_PVALUE", "PHENIX_COMBINED_SCORE", "PHENIX_PHENO_SCORE")

colnames(v_hiphive)[colnames(v_hiphive) == "RANK"]                        <- "HIPHIVE_RANK"
colnames(v_hiphive)[colnames(v_hiphive) == "P-VALUE"]                     <- "HIPHIVE_PVALUE"
colnames(v_hiphive)[colnames(v_hiphive) == "EXOMISER_GENE_COMBINED_SCORE"] <- "HIPHIVE_COMBINED_SCORE"
colnames(v_hiphive)[colnames(v_hiphive) == "EXOMISER_GENE_PHENO_SCORE"]    <- "HIPHIVE_PHENO_SCORE"

merged_variants <- merge(v_hiphive, phenix_var_cols,
                         by = c("ID", "VCF_ID", "CONTIG", "START", "REF", "ALT"), all = TRUE)
merged_variants$BEST_EXOMISER_RANK <- pmin(merged_variants$HIPHIVE_RANK, merged_variants$PHENIX_RANK, na.rm = TRUE)
merged_variants <- merged_variants[order(merged_variants$BEST_EXOMISER_RANK, merged_variants$HIPHIVE_RANK), ]

write.table(merged_variants, paste0(sample_name, ".exomiser_merged_variants.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE, na = "")

# =============================================
# 3. PREPARE VEP TABLE & JOIN EXOMISER VARIANTS
# =============================================
vep <- read_tsv(vep_txt)

# Strip sample prefix from FORMAT columns (e.g., "NMDR07:GT" -> "GT")
colnames(vep) <- sub("^[^:]+:(GT|AD|DP|GQ|PL|PGT|PID|PS)$", "\\1", colnames(vep))

vep$VAR_KEY <- paste(norm_chr(vep$CHROM), sub(".*:", "", vep$`CHROM:POS`), vep$REF, vep$ALT, sep = "_")
merged_variants$VAR_KEY <- paste(norm_chr(merged_variants$CONTIG), merged_variants$START, merged_variants$REF, merged_variants$ALT, sep = "_")

if (nrow(merged_variants) > 0) {
    spl <- split(merged_variants, merged_variants$VAR_KEY)
    exo_collapsed <- do.call(rbind, lapply(spl, function(sub_df) {
        sub_df <- sub_df[order(sub_df$BEST_EXOMISER_RANK, sub_df$HIPHIVE_RANK), ]
        top <- sub_df[1, , drop = FALSE]
        top$EXOMISER_MOI <- paste(unique(na.omit(sub_df$MOI)), collapse = ";")
        top$EXOMISER_ACMG_CLASSIFICATION <- paste(unique(na.omit(sub_df$EXOMISER_ACMG_CLASSIFICATION)), collapse = ";")
        top$EXOMISER_ACMG_EVIDENCE <- paste(unique(na.omit(sub_df$EXOMISER_ACMG_EVIDENCE)), collapse = ";")
        return(top)
    }))

    exo_cols <- c("VAR_KEY", "BEST_EXOMISER_RANK", "HIPHIVE_RANK", "PHENIX_RANK",
                  "EXOMISER_MOI", "EXOMISER_ACMG_CLASSIFICATION", "EXOMISER_ACMG_EVIDENCE",
                  "HIPHIVE_PVALUE", "PHENIX_PVALUE")
    master_df <- merge(vep, exo_collapsed[, exo_cols], by = "VAR_KEY", all.x = TRUE)
} else {
    master_df <- vep
}

# =============================================
# 4. PARSE & JOIN LIRICAL 2.4.2 VARIANTS
# =============================================
lir <- read_tsv(lirical_tsv)
if (nrow(lir) > 0 && "variants" %in% colnames(lir)) {
    lir_expanded_list <- lapply(seq_len(nrow(lir)), function(i) {
        v_str <- lir$variants[i]
        if (is.na(v_str) || v_str == "" || v_str == "n/a") return(NULL)
        v_items <- trimws(unlist(strsplit(v_str, ";")))
        v_items <- v_items[v_items != ""]
        if (length(v_items) == 0) return(NULL)

        coord_m <- regexec("^(chr)?([^:]+):([0-9]+)([ACGTN]+)>([ACGTN]+)", v_items)
        coords  <- regmatches(v_items, coord_m)

        path_m  <- regexec("pathogenicity:([0-9.eE+-]+)", v_items)
        paths   <- regmatches(v_items, path_m)

        valid_idx <- which(sapply(coords, length) == 6)
        if (length(valid_idx) == 0) return(NULL)

        keys     <- sapply(coords[valid_idx], function(x) paste(norm_chr(x[3]), x[4], x[5], x[6], sep = "_"))
        p_scores <- sapply(paths[valid_idx], function(x) if (length(x) >= 2) as.numeric(x[2]) else NA_real_)

        data.frame(
            VAR_KEY               = keys,
            LIRICAL_RANK          = as.numeric(lir$rank[i]),
            LIRICAL_POSTTESTPROB  = lir$posttestprob[i],
            LIRICAL_PATHOGENICITY = p_scores,
            stringsAsFactors      = FALSE
        )
    })

    lir_vars <- do.call(rbind, lir_expanded_list)
    if (!is.null(lir_vars) && nrow(lir_vars) > 0) {
        lir_vars <- lir_vars[order(lir_vars$LIRICAL_RANK, -lir_vars$LIRICAL_PATHOGENICITY), ]
        lir_dedup <- lir_vars[!duplicated(lir_vars$VAR_KEY), ]
        master_df <- merge(master_df, lir_dedup, by = "VAR_KEY", all.x = TRUE)
    }
}

# =============================================
# 5. SORT & ENFORCE EXACT COLUMN ORDER
# =============================================
target_cols <- c(
    "SYMBOL", "CHROM", "CHROM:POS", "REF", "ALT", "CHROM_POS_REF_ALT",
    "VARIANT_CLASS", "Consequence", "IMPACT", "STRAND", "rs_dbSNP",
    "HGVSc", "HGVSp", "Feature", "Gene", "MANE_SELECT", "EXON", "INTRON",
    "gnomADe_AF", "gnomADg_AF", "MAX_AF", "gnomAD4.1_joint_AC", "gnomAD4.1_joint_AF",
    "clinvar_clnsig", "clinvar_trait", "clinvar_id",
    "HIPHIVE_RANK", "PHENIX_RANK", "LIRICAL_RANK", "LIRICAL_POSTTESTPROB",
    "LIRICAL_PATHOGENICITY", "EXOMISER_MOI", "EXOMISER_ACMG_CLASSIFICATION",
    "EXOMISER_ACMG_EVIDENCE", "HIPHIVE_PVALUE", "PHENIX_PVALUE",
    "CADD_PHRED", "REVEL_score", "AlphaMissense_score", "AlphaMissense_rankscore",
    "REVEL_rankscore", "VEST4_rankscore", "MetaRNN_rankscore",
    "BayesDel_addAF_rankscore", "ClinPred_rankscore",
    "phyloP100way_vertebrate_rankscore", "phyloP470way_mammalian_rankscore",
    "phyloP17way_primate_rankscore", "SpliceAI_cutoff",
    "SpliceAI_pred_DP_AG", "SpliceAI_pred_DP_AL", "SpliceAI_pred_DP_DG", "SpliceAI_pred_DP_DL",
    "SpliceAI_pred_DS_AG", "SpliceAI_pred_DS_AL", "SpliceAI_pred_DS_DG", "SpliceAI_pred_DS_DL",
    "GT", "AD", "DP", "GQ", "PL", "PGT", "PID", "PS"
)

# Ensure every requested column exists (fills with NA if e.g. LIRICAL had 0 hits)
for (col in target_cols) {
    if (!col %in% colnames(master_df)) {
        master_df[[col]] <- NA
    }
}

# Sort rows by best rank across hiPHIVE, PhenIX, and LIRICAL
best_overall <- pmin(
    suppressWarnings(as.numeric(master_df$HIPHIVE_RANK)),
    suppressWarnings(as.numeric(master_df$PHENIX_RANK)),
    suppressWarnings(as.numeric(master_df$LIRICAL_RANK)),
    na.rm = TRUE
)
master_df <- master_df[order(best_overall, suppressWarnings(as.numeric(master_df$HIPHIVE_RANK)), na.last = TRUE), ]

# Keep strictly the requested columns in exact order
master_df <- master_df[, target_cols, drop = FALSE]

write.table(master_df, paste0(sample_name, ".master_annotated.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE, na = "")
