#!/usr/bin/env Rscript
library(openxlsx2)

args <- commandArgs(trailingOnly = TRUE)
var_tsv     <- if (length(args) >= 1) args[1] else "NMDR07.master_annotated.tsv"
output_xlsx <- if (length(args) >= 2) args[2] else sub("\\.tsv$", ".xlsx", var_tsv)
sample_id   <- sub("\\..*$", "", basename(var_tsv))

# 1. Read & type-cast Master Variants TSV
df_vars <- read.delim(var_tsv, sep = "\t", header = TRUE, check.names = FALSE,
                      stringsAsFactors = FALSE, quote = "", na.strings = c("", "NA", "."))

# Helper to extract the maximum numeric score from '&'-delimited dbNSFP multi-transcript strings
parse_max_ampersand <- function(x) {
    vapply(strsplit(as.character(x), "&", fixed = TRUE), function(vals) {
        nums <- suppressWarnings(as.numeric(vals))
        nums <- nums[!is.na(nums)]
        if (length(nums) == 0L) NA_real_ else max(nums)
    }, numeric(1L))
}

ampersand_cols <- c(
    "REVEL_score", "AlphaMissense_score",
    "AlphaMissense_rankscore", "REVEL_rankscore", "VEST4_rankscore",
    "MetaRNN_rankscore", "BayesDel_addAF_rankscore", "ClinPred_rankscore",
    "phyloP100way_vertebrate_rankscore", "phyloP470way_mammalian_rankscore",
    "phyloP17way_primate_rankscore"
)

plain_num_cols <- c(
    "gnomADe_AF", "gnomADg_AF", "MAX_AF", "gnomAD4.1_joint_AC", "gnomAD4.1_joint_AF",
    "HIPHIVE_RANK", "PHENIX_RANK", "LIRICAL_RANK", "LIRICAL_PATHOGENICITY",
    "HIPHIVE_PVALUE", "PHENIX_PVALUE", "CADD_PHRED",
    "SpliceAI_pred_DS_AG", "SpliceAI_pred_DS_AL",
    "SpliceAI_pred_DS_DG", "SpliceAI_pred_DS_DL", "DP", "GQ"
)

for (col in intersect(ampersand_cols, colnames(df_vars))) {
    df_vars[[col]] <- parse_max_ampersand(df_vars[[col]])
}

for (col in intersect(plain_num_cols, colnames(df_vars))) {
    df_vars[[col]] <- suppressWarnings(as.numeric(df_vars[[col]]))
}

# 2. Aggregate Gene-Level Summary directly from Master Variants
build_gene_summary <- function(df) {
    valid <- df[!is.na(df$SYMBOL) & df$SYMBOL != "", , drop = FALSE]
    if (nrow(valid) == 0) return(data.frame())

    spl <- split(valid, valid$SYMBOL)
    gene_rows <- lapply(spl, function(g) {
        s_min <- function(v) { m <- suppressWarnings(min(v, na.rm = TRUE)); if (is.infinite(m)) NA_real_ else m }
        s_max <- function(v) { m <- suppressWarnings(max(v, na.rm = TRUE)); if (is.infinite(m)) NA_real_ else m }
        paste_uniq <- function(x) {
            u <- unique(na.omit(x[x != ""]))
            if (length(u) == 0) NA_character_ else paste(u, collapse = "; ")
        }

        best_hip <- s_min(g$HIPHIVE_RANK)
        best_phe <- s_min(g$PHENIX_RANK)
        best_lir <- s_min(g$LIRICAL_RANK)
        best_all <- s_min(c(best_hip, best_phe, best_lir))

        var_desc <- ifelse(!is.na(g$HGVSc) & g$HGVSc != "", g$HGVSc, g$CHROM_POS_REF_ALT)
        var_desc <- paste0(var_desc, " [", g$GT, "]")

        data.frame(
            SYMBOL                       = g$SYMBOL[1],
            Gene                         = paste_uniq(g$Gene),
            BEST_OVERALL_RANK            = best_all,
            HIPHIVE_RANK                 = best_hip,
            PHENIX_RANK                  = best_phe,
            LIRICAL_RANK                 = best_lir,
            N_VARIANTS                   = nrow(g),
            GENOTYPES                    = paste_uniq(g$GT),
            EXOMISER_MOI                 = paste_uniq(g$EXOMISER_MOI),
            EXOMISER_ACMG_CLASSIFICATION = paste_uniq(g$EXOMISER_ACMG_CLASSIFICATION),
            clinvar_clnsig               = paste_uniq(g$clinvar_clnsig),
            clinvar_trait                = paste_uniq(g$clinvar_trait),
            HIPHIVE_PVALUE               = s_min(g$HIPHIVE_PVALUE),
            PHENIX_PVALUE                = s_min(g$PHENIX_PVALUE),
            LIRICAL_POSTTESTPROB         = paste_uniq(g$LIRICAL_POSTTESTPROB),
            MAX_REVEL                    = s_max(g$REVEL_score),
            MAX_AlphaMissense            = s_max(g$AlphaMissense_score),
            MAX_CADD_PHRED               = s_max(g$CADD_PHRED),
            Consequence                  = paste_uniq(g$Consequence),
            VARIANTS_SUMMARY             = paste(unique(var_desc), collapse = "; "),
            stringsAsFactors             = FALSE
        )
    })

    res <- do.call(rbind, gene_rows)
    res <- res[order(res$BEST_OVERALL_RANK, res$HIPHIVE_RANK, -res$N_VARIANTS, na.last = TRUE), ]
    rownames(res) <- NULL
    return(res)
}

df_genes <- build_gene_summary(df_vars)

top_prioritized <- df_vars[
    (!is.na(df_vars$HIPHIVE_RANK) & df_vars$HIPHIVE_RANK <= 20) |
    (!is.na(df_vars$PHENIX_RANK)  & df_vars$PHENIX_RANK  <= 20) |
    (!is.na(df_vars$LIRICAL_RANK) & df_vars$LIRICAL_RANK <= 20),
]

pathogenic_hits <- df_vars[
    grepl("PATHOGENIC", toupper(ifelse(is.na(df_vars$EXOMISER_ACMG_CLASSIFICATION), "", df_vars$EXOMISER_ACMG_CLASSIFICATION))) |
    grepl("PATHOGENIC", toupper(ifelse(is.na(df_vars$clinvar_clnsig), "", df_vars$clinvar_clnsig))),
]

# 3. Initialize workbook & global Liberation Sans 8 pt font
wb <- wb_workbook(creator = "CBRA Exome Pipeline")
wb$set_base_font(font_name = "Liberation Sans", font_size = 8)

hdr_colors <- list(
    core     = wb_color(hex = "FF1B365D"),
    freq     = wb_color(hex = "FF1E6B7B"),
    clinvar  = wb_color(hex = "FF6B2D5C"),
    prio     = wb_color(hex = "FF2B5B84"),
    insilico = wb_color(hex = "FF4A5568"),
    spliceai = wb_color(hex = "FF7C3F2C"),
    sample   = wb_color(hex = "FF2D3748")
)

wb$add_dxfs_style(name = "style_pathogenic", font_color = wb_color(hex = "FF9C0006"), bg_fill = wb_color(hex = "FFFFC7CE"), bold = TRUE)
wb$add_dxfs_style(name = "style_vus",        font_color = wb_color(hex = "FF9C6500"), bg_fill = wb_color(hex = "FFFFEB9C"))
wb$add_dxfs_style(name = "style_top_rank",   font_color = wb_color(hex = "FF006100"), bg_fill = wb_color(hex = "FFC6EFCE"), bold = TRUE)
wb$add_dxfs_style(name = "style_high_imp",   font_color = wb_color(hex = "FF833C0C"), bg_fill = wb_color(hex = "FFFCE4D6"), bold = TRUE)

get_col_letter <- function(idx) int2col(idx)

# --- 1. OVERVIEW DASHBOARD TAB ---
build_dashboard <- function(wb) {
    wb$add_worksheet(sheet = "Overview", grid_lines = FALSE)
    wb$set_col_widths(sheet = "Overview", cols = 1:5, widths = c(4, 28, 18, 45, 4))

    wb$merge_cells(sheet = "Overview", dims = "B2:D2")
    wb$add_data(
    sheet     = "Overview",
    x         = paste0("VARIANT PRIORITIZATION REPORT - ", sample_id),
    start_col = 2,
    start_row = 2
)
    wb$add_fill(sheet = "Overview", dims = "B2:D2", color = hdr_colors$core)
    wb$add_font(sheet = "Overview", dims = "B2:D2", name = "Liberation Sans", size = 12, bold = TRUE, color = wb_color("white"))
    wb$add_cell_style(sheet = "Overview", dims = "B2:D2", horizontal = "left", vertical = "center")
    wb$set_row_heights(sheet = "Overview", rows = 2, heights = 30)

    summary_tbl <- data.frame(
        Metric = c("Sample ID", "Report Date", "Total Filtered Variants", "Unique Genes Affected",
                   "Top 20 Prioritized Candidates", "ACMG / ClinVar Pathogenic Hits"),
        Value  = c(sample_id, format(Sys.Date(), "%Y-%m-%d"), nrow(df_vars), nrow(df_genes),
                   nrow(top_prioritized), nrow(pathogenic_hits)),
        Notes  = c("GRCh38 / hg38 Assembly", "VEP + Exomiser (hiPHIVE & PhenIX) + LIRICAL",
                   "See 'All_Variants' tab", "See 'Genes_Summary' tab",
                   "Rank <= 20 in hiPHIVE, PhenIX, or LIRICAL", "Pathogenic / Likely Pathogenic calls"),
        stringsAsFactors = FALSE
    )

    wb$add_data_table(sheet = "Overview", x = summary_tbl, start_col = 2, start_row = 4,
                      table_name = "tbl_overview", table_style = "TableStyleMedium2", with_filter = FALSE)
    wb$add_font(sheet = "Overview", dims = "B4:D10", name = "Liberation Sans", size = 8)
    wb$add_font(sheet = "Overview", dims = "B4:D4", name = "Liberation Sans", size = 8, bold = TRUE, color = wb_color("white"))
    wb$add_font(sheet = "Overview", dims = "B5:B10", name = "Liberation Sans", size = 8, bold = TRUE)
    wb$add_cell_style(sheet = "Overview", dims = "C5:C10", horizontal = "center")
    wb$set_row_heights(sheet = "Overview", rows = 4:10, heights = 20)
}

# --- 2. VARIANT SHEET BUILDER ---
build_variant_sheet <- function(wb, sheet_name, data, table_name) {
    wb$add_worksheet(sheet = sheet_name, grid_lines = TRUE)

    wb$add_data_table(sheet = sheet_name, x = data, start_row = 2, table_name = table_name,
                      table_style = "TableStyleLight9", with_filter = TRUE, na.strings = "")

    n_rows <- nrow(data)
    n_cols <- ncol(data)
    last_col <- get_col_letter(n_cols)

    wb$add_font(sheet = sheet_name, dims = paste0("A1:", last_col, max(3, n_rows + 2)), name = "Liberation Sans", size = 8)
    wb$freeze_pane(sheet = sheet_name, first_active_row = 3, first_active_col = 2)
    wb$set_row_heights(sheet = sheet_name, rows = c(1, 2), heights = c(19, 25))

    groups <- list(
        core = list(
            label = "LOCUS & TRANSCRIPT ANNOTATION",
            cols  = c("SYMBOL", "CHROM", "CHROM:POS", "REF", "ALT", "CHROM_POS_REF_ALT",
                      "VARIANT_CLASS", "Consequence", "IMPACT", "STRAND", "rs_dbSNP",
                      "HGVSc", "HGVSp", "Feature", "Gene", "MANE_SELECT", "EXON", "INTRON")
        ),
        freq = list(
            label = "POPULATION FREQUENCIES",
            cols  = c("gnomADe_AF", "gnomADg_AF", "MAX_AF", "gnomAD4.1_joint_AC", "gnomAD4.1_joint_AF")
        ),
        clinvar = list(
            label = "CLINVAR",
            cols  = c("clinvar_clnsig", "clinvar_trait", "clinvar_id")
        ),
        prio = list(
            label = "EXOMISER & LIRICAL RANKS",
            cols  = c("HIPHIVE_RANK", "PHENIX_RANK", "LIRICAL_RANK", "LIRICAL_POSTTESTPROB",
                      "LIRICAL_PATHOGENICITY", "EXOMISER_MOI", "EXOMISER_ACMG_CLASSIFICATION",
                      "EXOMISER_ACMG_EVIDENCE", "HIPHIVE_PVALUE", "PHENIX_PVALUE")
        ),
        insilico = list(
            label = "IN SILICO PREDICTORS",
            cols  = c("CADD_PHRED", "REVEL_score", "AlphaMissense_score", "AlphaMissense_rankscore",
                      "REVEL_rankscore", "VEST4_rankscore", "MetaRNN_rankscore",
                      "BayesDel_addAF_rankscore", "ClinPred_rankscore",
                      "phyloP100way_vertebrate_rankscore", "phyloP470way_mammalian_rankscore",
                      "phyloP17way_primate_rankscore")
        ),
        spliceai = list(
            label = "SPLICEAI",
            cols  = c("SpliceAI_cutoff", "SpliceAI_pred_DP_AG", "SpliceAI_pred_DP_AL",
                      "SpliceAI_pred_DP_DG", "SpliceAI_pred_DP_DL", "SpliceAI_pred_DS_AG",
                      "SpliceAI_pred_DS_AL", "SpliceAI_pred_DS_DG", "SpliceAI_pred_DS_DL")
        ),
        sample = list(
            label = "SAMPLE GENOTYPE",
            cols  = c("GT", "AD", "DP", "GQ", "PL", "PGT", "PID", "PS")
        )
    )

    for (grp_name in names(groups)) {
        cols_idx <- which(colnames(data) %in% groups[[grp_name]]$cols)
        if (length(cols_idx) > 0) {
            c_start <- get_col_letter(min(cols_idx))
            c_end   <- get_col_letter(max(cols_idx))
            super_rng <- paste0(c_start, "1:", c_end, "1")
            hdr_rng   <- paste0(c_start, "2:", c_end, "2")

            wb$merge_cells(sheet = sheet_name, dims = super_rng)
            wb$add_data(sheet = sheet_name, x = groups[[grp_name]]$label, start_col = min(cols_idx), start_row = 1)
            wb$add_fill(sheet = sheet_name, dims = paste0(super_rng, ",", hdr_rng), color = hdr_colors[[grp_name]])
            wb$add_font(sheet = sheet_name, dims = super_rng, name = "Liberation Sans", size = 7, bold = TRUE, color = wb_color(hex = "FFD9E1F2"))
            wb$add_font(sheet = sheet_name, dims = hdr_rng,   name = "Liberation Sans", size = 8, bold = TRUE, color = wb_color("white"))
            wb$add_cell_style(sheet = sheet_name, dims = paste0(super_rng, ",", hdr_rng), horizontal = "center", vertical = "center", wrap_text = TRUE)
        }
    }

    if (n_rows == 0) return(invisible(NULL))

    sym_col <- get_col_letter(which(colnames(data) == "SYMBOL"))
    wb$add_font(sheet = sheet_name, dims = paste0(sym_col, "3:", sym_col, n_rows + 2),
                name = "Liberation Sans", size = 8, bold = TRUE, color = wb_color(hex = "FF1B365D"))

        if ("clinvar_id" %in% colnames(data)) {
        cv_idx <- which(colnames(data) == "clinvar_id")
        for (r in seq_len(n_rows)) {
            val <- as.character(data$clinvar_id[r])
            if (!is.na(val) && grepl("^[0-9]+$", val)) {
                url <- paste0("https://www.ncbi.nlm.nih.gov/clinvar/variation/", val, "/")
                wb$add_formula(
                    sheet     = sheet_name,
                    x         = paste0('HYPERLINK("', url, '", "', val, '")'),
                    start_col = cv_idx,
                    start_row = r + 2
                )
                wb$add_font(
                    sheet     = sheet_name,
                    dims      = paste0(get_col_letter(cv_idx), r + 2),
                    name      = "Liberation Sans",
                    size      = 8,
                    color     = wb_color(hex = "FF0563C1"),
                    underline = "single"
                )
            }
        }
    }

    if ("rs_dbSNP" %in% colnames(data)) {
        rs_idx <- which(colnames(data) == "rs_dbSNP")
        for (r in seq_len(n_rows)) {
            val <- as.character(data$rs_dbSNP[r])
            if (!is.na(val) && grepl("^rs[0-9]+", val)) {
                first_rs <- sub("[;/,].*$", "", val)
                url <- paste0("https://www.ncbi.nlm.nih.gov/snp/", first_rs)
                wb$add_formula(
                    sheet     = sheet_name,
                    x         = paste0('HYPERLINK("', url, '", "', val, '")'),
                    start_col = rs_idx,
                    start_row = r + 2
                )
                wb$add_font(
                    sheet     = sheet_name,
                    dims      = paste0(get_col_letter(rs_idx), r + 2),
                    name      = "Liberation Sans",
                    size      = 8,
                    color     = wb_color(hex = "FF0563C1"),
                    underline = "single"
                )
            }
        }
    }

     if ("CHROM_POS_REF_ALT" %in% colnames(data)) {
        cpra_idx <- which(colnames(data) == "CHROM_POS_REF_ALT")
        for (r in seq_len(n_rows)) {
            val <- as.character(data$CHROM_POS_REF_ALT[r])
            if (!is.na(val) && grepl("^[^_]+_[0-9]+_[^_]+_[^_]+$", val)) {
                url_variant <- gsub("_", "-", val, fixed = TRUE)
                url <- paste0("https://franklin.genoox.com/clinical-db/variant/snp/", url_variant, "-hg38")
                wb$add_formula(
                    sheet     = sheet_name,
                    x         = paste0('HYPERLINK("', url, '", "', val, '")'),
                    start_col = cpra_idx,
                    start_row = r + 2
                )
                wb$add_font(
                    sheet     = sheet_name,
                    dims      = paste0(get_col_letter(cpra_idx), r + 2),
                    name      = "Liberation Sans",
                    size      = 8,
                    color     = wb_color(hex = "FF0563C1"),
                    underline = "single"
                )
            }
        }
    }

    for (af_c in intersect(c("gnomADe_AF", "gnomADg_AF", "MAX_AF", "gnomAD4.1_joint_AF"), colnames(data))) {
        cl <- get_col_letter(which(colnames(data) == af_c))
        wb$add_numfmt(sheet = sheet_name, dims = paste0(cl, "3:", cl, n_rows + 2), numfmt = "0.00000")
    }
    for (sc_c in intersect(c("HIPHIVE_PVALUE", "PHENIX_PVALUE", "REVEL_score", "AlphaMissense_score",
                             "AlphaMissense_rankscore", "REVEL_rankscore", "VEST4_rankscore",
                             "MetaRNN_rankscore", "BayesDel_addAF_rankscore", "ClinPred_rankscore",
                             "SpliceAI_pred_DS_AG", "SpliceAI_pred_DS_AL", "SpliceAI_pred_DS_DG", "SpliceAI_pred_DS_DL"), colnames(data))) {
        cl <- get_col_letter(which(colnames(data) == sc_c))
        wb$add_numfmt(sheet = sheet_name, dims = paste0(cl, "3:", cl, n_rows + 2), numfmt = "0.000")
    }

    for (r_c in intersect(c("HIPHIVE_RANK", "PHENIX_RANK", "LIRICAL_RANK"), colnames(data))) {
        cl <- get_col_letter(which(colnames(data) == r_c))
        wb$add_conditional_formatting(
            sheet = sheet_name,
            dims  = paste0(cl, "3:", cl, n_rows + 2),
            type  = "expression",
            rule  = paste0("AND(NOT(ISBLANK(", cl, "3)), ", cl, "3<=10)"),
            style = "style_top_rank"
        )
    }


    for (p_c in intersect(c("EXOMISER_ACMG_CLASSIFICATION", "clinvar_clnsig"), colnames(data))) {
        cl <- get_col_letter(which(colnames(data) == p_c))
        rng <- paste0(cl, "3:", cl, n_rows + 2)
        wb$add_conditional_formatting(sheet = sheet_name, dims = rng, type = "containsText", rule = "PATHOGENIC", style = "style_pathogenic")
        wb$add_conditional_formatting(sheet = sheet_name, dims = rng, type = "containsText", rule = "Pathogenic", style = "style_pathogenic")
        wb$add_conditional_formatting(sheet = sheet_name, dims = rng, type = "containsText", rule = "UNCERTAIN",  style = "style_vus")
        wb$add_conditional_formatting(sheet = sheet_name, dims = rng, type = "containsText", rule = "Uncertain",  style = "style_vus")
    }

    if ("IMPACT" %in% colnames(data)) {
        cl <- get_col_letter(which(colnames(data) == "IMPACT"))
        wb$add_conditional_formatting(sheet = sheet_name, dims = paste0(cl, "3:", cl, n_rows + 2), type = "containsText", rule = "HIGH", style = "style_high_imp")
    }

    missense_heat_cols <- c(
        "REVEL_score", "AlphaMissense_score",
        "AlphaMissense_rankscore", "REVEL_rankscore",
        "VEST4_rankscore", "MetaRNN_rankscore",
        "BayesDel_addAF_rankscore", "ClinPred_rankscore"
    )
    for (heat_c in intersect(missense_heat_cols, colnames(data))) {
        cl <- get_col_letter(which(colnames(data) == heat_c))
        wb$add_conditional_formatting(
            sheet = sheet_name,
            dims = paste0(cl, "3:", cl, n_rows + 2),
            type = "colorScale",
            rule = c(0, 0.5, 1),
            style = c("FFFFFFFF", "FFF8CBAD", "FFB22222")
        )
    }

    splice_heat_cols <- c(
        "SpliceAI_pred_DS_AG", "SpliceAI_pred_DS_AL",
        "SpliceAI_pred_DS_DG", "SpliceAI_pred_DS_DL"
    )
    for (sp_c in intersect(splice_heat_cols, colnames(data))) {
        cl <- get_col_letter(which(colnames(data) == sp_c))
        wb$add_conditional_formatting(
            sheet = sheet_name,
            dims = paste0(cl, "3:", cl, n_rows + 2),
            type = "colorScale",
            rule = c(0, 0.2, 0.5),
            style = c("FFFFFFFF", "FFF8CBAD", "FFB22222")
        )
    }

    wb$set_col_widths(sheet = sheet_name, cols = 1:n_cols, widths = "auto")
    for (cn in colnames(data)) {
        c_idx <- which(colnames(data) == cn)
        if (cn %in% c("PL", "clinvar_trait", "EXOMISER_ACMG_EVIDENCE")) {
            wb$set_col_widths(sheet = sheet_name, cols = c_idx, widths = 18)
        } else if (cn %in% c("HGVSc", "HGVSp", "Consequence", "CHROM_POS_REF_ALT")) {
            wb$set_col_widths(sheet = sheet_name, cols = c_idx, widths = 20)
        }
    }
}

# --- 3. GENE SUMMARY SHEET BUILDER ---
build_gene_sheet <- function(wb, sheet_name, data, table_name) {
    wb$add_worksheet(sheet = sheet_name, grid_lines = TRUE)
    wb$add_data_table(sheet = sheet_name, x = data, table_name = table_name,
                      table_style = "TableStyleLight9", with_filter = TRUE, na.strings = "")

    n_rows <- nrow(data)
    n_cols <- ncol(data)
    last_col <- get_col_letter(n_cols)

    wb$add_font(sheet = sheet_name, dims = paste0("A1:", last_col, max(2, n_rows + 1)), name = "Liberation Sans", size = 8)
    wb$freeze_pane(sheet = sheet_name, first_active_row = 2, first_active_col = 2)
    wb$set_row_heights(sheet = sheet_name, rows = 1, heights = 25)

    hdr_rng <- paste0("A1:", last_col, "1")
    wb$add_fill(sheet = sheet_name, dims = hdr_rng, color = hdr_colors$prio)
    wb$add_font(sheet = sheet_name, dims = hdr_rng, name = "Liberation Sans", size = 8, bold = TRUE, color = wb_color("white"))
    wb$add_cell_style(sheet = sheet_name, dims = hdr_rng, horizontal = "center", vertical = "center", wrap_text = TRUE)

    if (n_rows == 0) return(invisible(NULL))

    sym_col <- get_col_letter(which(colnames(data) == "SYMBOL"))
    wb$add_font(sheet = sheet_name, dims = paste0(sym_col, "2:", sym_col, n_rows + 1),
                name = "Liberation Sans", size = 8, bold = TRUE, color = wb_color(hex = "FF1B365D"))

    for (sc in intersect(c("HIPHIVE_PVALUE", "PHENIX_PVALUE", "MAX_REVEL", "MAX_AlphaMissense"), colnames(data))) {
        cl <- get_col_letter(which(colnames(data) == sc))
        wb$add_numfmt(sheet = sheet_name, dims = paste0(cl, "2:", cl, n_rows + 1), numfmt = "0.000")
    }

    for (rc in intersect(c("BEST_OVERALL_RANK", "HIPHIVE_RANK", "PHENIX_RANK", "LIRICAL_RANK"), colnames(data))) {
        cl <- get_col_letter(which(colnames(data) == rc))
        wb$add_conditional_formatting(
            sheet = sheet_name,
            dims  = paste0(cl, "2:", cl, n_rows + 1),
            type  = "expression",
            rule  = paste0("AND(NOT(ISBLANK(", cl, "2)), ", cl, "2<=10)"),
            style = "style_top_rank"
        )
    }


    for (pc in intersect(c("EXOMISER_ACMG_CLASSIFICATION", "clinvar_clnsig"), colnames(data))) {
        cl <- get_col_letter(which(colnames(data) == pc))
        rng <- paste0(cl, "2:", cl, n_rows + 1)
        wb$add_conditional_formatting(sheet = sheet_name, dims = rng, type = "containsText", rule = "PATHOGENIC", style = "style_pathogenic")
        wb$add_conditional_formatting(sheet = sheet_name, dims = rng, type = "containsText", rule = "Pathogenic", style = "style_pathogenic")
        wb$add_conditional_formatting(sheet = sheet_name, dims = rng, type = "containsText", rule = "UNCERTAIN",  style = "style_vus")
        wb$add_conditional_formatting(sheet = sheet_name, dims = rng, type = "containsText", rule = "Uncertain",  style = "style_vus")
    }

    for (hc in intersect(c("MAX_REVEL", "MAX_AlphaMissense"), colnames(data))) {
        cl <- get_col_letter(which(colnames(data) == hc))
        wb$add_conditional_formatting(sheet = sheet_name, dims = paste0(cl, "2:", cl, n_rows + 1), type = "colorScale", rule = c(0, 0.5, 1), style = c("FFFFFFFF", "FFF8CBAD", "FFB22222"))
    }

    wb$set_col_widths(sheet = sheet_name, cols = 1:n_cols, widths = "auto")
    for (cn in intersect(c("clinvar_trait", "VARIANTS_SUMMARY", "Consequence"), colnames(data))) {
        wb$set_col_widths(sheet = sheet_name, cols = which(colnames(data) == cn), widths = 26)
    }
}

build_dashboard(wb)
build_variant_sheet(wb, "Top_Candidates_Top20",    top_prioritized, "tbl_top20")
build_variant_sheet(wb, "ACMG_ClinVar_Pathogenic", pathogenic_hits, "tbl_pathogenic")
build_gene_sheet(wb,    "Genes_Summary",           df_genes,        "tbl_genes")
build_variant_sheet(wb, "All_Variants",            df_vars,         "tbl_all")

wb$save(file = output_xlsx, overwrite = TRUE)
