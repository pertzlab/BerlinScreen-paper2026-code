# Supplementary Data S1: potency estimates for the 48 final hits of Supplementary Table S8.
#
# Reads output-data-potency/potency_table.csv (written by 05-potency-table.R), keeps the
# entries tabulated in Supplementary Table S8 (48 compounds; a superset of Table 1), and writes,
# into output-data-potency/ (inputs of 09-supplementary-data-xlsx.py, which builds
# output-tables/Supplementary_Data_S1_potency.xlsx from them):
#   supplementary_data_S1.csv         one row per compound x cell line x readout tested
#   supplementary_data_S1_readme.csv  the README sheet: kind (title / text / heading / column /
#                                     blank), text, description
# Column names and rule numbers follow Supplementary Section S1.3.
# Read-only on every pipeline output; nothing is recomputed, only selected, renamed and rounded.

suppressPackageStartupMessages(library(data.table))

source("../config.R")   # l_dirs: project paths

l_par <- list(
  dir_core = l_dirs$ic50,
  f_in     = "output-data-potency/potency_table.csv",
  f_fits   = "output-data-pooled/fits_allcells.csv",            # fitted IC50 and 95% CI of every fit
  f_table  = "output-data-potency/table_values_final.csv",     # Table S8 as printed (07-final-tables.py)
  dir_out  = file.path(l_dirs$ic50, "output-data-potency"),
  f_csv    = "supplementary_data_S1.csv",
  f_readme = "supplementary_data_S1_readme.csv",
  sheet    = "Supplementary_Data_S1_potency",    # data sheet of the xlsx
  signif   = 4L                                   # significant digits for concentrations
)

s_in  <- file.path(l_par$dir_core, l_par$f_in)
s_out <- l_par$dir_out
if (!file.exists(s_in)) stop("Missing ", s_in, "; run 05-potency-table.R first.")
if (!dir.exists(s_out)) stop("Missing output directory ", s_out)

dat <- fread(s_in, colClasses = list(character = "comp"), encoding = "UTF-8")
dat <- dat[in_tableS8 == TRUE]

# ---- the fit of every entry with a reportable fit, also where the reported value is not the fit ----
# A reportable fit (status ok or imprecise, curve falling with concentration) gets its IC50 and 95%
# CI in fit_IC50_uM / CI95_*, whichever rule set the reported value (e.g. hesperadin A2058 AKT:
# fit 0.076 (0.045-0.129), reported '< 0.078' by the low-end rule).
dat_fits <- fread(file.path(l_par$dir_core, l_par$f_fits), colClasses = list(character = "comp"),
                  select = c("cell_line", "comp", "readout", "status", "ed50", "ed50_lower", "ed50_upper"))
setnames(dat_fits, c("status", "ed50"), c("fit_status_chk", "fit_ed50"))
dat <- merge(dat, dat_fits, by = c("cell_line", "comp", "readout"), all.x = TRUE, sort = FALSE)
stopifnot(dat[, all(fit_status_chk == status)],
          dat[!is.na(ed50), all(abs(fit_ed50 / ed50 - 1) < 1e-3)])
dat[, has_fit := status %in% c("ok", "imprecise_ed50") & !(rising_fit %in% TRUE)]
stopifnot(dat[estimate_type == "fit", all(has_fit & abs(ed50_lower / ci_lower - 1) < 1e-3 &
                                            abs(ed50_upper / ci_upper - 1) < 1e-3)])

# ---- the value printed in Tables 1 / S8 (after the authors' manual review) ----
myNorm <- function(x) gsub("\\s+", "", x)
dat_tab <- fread(file.path(l_par$dir_core, l_par$f_table), colClasses = list(character = "comp"),
                 encoding = "UTF-8")
dat <- merge(dat, dat_tab, by = c("cell_line", "comp", "readout"), all.x = TRUE, sort = FALSE)
stopifnot(dat[, all(!is.na(table_value) & table_value != "n.t.")],
          dat_tab[table_value != "n.t.", .N] == nrow(dat))
dat[, changed_in_review := myNorm(table_value) != myNorm(display)]

# ---- rule that set the reported value, numbered as in Supplementary Section S1.3 ----
# Rule 2 (direction) sends entries without a usable fit to the model-free value (rule 8); the
# reason is spelled out so that a rising fit can be told apart from a non-reportable one.
myRule <- function(in.rule, in.rising) {
  loc_reason <- fifelse(in.rising %in% TRUE, "fit rises with concentration", "no reportable fit")
  fcase(
    in.rule == "efficacy_no_effect", "1 Efficacy: no effect",
    in.rule == "efficacy_gt_top",    "1 Efficacy: > highest concentration with data",
    in.rule == "plateau_to_icx",     "3 Plateau: model-free value",
    in.rule == "high_end_to_icx",    "4 Range, top: model-free value",
    in.rule == "high_end_censored",  "4 Range, top: > highest concentration with data",
    in.rule == "imprecise_to_icx",   "5 Precision: model-free value",
    in.rule == "low_end_censored",   "6 Range, bottom: < second-lowest concentration",
    in.rule == "fit",                "7 Fit",
    in.rule == "icx_interpolated",   sprintf("8 Model-free value (rule 2: %s)", loc_reason),
    in.rule == "icx_lt_bottom",      sprintf("8 Model-free: < lowest concentration (rule 2: %s)", loc_reason),
    in.rule == "icx_gt_top",         sprintf("8 Model-free: > highest concentration (rule 2: %s)", loc_reason),
    in.rule == "icx_nonmonotone",    sprintf("8 Model-free: not determinable (rule 2: %s)", loc_reason),
    default = in.rule)
}
v_unknown <- setdiff(unique(dat$rule_applied),
                     c("efficacy_no_effect", "efficacy_gt_top", "plateau_to_icx", "high_end_to_icx",
                       "high_end_censored", "imprecise_to_icx", "low_end_censored", "fit",
                       "icx_interpolated", "icx_lt_bottom", "icx_gt_top", "icx_nonmonotone"))
if (length(v_unknown)) warning("Unmapped rule_applied values, written as is: ",
                               paste(v_unknown, collapse = ", "))

mySig <- function(x) signif(x, l_par$signif)
myRound <- function(x, d = 3L) round(x, d)

dat_out <- dat[, .(
  compound_id             = comp,
  compound_name           = fifelse(is.na(name), "", name),
  cell_line,
  readout                 = toupper(readout),
  in_table_1              = in_table_1,
  table_value             = table_value,
  changed_in_review,
  value_display           = display,
  pIC50_display           = display_pic50,
  value_type              = fcase(estimate_type == "fit",           "fit",
                                  estimate_type == "interp",        "model-free",
                                  estimate_type == "censored_low",  "below range",
                                  estimate_type == "censored_high", "above range",
                                  estimate_type == "none",          "no effect",
                                  default = estimate_type),
  rule                    = myRule(rule_applied, rising_fit),
  fit_status              = gsub("_", " ", sub("imprecise_ed50", "imprecise", status)),
  IC50_uM                 = mySig(estimate),
  fit_IC50_uM             = fifelse(has_fit, mySig(ed50), NA_real_),
  CI95_lower_uM           = fifelse(has_fit, mySig(ed50_lower), NA_real_),
  CI95_upper_uM           = fifelse(has_fit, mySig(ed50_upper), NA_real_),
  replicate_range_lower_uM = mySig(icx_unc_lo),
  replicate_range_upper_uM = mySig(icx_unc_hi),
  replicate_range_bound   = fcase(icx_unc_lo_cens %in% TRUE & icx_unc_hi_cens %in% TRUE, "both ends",
                                  icx_unc_lo_cens %in% TRUE, "lower end",
                                  icx_unc_hi_cens %in% TRUE, "upper end",
                                  default = ""),
  n_plates_crossing       = n_plates_interpolated,
  bound_uM                = mySig(censor_bound),
  pIC50                   = myRound(pic50),
  pIC50_SE                = myRound(pic50_se),
  pIC50_SD_plates         = myRound(pic50_sd_plates),
  observed_minimum_NPI    = myRound(thr_resp_floor),
  lowest_conc_uM          = mySig(lowest_dose),
  second_lowest_conc_uM   = mySig(second_lowest_dose),
  highest_conc_uM         = mySig(top_dose),
  highest_conc_with_data_uM = mySig(top_dose_with_data),
  n_conc_cell_loss        = n_doses_lost,
  substantial_cell_loss   = toxic,
  cell_count_log2_median  = myRound(tox_log2_ratio, 2L),
  cell_count_log2_min     = myRound(tox_log2_ratio_min, 2L),
  inhibition_only_at_cell_loss = inhibition_only_at_lost_doses,
  surviving_conc_only     = used_viable_doses
)]

v_cells <- c("MM121224", "M000921", "A2058", "A375")    # column order of Tables 1 and S8
dat_out[, cell_line := factor(cell_line, levels = v_cells)]
setorder(dat_out, compound_id, cell_line, -readout)     # ERK before AKT, as in the tables
dat_out[, cell_line := as.character(cell_line)]

# ---- checks ----
stopifnot(uniqueN(dat_out$compound_id) == 48L,
          # in_table_1 = the final Table 1 (table_values_final.csv), not the submitted one
          # (potency_table.csv's in_table1, 21 compounds / 160 entries)
          dat_out[in_table_1 == TRUE, uniqueN(compound_id)] == 20L, dat_out[in_table_1 == TRUE, .N] == 152L,
          !anyDuplicated(dat_out[, .(compound_id, cell_line, readout)]),
          dat_out[value_type == "fit", all(!is.na(CI95_lower_uM) & !is.na(pIC50_SE) & fit_IC50_uM == IC50_uM)],
          dat_out[changed_in_review == FALSE, all(myNorm(table_value) == myNorm(value_display))],
          # the README names the counts and the three entries changed without **
          dat_out[changed_in_review == TRUE, .N] == 22L, dat_out[grepl("\\*\\*", table_value), .N] == 19L,
          setequal(dat_out[changed_in_review == TRUE & !grepl("\\*\\*", table_value), paste(compound_id, cell_line, readout)],
                   c("406863 A2058 AKT", "407078 A375 ERK", "407129 A375 AKT")),
          dat_out[value_type == "model-free", all(!is.na(replicate_range_lower_uM))])

fwrite(dat_out, file.path(s_out, l_par$f_csv), bom = TRUE, na = "")

# ---- README (sheet "README" of the xlsx) ----
v_cols <- c(
  "compound_id",               "Compound identifier used in Tables 1 and S8.",
  "compound_name",             "Compound name, where one is given in the tables.",
  "cell_line",                 "MM121224, M000921, A2058 or A375.",
  "readout",                   "ERK or AKT kinase translocation reporter.",
  "in_table_1",                "TRUE if the entry also appears in Table 1 (the 20 compounds of the final Table 1).",
  "table_value",               "Value as printed in Tables 1 and S8, after the authors' manual review. ** = set in that review (four-eye principle).",
  "changed_in_review",         "TRUE if table_value differs from the automated value_display, i.e. the value was changed in the manual review (19 entries marked ** in the tables, and 3 where the review kept a fitted IC50 or called no effect instead of the automated bound: hesperadin A2058 AKT, fimepinostat A375 ERK, StemRegenin 1 A375 AKT). All other columns describe the automated analysis.",
  "value_display",             "Automated value from rules 1-8: fit = IC50 (95% CI); * = model-free value (replicate range, see replicate_range_*); < x / > x = bound; no effect.",
  "pIC50_display",             "-log10(IC50 in M) as printed in the supplement: +- SE for fits, +- SD across replicate plates for model-free (*) values.",
  "value_type",                "fit / model-free / below range / above range / no effect.",
  "rule",                      "Reporting rule that set the value (Supplementary Section S1.3, rules 1-8). For rule 8 the reason is given: no reportable fit, or a fit that rises with concentration (rule 2).",
  "fit_status",                "Quality status of the sigmoidal fit: ok, imprecise, lack of fit, under identified, degenerate, not converged. Recorded for every entry, also where the reported value is not the fit.",
  "IC50_uM",                   "Automated value: fitted IC50 (fit) or model-free value (model-free).",
  "fit_IC50_uM",               "Fitted IC50 for every entry with a reportable fit (fit_status ok or imprecise, response falling with concentration), also where the automated value is not the fit (rules 1, 3-6).",
  "CI95_lower_uM, CI95_upper_uM", "95% confidence interval of fit_IC50_uM (delta method on ln IC50).",
  "replicate_range_lower_uM, replicate_range_upper_uM", "Model-free values: the concentrations at which the lowest and the highest response over the replicate plates at each concentration cross the same half-way level as the reported value. The range always contains the reported value.",
  "replicate_range_bound",     "Which end is a bound rather than a crossing: lower end = the lowest response is already below the level at the lowest concentration (printed '<x', x = that concentration); upper end = the highest response never crosses ('>x', x = highest concentration with data).",
  "n_plates_crossing",         "Number of replicate plates on which the half-way level is crossed.",
  "bound_uM",                  "For below/above range entries: the concentration in the < x / > x bound.",
  "pIC50",                     "-log10(IC50 in M) of IC50_uM.",
  "pIC50_SE",                  "Fits: standard error of pIC50 (SE of ln IC50 / ln 10).",
  "pIC50_SD_plates",           "Model-free values: SD of the per-plate pIC50 across replicate plates.",
  "observed_minimum_NPI",      "Median NPI over the two highest concentrations with data (after the median over plates); NPI 1 = DMSO, 0 = positive control. Used by rule 1.",
  "lowest_conc_uM, second_lowest_conc_uM", "Lowest and second-lowest concentration tested.",
  "highest_conc_uM",           "Highest concentration planned (40 or 20 uM).",
  "highest_conc_with_data_uM", "Highest concentration with data; wells lost at the top of the series lower it. Bounds '> x' refer to this concentration.",
  "n_conc_cell_loss",          "Number of concentrations at which the median well holds fewer than half the cells of the DMSO wells (median log2 ratio < -1).",
  "substantial_cell_loss",     "Cell-loss flag: TRUE if any replicate plate shows a >= 2-fold reduction in cell number at the highest concentration relative to controls.",
  "cell_count_log2_median",    "log2(cells at the highest concentration / mean DMSO cells), median over replicate plates.",
  "cell_count_log2_min",       "The same, lowest replicate plate (the flag uses this value, threshold -1).",
  "inhibition_only_at_cell_loss", "TRUE if 50% inhibition is reached only at concentrations with cell loss: reporter inhibition cannot be separated from cell loss in this assay.",
  "surviving_conc_only",       "TRUE if the observed minimum and model-free value were computed on the concentrations without cell loss only (hesperadin, A2058; Section S1.3).")
dat_cols <- data.table(kind = "column", text = v_cols[c(TRUE, FALSE)], desc = v_cols[c(FALSE, TRUE)])
# every data column is documented, in order
stopifnot(identical(unlist(strsplit(dat_cols$text, ", ")), names(dat_out)))

dat_readme <- rbind(
  data.table(kind = c("title", "blank", "text", "text", "text", "text", "blank", "heading"),
             text = c("Supplementary Data S1. Potency estimates for the 48 final hits (Supplementary Table S8).",
                      "",
                      sprintf("Sheet %s: one row per compound x cell line x readout tested (%d rows, %d compounds).",
                              l_par$sheet, nrow(dat_out), uniqueN(dat_out$compound_id)),
                      "Combinations not tested (n.t. in the tables) have no row. Concentrations in uM (micromolar).",
                      "Definitions and rules: Supplementary Section S1.",
                      "Empty cell = not applicable to that row.",
                      "", "Columns"),
             desc = ""),
  dat_cols,
  data.table(kind = c("blank", "text"),
             text = c("", sprintf("Generated by ic50/08-supplementary-data.R and 09-supplementary-data-xlsx.py from %s.",
                                  l_par$f_in)),
             desc = ""))
fwrite(dat_readme, file.path(s_out, l_par$f_readme), bom = TRUE)

cat(sprintf("Wrote %d rows (%d compounds) to %s\n", nrow(dat_out), uniqueN(dat_out$compound_id),
            file.path(s_out, l_par$f_csv)))
print(dat_out[, .N, by = rule][order(rule)])
