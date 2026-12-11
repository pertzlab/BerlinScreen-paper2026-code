#!/usr/bin/env Rscript
#
# Rule-based potency table: one displayed potency per cell line x compound x readout,
# from the fits, with no refitting.
#
# Reads the output-data/output-data-<cell>/fits_<cell>_<readout>.csv written by
# 01-fit-dose-response.Rmd (the same files 02-gather-fits.R pools), icx_per_plate.csv
# (03-icx-per-plate.R) and inputs/table_S8_reviewed.csv (compound names and the 48
# compounds of Supplementary Table S8), and writes, into output-data-potency/:
#
#   potency_table.csv          one row per cell line x compound x readout, every compound
#   potency_table_report.txt   the console diagnostics below (efficacy rule, plateau-rule
#                              distributions, the rules applied)
#
#   Rscript 03-icx-per-plate.R   # first: writes icx_per_plate.csv
#   Rscript 05-potency-table.R
#
# The rules (myApplyRules below) are described in Supplementary Section S1.

suppressMessages(library(data.table))

source("../config.R")   # l_dirs: project paths

l_par <- list(
  dir_core = l_dirs$ic50,
  dir_in   = "output-data",
  dir_out  = "output-data-potency",
  s8       = file.path(l_dirs$inputs, "table_S8_reviewed.csv"),   # names, S8 membership
  readouts = c("erk", "akt"),

  # Dose series per plate layout: exact 2-fold, 11 steps, identical on every
  # plate and cell line. The planned top dose; thr_top_dose in the fit rows is the
  # highest dose that still has data, which is lower where wells were lost.
  doses = list(P1 = 40 * 2^-(0:10),
               P2 = 40 * 2^-(0:10),
               P3 = 20 * 2^-(0:10)),

  # Rule 1, efficacy, on thr_resp_floor
  eff_noeffect = 0.8,   # floor >= this            -> "no effect"
  eff_gttop    = 0.5,   # eff_gttop <= floor < eff_noeffect -> "> top dose"

  # Rule 2, plateau extrapolation: a reportable fit switches to the ICx
  # when base_gap = thr_resp_floor - base exceeds this. Chosen 0.5 from the
  # diagnostics this script prints (0.25 would also switch 10 printed ± values).
  plateau_cut  = 0.5,
  plateau_try  = c(0.25, 0.5),
  
  # Rule 2c: an imprecise_ed50 fit (SE(ln ED50) > 1, CI wider than ~60-fold) is shown
  # as its interpolated ICx instead. Decided for 407143 (IKK-16) A375 ERK, whose CI
  # ran 0.00017-50000 uM; it was the only such fit left in the table.
  imprecise_to_icx = TRUE,

  # Model-free metrics (floor, ICx, half-way level, top dose) are taken from
  # icx_per_plate.csv. For most entries they equal the fits CSV (all doses). Only
  # where wells that lost their cells make an entry fail the efficacy rule
  # (lost_dose_mode "rebound" in 03-icx-per-plate.R) are they computed on the
  # doses with surviving cells. The fits-CSV values are kept as *_all columns.
  # FALSE = ignore that and use the fits CSV values (original behaviour).
  use_viable_doses = TRUE,

  # A reportable fit that rises with dose (slope < 0 in drc's LL2.3u convention) is
  # not an inhibition curve; it is not displayed as an ED50 and falls back to the
  # model-free value (column rising_fit).
  drop_rising_fits = TRUE,

  # delta-method SE in uM is shown only where SE(ln ED50) is at most this
  se_um_max    = 0.5
)

s_root <- file.path(path.expand(l_par$dir_core), l_par$dir_in)
s_dest <- file.path(path.expand(l_par$dir_core), l_par$dir_out)
dir.create(s_dest, showWarnings = FALSE, recursive = TRUE)

sink(file.path(s_dest, "potency_table_report.txt"), split = TRUE)

# ---- helpers ----

# Read one fits CSV; filename built explicitly as in 02-gather-fits.R, so the legacy
# per-series files (fits_<cell>-40_erk.csv) are ignored.
myReadFits <- function(in.cell, in.readout, in.root) {
  loc_file <- file.path(in.root, sprintf("output-data-%s", in.cell),
                        sprintf("fits_%s_%s.csv", in.cell, in.readout))
  if (!file.exists(loc_file)) {
    message(sprintf("  %-10s %-3s  MISSING", in.cell, in.readout))
    return(NULL)
  }
  loc_dt <- fread(loc_file, colClasses = list(character = "comp"))
  loc_dt[, `:=`(cell_line = in.cell, readout = in.readout)]
  loc_dt[]
}

# Plate layout from the compound-id family: 4xxxxx P1, 1/3xxxxx P2, 7xxxxx P3
myLayout <- function(in.comp) {
  loc_first <- substr(in.comp, 1, 1)
  fcase(loc_first == "4", "P1",
        loc_first %in% c("1", "3"), "P2",
        loc_first == "7", "P3",
        default = NA_character_)
}

# Estimates: 3 significant digits, no trailing zeros (1.64, 0.059, 10.2)
myFmt <- function(in.x, in.digits = 3) {
  fifelse(is.finite(in.x),
          trimws(formatC(signif(in.x, in.digits), digits = in.digits, format = "fg")),
          NA_character_)
}

# Doses: 2 significant digits when that is within 1 % (0.039, 0.078, 40),
# otherwise 3 (0.0195, 0.156, 1.25)
myFmtDose <- function(in.x) {
  fifelse(abs(signif(in.x, 2) / in.x - 1) < 0.01, myFmt(in.x, 2), myFmt(in.x, 3))
}

# ---- compounds of Supplementary Table S8 (48 final hits) and their names ----

dat_s8 <- unique(fread(l_par$s8, colClasses = list(character = "comp"), encoding = "UTF-8")[
  , .(comp, name = fifelse(name == "", NA_character_, name))])
stopifnot(!anyDuplicated(dat_s8$comp), nrow(dat_s8) == 48L)
cat(sprintf("Table S8: %d compounds\n", nrow(dat_s8)))

# ---- read the fits ----

v_cells <- sort(sub("^output-data-", "",
                    grep("^output-data-", list.dirs(s_root, full.names = FALSE, recursive = FALSE),
                         value = TRUE)))
message("Reading fits:")
dat_fit <- rbindlist(lapply(v_cells, function(cc)
  rbindlist(lapply(l_par$readouts, myReadFits, in.cell = cc, in.root = s_root))),
  use.names = TRUE)
cat(sprintf("%d fit rows, %d cell lines, %d compounds\n",
            nrow(dat_fit), uniqueN(dat_fit$cell_line), uniqueN(dat_fit$comp)))

dat_fit[, layout := myLayout(comp)]
stopifnot(!anyNA(dat_fit$layout))
dat_fit[, `:=`(lowest_dose        = sapply(layout, function(l) min(l_par$doses[[l]])),
               second_lowest_dose = sapply(layout, function(l) sort(l_par$doses[[l]])[2]),
               top_dose           = sapply(layout, function(l) max(l_par$doses[[l]])))]

# ---- model-free metrics on the doses with surviving cells ----

s_icx <- file.path(s_dest, "icx_per_plate.csv")
if (!file.exists(s_icx)) stop("Run 03-icx-per-plate.R first: ", s_icx, " missing.")
dat_v <- fread(s_icx, colClasses = list(character = "comp"))[
  , .(cell_line, comp, readout, v_floor = floor_pooled, v_icx = icx_pooled, v_type = icx_pooled_type,
      v_level = icx_level, v_top = top_dose_viable, n_doses_lost, floor_viable,
      used_viable_doses, inhibition_only_at_lost_doses)]
dat_fit <- merge(dat_fit, dat_v, by = c("cell_line", "comp", "readout"), all.x = TRUE)
stopifnot(!anyNA(dat_fit$n_doses_lost))
dat_fit[, `:=`(thr_resp_floor_all = thr_resp_floor, thr_icx_dose_all = thr_icx_dose,
               thr_icx_type_all = thr_icx_type, thr_top_dose_all = thr_top_dose,
               thr_icx_level_all = thr_icx_level)]
# where all doses are used the two must agree (stored to 4 significant digits), and
# the entry selection must follow this script's efficacy threshold
loc_same <- dat_fit[used_viable_doses == FALSE,
                    all(abs(v_floor - thr_resp_floor) <= 1e-3 * pmax(1, abs(thr_resp_floor)), na.rm = TRUE) &
                    all(v_type == thr_icx_type)]
if (!loc_same) stop("icx_per_plate.csv metrics differ from the fits CSV for entries using all doses")
if (dat_fit[used_viable_doses == TRUE, any(!(thr_resp_floor >= l_par$eff_gttop & v_floor < l_par$eff_gttop))])
  stop("used_viable_doses in icx_per_plate.csv does not match eff_gttop here; align the two scripts")
if (l_par$use_viable_doses) {
  dat_fit[, `:=`(thr_resp_floor = v_floor, thr_icx_dose = v_icx, thr_icx_type = v_type,
                 thr_icx_level = v_level, thr_top_dose = v_top)]
}
cat(sprintf("\nEntries with >= 1 lost dose: %d of %d; model-free metrics on surviving doses for %d (%s); inhibition only at lost doses: %d\n",
            dat_fit[n_doses_lost > 0, .N], nrow(dat_fit), dat_fit[used_viable_doses == TRUE, .N],
            if (l_par$use_viable_doses) "applied" else "NOT applied", dat_fit[inhibition_only_at_lost_doses == TRUE, .N]))
if (!l_par$use_viable_doses) dat_fit[, used_viable_doses := FALSE]

# ---- the rules ----

myApplyRules <- function(in.dt, in.par) {

  loc <- copy(in.dt)
  # a fit that rises with dose is not an inhibition ED50
  loc[, rising_fit := isTRUE(in.par$drop_rising_fits) & reportable %in% TRUE & slope < 0]
  loc[rising_fit == TRUE, reportable := FALSE]
  loc[, `:=`(base_gap      = fifelse(reportable %in% TRUE, thr_resp_floor - base, NA_real_),
             ed50_over_icx = fifelse(reportable %in% TRUE & thr_icx_type == "interpolated",
                                     ed50 / thr_icx_dose, NA_real_),
             icx_ok        = thr_icx_type %in% "interpolated" & is.finite(thr_icx_dose))]

  loc[, `:=`(estimate_type = NA_character_, rule_applied = NA_character_,
             estimate = NA_real_, censor_bound = NA_real_,
             estimate_raw = NA_real_, estimate_raw_source = NA_character_)]

  # 1. efficacy
  loc[!is.finite(thr_resp_floor),
      `:=`(estimate_type = "none", rule_applied = "no_data")]
  loc[is.na(rule_applied) & thr_resp_floor >= in.par$eff_noeffect,
      `:=`(estimate_type = "none", rule_applied = "efficacy_no_effect")]
  loc[is.na(rule_applied) & thr_resp_floor >= in.par$eff_gttop,
      `:=`(estimate_type = "censored_high", rule_applied = "efficacy_gt_top",
           censor_bound = thr_top_dose)]

  # 2. plateau extrapolation: reportable fit whose base sits far below the observed floor
  if (is.finite(in.par$plateau_cut)) {
    loc[is.na(rule_applied) & reportable %in% TRUE & base_gap > in.par$plateau_cut & icx_ok,
        `:=`(estimate_type = "interp", rule_applied = "plateau_to_icx",
             estimate = thr_icx_dose,
             estimate_raw = ed50, estimate_raw_source = "ed50")]
  }

  # 2b. high-end: a reportable ED50 above the highest dose with data is an
  # extrapolation (up to 1.6e12 uM in this screen); fall back to the ICx, else "> top"
  loc[is.na(rule_applied) & reportable %in% TRUE & ed50 > thr_top_dose & icx_ok,
      `:=`(estimate_type = "interp", rule_applied = "high_end_to_icx",
           estimate = thr_icx_dose,
           estimate_raw = ed50, estimate_raw_source = "ed50")]
  loc[is.na(rule_applied) & reportable %in% TRUE & ed50 > thr_top_dose,
      `:=`(estimate_type = "censored_high", rule_applied = "high_end_censored",
           censor_bound = thr_top_dose,
           estimate_raw = ed50, estimate_raw_source = "ed50")]
  
  # 2c. imprecise fit -> ICx, where one was interpolated
  if (isTRUE(in.par$imprecise_to_icx)) {
    loc[is.na(rule_applied) & reportable %in% TRUE & status == "imprecise_ed50" & icx_ok,
        `:=`(estimate_type = "interp", rule_applied = "imprecise_to_icx",
             estimate = thr_icx_dose,
             estimate_raw = ed50, estimate_raw_source = "ed50")]
  }
  
  # 3. reportable fit, with low-end censoring
  loc[is.na(rule_applied) & reportable %in% TRUE & ed50 < second_lowest_dose,
      `:=`(estimate_type = "censored_low", rule_applied = "low_end_censored",
           censor_bound = second_lowest_dose,
           estimate_raw = ed50, estimate_raw_source = "ed50")]
  loc[is.na(rule_applied) & reportable %in% TRUE,
      `:=`(estimate_type = "fit", rule_applied = "fit", estimate = ed50,
           estimate_raw = ed50, estimate_raw_source = "ed50")]

  # 4. model-free ICx, interpolated only
  loc[is.na(rule_applied) & icx_ok,
      `:=`(estimate_type = "interp", rule_applied = "icx_interpolated",
           estimate = thr_icx_dose, estimate_raw = thr_icx_dose,
           estimate_raw_source = "thr_icx")]
  loc[is.na(rule_applied) & thr_icx_type %in% "lt_bottom",
      `:=`(estimate_type = "censored_low", rule_applied = "icx_lt_bottom",
           censor_bound = lowest_dose)]
  loc[is.na(rule_applied) & thr_icx_type %in% "gt_top",
      `:=`(estimate_type = "censored_high", rule_applied = "icx_gt_top",
           censor_bound = thr_top_dose)]
  loc[is.na(rule_applied) & thr_icx_type %in% "nonmonotone",
      `:=`(estimate_type = "none", rule_applied = "icx_nonmonotone",
           estimate_raw = thr_icx_dose, estimate_raw_source = "thr_icx")]
  loc[is.na(rule_applied),
      `:=`(estimate_type = "none", rule_applied = "icx_none")]

  # CI, uncertainty (fits only)
  loc[, is_fit := estimate_type == "fit" & rule_applied == "fit"]
  loc[, `:=`(ci_lower   = fifelse(is_fit, ed50_lower, NA_real_),
             ci_upper   = fifelse(is_fit, ed50_upper, NA_real_),
             ci_fold    = fifelse(is_fit, ed50_upper / ed50_lower, NA_real_),
             ed50_se_log = fifelse(is_fit, ed50_se, NA_real_),
             pic50      = fifelse(is_fit, -log10(ed50 * 1e-6), NA_real_),
             pic50_se   = fifelse(is_fit, ed50_se / log(10), NA_real_),
             ed50_se_um = fifelse(is_fit & ed50_se <= in.par$se_um_max, ed50 * ed50_se, NA_real_))]

  loc[, display := fcase(
    estimate_type == "fit",
      sprintf("%s (%s–%s)", myFmt(estimate), myFmt(ci_lower, 2), myFmt(ci_upper, 2)),
    # model-free values: 2 significant digits (precision not to be
    # overstated; interpolated between 2-fold steps). Fits keep 3, their CI states the precision.
    estimate_type == "interp",        paste0(myFmt(estimate, 2), "*"),
    estimate_type == "censored_low",  paste0("< ", myFmtDose(censor_bound)),
    estimate_type == "censored_high", paste0("> ", myFmtDose(censor_bound)),
    rule_applied == "efficacy_no_effect", "no effect",
    rule_applied == "icx_nonmonotone",    "not determinable",
    default = "n.d.")]

  loc[]
}

# ---- 1. efficacy rule, screen-wide ----

cat("\n==== Rule 1 (efficacy) ====\n")
cat(sprintf("floor >= %.2f -> no effect; %.2f <= floor < %.2f -> > top dose; else continue\n",
            l_par$eff_noeffect, l_par$eff_gttop, l_par$eff_noeffect))
cat("\nToxic flag among rule-1 calls, whole screen:\n")
dat_fit[, rule1 := fcase(!is.finite(thr_resp_floor), "no_data",
                         thr_resp_floor >= l_par$eff_noeffect, "no_effect",
                         thr_resp_floor >= l_par$eff_gttop, "gt_top",
                         default = "continue")]
print(table(rule = dat_fit$rule1, toxic = dat_fit$toxic, useNA = "ifany"))
cat("\nScreen-wide calls where the floor comes from below the planned top dose",
    "(top dose lost to missing wells):",
    dat_fit[rule1 != "continue" & thr_top_dose < top_dose, .N], "of",
    dat_fit[rule1 != "continue", .N], "\n")

# ---- 2. plateau rule diagnostics ----

cat("\n==== Rule 2 (plateau) diagnostics, reportable fits passing rule 1 ====\n")
dat_pl <- dat_fit[reportable %in% TRUE & rule1 == "continue"]
dat_pl[, `:=`(base_gap = thr_resp_floor - base,
              ed50_over_icx = fifelse(thr_icx_type == "interpolated", ed50 / thr_icx_dose, NA_real_))]
cat("n =", nrow(dat_pl), "(with an interpolated ICx:", dat_pl[is.finite(ed50_over_icx), .N], ")\n")
v_q <- c(0, .1, .25, .5, .75, .9, .95, 1)
cat("base_gap quantiles:\n"); print(round(quantile(dat_pl$base_gap, v_q), 3))
cat("ed50 / icx quantiles:\n"); print(round(quantile(dat_pl$ed50_over_icx, v_q, na.rm = TRUE), 3))
cat("cor(base_gap, log2(ed50/icx)) =",
    round(dat_pl[is.finite(ed50_over_icx), cor(base_gap, log2(ed50_over_icx))], 2), "\n")
for (cc in l_par$plateau_try) {
  cat(sprintf("cut %.2f: %d fits switch to ICx (screen-wide), %d have base_gap > cut but no interpolated ICx\n",
              cc, dat_pl[base_gap > cc & is.finite(ed50_over_icx), .N],
              dat_pl[base_gap > cc & !is.finite(ed50_over_icx), .N]))
}

# ---- potency table ----

cat("\n==== Potency table ====\n")
cat("plateau_cut =", l_par$plateau_cut,
    if (!is.finite(l_par$plateau_cut)) "(rule 2 NOT applied; provisional)" else "", "\n")
dat_pot <- myApplyRules(dat_fit, l_par)
print(dat_pot[, .N, by = .(estimate_type, rule_applied)][order(estimate_type, rule_applied)])
cat("Reportable fits above the highest dose with data (high-end rule):\n")
print(dat_pot[rule_applied %in% c("high_end_to_icx", "high_end_censored"),
              .(comp, cell_line, readout, status, ed50 = signif(ed50, 3),
                top_with_data = thr_top_dose, base_gap = round(base_gap, 2),
                rule_applied, display)])
cat("Plateau switches (base_gap >", l_par$plateau_cut, "):",
    dat_pot[rule_applied == "plateau_to_icx", .N], "\n")
cat("Reportable fits below the second-lowest dose (low-end censored):\n")
print(dat_pot[rule_applied == "low_end_censored",
              .(comp, cell_line, readout, status, ed50 = signif(ed50, 3),
                ci = sprintf("%s–%s", myFmt(ed50_lower, 2), myFmt(ed50_upper, 2)),
                ed50_se = round(ed50_se, 2), display)])
cat("Interpolated ICx between the lowest and second-lowest dose (kept as interp):",
    dat_pot[estimate_type == "interp" & estimate < second_lowest_dose, .N], "\n")

# ---- uncertainty of the interpolated values ----
# From icx_per_plate.csv (03-icx-per-plate.R). Tables (display): pooled ICx
# with the replicate envelope at the pooled level, "(lo–hi)": the doses where the
# lowest and the highest response over plates cross the pooled ICx's level (see
# myEnvelope there). It always contains the pooled ICx (checked below); a lower
# curve already below the level at the lowest dose gives "<lowest dose", an upper
# curve that never crosses ">top dose". Decided 2026-11-26, replacing the per-plate
# min-max (which missed the pooled ICx for 26 entries) and its "[a–b]" fallback.
# Supplement (display_pic50): pIC50 +- SE of the fit for fits, +- SD across plates
# for interpolated values.

# Range ends: 2 significant digits unless that makes the ends equal (13–13), rounded
# OUTWARD (low end down, high end up; 2026-11-26). Rounding to nearest let a printed value
# fall outside its printed range, e.g. 0.151* (0.12–0.15) for an end of 0.1514. Outward
# ends lie on a grid that is coarser than the value's 3 digits, so the printed value stays
# inside the printed range (checked below). A censored end is the dose itself, "<0.039" / ">40".
mySigOut <- function(in.x, in.d, in.dir) {
  loc_p <- 10^(in.d - 1 - floor(log10(in.x)))
  # the tolerance keeps ends already on the grid (stored as 0.28999..) where they are
  if (in.dir < 0) floor(in.x * loc_p + 1e-6) / loc_p else ceiling(in.x * loc_p - 1e-6) / loc_p
}
myFmtRange <- function(in.lo, in.hi, in.lo.cens = FALSE, in.hi.cens = FALSE) {
  mapply(function(lo, hi, lc, hc) {
    if (!is.finite(lo) || !is.finite(hi)) return(NA_character_)
    for (d in 2:4) if (myFmt(mySigOut(lo, d, -1), d) != myFmt(mySigOut(hi, d, 1), d)) break
    sprintf("%s–%s", if (lc) paste0("<", myFmtDose(lo)) else myFmt(mySigOut(lo, d, -1), d),
                     if (hc) paste0(">", myFmtDose(hi)) else myFmt(mySigOut(hi, d, 1), d))
  }, in.lo, in.hi, rep_len(in.lo.cens, length(in.lo)), rep_len(in.hi.cens, length(in.lo)))
}

s_icx <- file.path(s_dest, "icx_per_plate.csv")
if (!file.exists(s_icx)) stop("Run 03-icx-per-plate.R first: ", s_icx, " missing.")
dat_icx <- fread(s_icx, colClasses = list(character = "comp"))[
  , .(cell_line, comp, readout, icx_pooled, n_plates_interpolated,
      env_lo, env_lo_type, env_hi, env_hi_type,
      icx_plate_gmean, icx_plate_fold, pic50_plate_mean, pic50_plate_sd)]
dat_pot <- merge(dat_pot, dat_icx, by = c("cell_line", "comp", "readout"), all.x = TRUE)
stopifnot(dat_pot[estimate_type == "interp", all(abs(icx_pooled / estimate - 1) < 1e-3)])

dat_pot[, is_interp := estimate_type == "interp"]
dat_pot[, `:=`(
  icx_unc_type    = fifelse(is_interp, "envelope", NA_character_),
  icx_unc_lo      = fifelse(is_interp, env_lo, NA_real_),
  icx_unc_hi      = fifelse(is_interp, env_hi, NA_real_),
  icx_unc_lo_cens = fifelse(is_interp, env_lo_type == "lt_bottom", NA),
  icx_unc_hi_cens = fifelse(is_interp, env_hi_type == "gt_top", NA))]
stopifnot(dat_pot[is_interp == TRUE, all(is.finite(icx_unc_lo) & is.finite(icx_unc_hi))])
# containment, with the CSV's 4-significant-digit rounding as tolerance
loc_out <- dat_pot[is_interp == TRUE &
                   ((!icx_unc_lo_cens & estimate < icx_unc_lo * (1 - 1e-3)) |
                    (!icx_unc_hi_cens & estimate > icx_unc_hi * (1 + 1e-3)))]
if (nrow(loc_out)) { print(loc_out[, .(cell_line, comp, readout, estimate, icx_unc_lo, icx_unc_hi)])
                     stop("pooled ICx outside its replicate envelope") }
dat_pot[icx_unc_type == "envelope",
        display := sprintf("%s (%s)", display,
                           myFmtRange(icx_unc_lo, icx_unc_hi, icx_unc_lo_cens, icx_unc_hi_cens))]
# the PRINTED value inside the PRINTED range (what a reader checks)
loc_pr <- dat_pot[icx_unc_type == "envelope", tstrsplit(sub("^([0-9.]+)\\* \\((<?)([0-9.]+)–(>?)([0-9.]+)\\)$",
                                                           "\\1 \\2 \\3 \\4 \\5", display), " ")]
stopifnot(ncol(loc_pr) == 5L)
loc_bad <- loc_pr[, (V2 == "" & as.numeric(V1) < as.numeric(V3)) | (V4 == "" & as.numeric(V1) > as.numeric(V5))]
if (any(loc_bad)) { print(dat_pot[icx_unc_type == "envelope"][loc_bad, .(cell_line, comp, readout, display)])
                    stop("printed value outside its printed range") }

# pIC50 for the interp rows (the fit rows already carry pic50 / pic50_se)
dat_pot[is_interp == TRUE, pic50 := 6 - log10(estimate)]
dat_pot[, pic50_sd_plates := fifelse(is_interp & n_plates_interpolated >= 2, pic50_plate_sd, NA_real_)]
dat_pot[, display_pic50 := fcase(
  estimate_type == "fit", sprintf("%.2f ± %.2f", pic50, pic50_se),
  is_interp & n_plates_interpolated >= 2,
    sprintf("%.2f ± %.2f*", pic50, pic50_sd_plates),
  is_interp, sprintf("%.2f*", pic50),
  estimate_type == "censored_low",  sprintf("> %.2f", 6 - log10(censor_bound)),
  estimate_type == "censored_high", sprintf("< %.2f", 6 - log10(censor_bound)),
  default = display)]

cat(sprintf("\nInterp uncertainty: %d replicate envelopes, all containing the estimate; low end '<' %d, high end '>' %d\n",
            dat_pot[icx_unc_type == "envelope", .N], dat_pot[icx_unc_lo_cens == TRUE, .N],
            dat_pot[icx_unc_hi_cens == TRUE, .N]))

# ---- membership of Supplementary Table S8, names ----

dat_pot[, in_tableS8 := comp %in% dat_s8$comp]
dat_pot <- merge(dat_pot, dat_s8, by = "comp", all.x = TRUE)

v_out <- c("cell_line", "comp", "name", "readout", "layout", "estimate_type", "display",
           "estimate", "ci_lower", "ci_upper", "ci_fold", "censor_bound",
           "estimate_raw", "estimate_raw_source", "status", "reportable", "rule_applied",
           "lowest_dose", "second_lowest_dose", "top_dose", "thr_top_dose",
           "thr_resp_floor", "thr_resp_at_top", "base", "base_gap", "ed50_over_icx",
           "ed50", "thr_icx_dose", "thr_icx_type",
           "icx_unc_type", "icx_unc_lo", "icx_unc_hi", "icx_unc_lo_cens", "icx_unc_hi_cens",
           "n_plates_interpolated", "icx_plate_gmean", "icx_plate_fold",
           "display_pic50", "pic50", "pic50_se", "pic50_sd_plates", "ed50_se_log", "ed50_se_um",
           "rising_fit", "n_doses_lost", "used_viable_doses", "inhibition_only_at_lost_doses",
           "thr_resp_floor_all", "thr_icx_dose_all", "thr_icx_type_all",
           "toxic", "tox_log2_ratio", "tox_log2_ratio_min",
           "in_tableS8")
dat_pot <- dat_pot[, ..v_out]
setnames(dat_pot, c("thr_top_dose"), c("top_dose_with_data"))
setorder(dat_pot, comp, cell_line, readout)
v_num <- names(dat_pot)[sapply(dat_pot, is.double)]
dat_pot[, (v_num) := lapply(.SD, signif, 4), .SDcols = v_num]
fwrite(dat_pot, file.path(s_dest, "potency_table.csv"))
cat("\nWrote", file.path(l_par$dir_out, "potency_table.csv"), "(", nrow(dat_pot), "rows )\n")
cat("ed50_se_um is an approximation (delta method, ED50 x SE(ln ED50)), given only where SE(ln ED50) <=",
    l_par$se_um_max, "\n")

sink()
writeLines(capture.output(sessionInfo()), file.path(s_dest, "sessionInfo.txt"))
