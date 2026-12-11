#!/usr/bin/env Rscript
#
# Cell-fraction endpoint (Supplementary Section S1.5).
#
# Quantifies the "visual" criterion: potency as the concentration at which half
# the cells are inhibited, rather than half-maximal inhibition of the mean.
#
#   1. per plate x readout, a cell is inhibited if npi_<readout> < 0.5 (the midpoint
#      between the plate's negative- and positive-control means). Control
#      misclassification is reported per plate. The cut is NOT tuned: on the
#      melanoma lines 0.5 already minimises it, and where it is poor (A2058 ERK,
#      A375 ERK/AKT, > 20 %) no cut does better than ~2 points, because single-cell
#      distributions overlap. Those cell line x readouts are flagged low_separation.
#   2. per well, frac_inh, normalised like NPI to the plate's control fractions:
#        fnpi = (frac_inh - f_pos) / (f_neg - f_pos)   ->  1 = DMSO-like, 0 = pos ctrl
#   3. fnpi fitted with exactly the Rmd's myDRfit call (LL2.3u, ncells weights),
#      summarised by myDRfitRow, then run through the same reporting rules
#      (myApplyRules from 05-potency-table.R) to give one potency per
#      cell line x compound x readout: the "EC50 (fraction responding)".
#
# Functions come verbatim from 01-fit-dose-response.Rmd and 05-potency-table.R.
# As a check that the fitting call is identical, NPI is refitted here too and
# compared with the fits CSVs.
#
# Writes into output-data-potency/:
#   fraction_controls.csv   per plate x readout: control fractions, misclassification
#   fraction_wells.csv      per well: frac_inh, fnpi, mean npi, ncells (incl. controls)
#   fraction_endpoint.csv   per cell line x compound x readout: fit row + rule-based potency
#   fraction_endpoint_report.txt
#
#   Rscript 04-fraction-endpoint.R   (loads all 24 plates; a few minutes)

suppressMessages(library(data.table))
suppressMessages(library(drc))

source("../config.R")   # l_dirs: project paths

l_par <- list(
  dir_core  = l_dirs$ic50,
  dir_out   = "output-data-potency",
  rmd       = "01-fit-dose-response.Rmd",
  rules     = "05-potency-table.R",
  cells     = c("M000921", "MM121224", "A2058", "A375"),
  readouts  = c("erk", "akt"),
  npi_cut   = 0.5,    # cell inhibited if npi < this
  sep_flag  = 0.20,   # low_separation if either control misclassification rate exceeds this
  # model-free metrics (floor, ICx, top dose) on the same doses as for the mean
  # response: the doses with surviving cells for the entries flagged use_viable in
  # viable_doses.csv (03-icx-per-plate.R, mode "rebound"), all doses otherwise
  exclude_lost = TRUE
)

s_dest <- file.path(path.expand(l_par$dir_core), l_par$dir_out)
dir.create(s_dest, showWarnings = FALSE, recursive = TRUE)

# ---- functions ----

# Evaluate only the function definitions of an R script, or of the chunk after a
# heading in an Rmd, so nothing else runs. Optionally also named non-function
# assignments (e.g. l_par), evaluated into in.env.
mySourceFunctions <- function(in.lines, in.env, in.also = character()) {
  loc_n <- 0L
  for (e in parse(text = in.lines)) {
    if (!(is.call(e) && as.character(e[[1]]) %in% c("<-", "="))) next
    loc_is_fun <- is.call(e[[3]]) && identical(e[[3]][[1]], as.name("function"))
    if (loc_is_fun || (is.name(e[[2]]) && as.character(e[[2]]) %in% in.also)) {
      eval(e, in.env); loc_n <- loc_n + 1L
    }
  }
  loc_n
}
myRmdChunk <- function(in.rmd, in.heading = "# Custom functions") {
  loc_l   <- readLines(in.rmd)
  loc_h   <- which(loc_l == in.heading)[1]
  loc_beg <- loc_h + which(grepl("^```\\{r", loc_l[-seq_len(loc_h)]))[1]
  loc_end <- loc_beg + which(grepl("^```\\s*$", loc_l[-seq_len(loc_beg)]))[1]
  loc_l[(loc_beg + 1):(loc_end - 1)]
}

n_fun <- mySourceFunctions(myRmdChunk(l_par$rmd), globalenv())
env_rules <- new.env()
mySourceFunctions(readLines(l_par$rules), env_rules, in.also = "l_par")
myApplyRules <- env_rules$myApplyRules
myLayout     <- env_rules$myLayout
myFmt        <- env_rules$myFmt
myFmtDose    <- env_rules$myFmtDose
l_rules      <- env_rules$l_par
environment(myApplyRules) <- environment(myFmt) <- environment(myFmtDose) <- env_rules

s_viab <- file.path(s_dest, "viable_doses.csv")
if (l_par$exclude_lost && !file.exists(s_viab)) stop("Run 03-icx-per-plate.R first: ", s_viab, " missing.")
dat_viab <- if (l_par$exclude_lost) fread(s_viab, colClasses = list(character = "comp")) else NULL

sink(file.path(s_dest, "fraction_endpoint_report.txt"), split = TRUE)
cat(sprintf("Sourced %d functions from %s; rules from %s (eff %.2f/%.2f, plateau_cut %s)\n",
            n_fun, l_par$rmd, l_par$rules, l_rules$eff_noeffect, l_rules$eff_gttop,
            l_rules$plateau_cut))

# ---- per cell line ----

l_ctrl <- list(); l_wells <- list(); l_rows <- list(); l_chk <- list()

for (ii_cell in l_par$cells) {

  cat(sprintf("\n== %s ==\n", ii_cell))
  s_tmp    <- file.path(l_dirs$raw, ii_cell)
  l_scf    <- list.files(s_tmp, pattern = "dataSingleCell.csv.gz", full.names = TRUE, recursive = TRUE)
  v_plates <- basename(dirname(dirname(dirname(l_scf))))   # <cell>/<plate>/cp.out/output-data/

  # identical to the Rmd's "Read data" chunk
  l_dat <- lapply(l_scf, myLoadData)
  l_dat <- lapply(l_dat, myCalcNPI)
  names(l_dat) <- v_plates
  l_dat <- lapply(l_dat, function(x) x[!(comp == "blank")])

  # 1-2. classify cells, control fractions, per-well fnpi
  for (ii_pl in v_plates) {
    loc_d <- l_dat[[ii_pl]]
    for (ii_ro in l_par$readouts) {
      loc_npi <- sprintf("npi_%s", ii_ro)
      loc_pos <- sprintf("pos.%s", ii_ro)
      loc_d[, inh := fifelse(is.finite(get(loc_npi)), get(loc_npi) < l_par$npi_cut, NA)]

      loc_fneg <- loc_d[well.type == "neg", mean(inh, na.rm = TRUE)]
      loc_fpos <- loc_d[well.type == loc_pos, mean(inh, na.rm = TRUE)]
      l_ctrl[[length(l_ctrl) + 1L]] <- data.table(
        cell_line = ii_cell, plate = ii_pl, readout = ii_ro,
        n_neg = loc_d[well.type == "neg", sum(!is.na(inh))],
        n_pos = loc_d[well.type == loc_pos, sum(!is.na(inh))],
        f_neg = loc_fneg, f_pos = loc_fpos,
        neg_called_inh = loc_fneg, pos_not_inh = 1 - loc_fpos,
        window = loc_fpos - loc_fneg)

      loc_w <- loc_d[well.type %in% c("neg", loc_pos, "compound"),
                     .(frac_inh = mean(inh, na.rm = TRUE),
                       npi      = mean(get(loc_npi), na.rm = TRUE),
                       ncells   = sum(!is.na(inh))),
                     by = .(well.type, comp, conc, comp.conc, Image_Metadata_Well)]
      loc_w[, fnpi := (frac_inh - loc_fpos) / (loc_fneg - loc_fpos)]
      l_wells[[length(l_wells) + 1L]] <- cbind(data.table(cell_line = ii_cell, plate = ii_pl,
                                                          readout = ii_ro), loc_w)
    }
    loc_d[, inh := NULL]
  }

  dat_w_cell <- rbindlist(l_wells)[cell_line == ii_cell & well.type == "compound"]
  stopifnot(dat_w_cell[, .N, by = .(plate, readout, comp, conc)][, all(N == 1)])  # one well per plate x dose

  # 3. fit fnpi (and refit npi as a check), same call as the Rmd's batch loop
  comps <- sort(unique(dat_w_cell$comp))
  cat(length(v_plates), "plates,", length(comps), "compounds\n")
  for (ii_comp in comps) {
    for (ii_ro in l_par$readouts) {
      loc_dat <- dat_w_cell[comp == ii_comp & readout == ii_ro, .(plate, conc, fnpi, npi, ncells)]

      loc_fit <- suppressWarnings(myDRfit(loc_dat[["conc"]], loc_dat[["fnpi"]],
                                          inW = loc_dat[["ncells"]], inDx = 0.1, inCI = 0.95,
                                          inLogFit = TRUE, inLogPred = TRUE))
      loc_row <- myDRfitRow(loc_fit, in.comp = ii_comp, in.readout = ii_ro,
                            in.data = loc_dat, in.dose.col = "conc", in.resp.col = "fnpi",
                            in.thresh.level = NULL)
      if (l_par$exclude_lost) {
        loc_vd   <- dat_viab[cell_line == ii_cell & comp == ii_comp & readout == ii_ro]
        loc_keep <- if (any(loc_vd$use_viable)) loc_vd[viable == TRUE, conc] else loc_dat$conc
        loc_thr  <- myThreshMetric(loc_dat[conc %in% loc_keep], "conc", "fnpi")
        loc_row[, `:=`(thr_resp_floor_all = thr_resp_floor, thr_icx_dose_all = thr_icx_dose,
                       thr_icx_type_all = thr_icx_type,
                       thr_resp_floor = loc_thr$resp_floor, thr_icx_dose = loc_thr$icx_dose,
                       thr_icx_type = loc_thr$icx_type, thr_icx_level = loc_thr$icx_level,
                       thr_top_dose = loc_thr$top_dose, thr_resp_at_top = loc_thr$resp_at_top)]
      }
      l_rows[[length(l_rows) + 1L]] <- cbind(data.table(cell_line = ii_cell), loc_row)

      # check: the npi from these wells, through the same call, must reproduce the CSV
      loc_fit_n <- suppressWarnings(myDRfit(loc_dat[["conc"]], loc_dat[["npi"]],
                                            inW = loc_dat[["ncells"]], inDx = 0.1, inCI = 0.95,
                                            inLogFit = TRUE, inLogPred = TRUE))
      loc_row_n <- myDRfitRow(loc_fit_n, in.comp = ii_comp, in.readout = ii_ro,
                              in.data = loc_dat, in.dose.col = "conc", in.resp.col = "npi")
      l_chk[[length(l_chk) + 1L]] <- data.table(cell_line = ii_cell, comp = ii_comp, readout = ii_ro,
                                                status_re = loc_row_n$status, ed50_re = loc_row_n$ed50,
                                                icx_re = loc_row_n$thr_icx_dose)
    }
  }
  rm(l_dat); invisible(gc())
}

dat_ctrl  <- rbindlist(l_ctrl)
dat_wells <- rbindlist(l_wells)
dat_fr    <- rbindlist(l_rows, fill = TRUE)
dat_fr[, readout := tolower(readout)]

# ---- 1. control misclassification ----

cat("\n==== Control misclassification at npi <", l_par$npi_cut, "(mean over plates) ====\n")
dat_sep <- dat_ctrl[, .(n_plates = .N,
                        neg_called_inh = mean(neg_called_inh), neg_called_inh_max = max(neg_called_inh),
                        pos_not_inh = mean(pos_not_inh), pos_not_inh_max = max(pos_not_inh),
                        window = mean(window)), by = .(cell_line, readout)]
dat_sep[, low_separation := neg_called_inh > l_par$sep_flag | pos_not_inh > l_par$sep_flag]
print(dat_sep[, lapply(.SD, function(x) if (is.double(x)) round(x, 3) else x)])

cat("\nfnpi of control wells (should be ~1 for neg, ~0 for pos; per-well mean over plates):\n")
print(dat_wells[well.type != "compound", .(fnpi_mean = round(mean(fnpi, na.rm = TRUE), 3),
                                          fnpi_sd = round(sd(fnpi, na.rm = TRUE), 3), n_wells = .N),
                by = .(cell_line, readout, well.type)][order(cell_line, readout, well.type)])

# ---- check against the fits CSVs ----

dat_chk <- rbindlist(l_chk)
s_fits <- file.path(path.expand(l_par$dir_core), "output-data")
dat_csv <- rbindlist(lapply(l_par$cells, function(cc) rbindlist(lapply(l_par$readouts, function(rr)
  fread(file.path(s_fits, sprintf("output-data-%s", cc), sprintf("fits_%s_%s.csv", cc, rr)),
        colClasses = list(character = "comp"))[, .(cell_line = cc, comp, readout = rr, status, ed50,
                                                  thr_icx_dose)]))))
dat_chk <- merge(dat_chk, dat_csv, by = c("cell_line", "comp", "readout"))
cat(sprintf("\nNPI refit vs fits CSV: %d rows; status agrees %d; ED50 agrees (0.1%%) %d of %d; ICx agrees %d of %d\n",
            nrow(dat_chk), dat_chk[, sum(status_re == status)],
            dat_chk[is.finite(ed50), sum(abs(ed50_re / ed50 - 1) < 1e-3, na.rm = TRUE)], dat_chk[is.finite(ed50), .N],
            dat_chk[is.finite(thr_icx_dose), sum(abs(icx_re / thr_icx_dose - 1) < 1e-3, na.rm = TRUE)],
            dat_chk[is.finite(thr_icx_dose), .N]))

# ---- 3. rules -> one potency per entry ----

dat_fr[, layout := myLayout(comp)]
dat_fr[, `:=`(lowest_dose        = sapply(layout, function(l) min(l_rules$doses[[l]])),
              second_lowest_dose = sapply(layout, function(l) sort(l_rules$doses[[l]])[2]),
              top_dose           = sapply(layout, function(l) max(l_rules$doses[[l]])))]
dat_fr <- myApplyRules(dat_fr, l_rules)
dat_fr <- merge(dat_fr, dat_sep[, .(cell_line, readout, low_separation)], by = c("cell_line", "readout"))

cat("\n==== Fraction endpoint: status and rule outcome ====\n")
print(dcast(dat_fr[, .N, by = .(cell_line, status)], status ~ cell_line, value.var = "N", fill = 0))
print(dcast(dat_fr[, .N, by = .(cell_line, estimate_type)], estimate_type ~ cell_line, value.var = "N", fill = 0))

v_out <- c("cell_line", "comp", "readout", "layout", "low_separation",
           "estimate_type", "display", "estimate", "ci_lower", "ci_upper", "ci_fold",
           "censor_bound", "estimate_raw", "rule_applied", "status", "reportable",
           "ed50", "ed50_se", "base", "slope", "thr_top_dose", "thr_resp_at_top", "thr_resp_floor",
           "thr_icx_dose", "thr_icx_type", "base_gap", "lof_p", "weighted", "rising_fit")
dat_fr <- dat_fr[, ..v_out]
setorder(dat_fr, comp, cell_line, readout)

myRound <- function(dt) {
  v <- names(dt)[sapply(dt, is.double)]
  dt[, (v) := lapply(.SD, signif, 4), .SDcols = v][]
}
fwrite(myRound(copy(dat_ctrl)), file.path(s_dest, "fraction_controls.csv"))
fwrite(myRound(copy(dat_wells)), file.path(s_dest, "fraction_wells.csv"))
fwrite(myRound(copy(dat_fr)), file.path(s_dest, "fraction_endpoint.csv"))
cat("\nWrote fraction_controls.csv, fraction_wells.csv, fraction_endpoint.csv (", nrow(dat_fr), "rows )\n")

sink()
writeLines(capture.output(sessionInfo()), file.path(s_dest, "sessionInfo.txt"))
