#!/usr/bin/env Rscript
#
# Uncertainty of the interpolated (*) model-free values: per-plate ICx, the replicate
# envelope shown as the range in Tables 1 and S8, and the doses lost to cell loss.
#
# For every cell line x compound x readout, runs myThreshMetric on the pooled
# per-plate well means (reproducing thr_icx_dose of the fits CSVs, checked below)
# and then separately on each replicate plate. With one point per dose per plate
# the median step inside myThreshMetric is a no-op.
#
# The functions are taken verbatim from 01-fit-dose-response.Rmd (its "Custom
# functions" chunk), so nothing is re-implemented; the only Rmd change is the
# opt-in in.keep.plate argument of myPrepFitData.
#
# Writes into output-data-potency/:
#   icx_per_plate.csv        one row per cell line x compound x readout, incl. the
#                            replicate envelope (env_*) that gives the tables' range
#   icx_per_plate_long.csv   one row per ... x plate
#   viable_doses.csv         per cell line x compound x readout x dose: median log2
#                            cells vs DMSO and whether the dose counts as viable
#                            (read by 04-fraction-endpoint.R)
#   icx_per_plate_report.txt         console log
#
#   Rscript 03-icx-per-plate.R      (loads all 24 plates; a few minutes)

suppressMessages(library(data.table))

source("../config.R")   # l_dirs: project paths

l_par <- list(
  dir_core = l_dirs$ic50,
  dir_out  = "output-data-potency",
  rmd      = "01-fit-dose-response.Rmd",
  cells    = c("M000921", "MM121224", "A2058", "A375"),
  readouts = c("erk", "akt"),
  # Doses whose cells were lost: a dose is lost when the median over plates of
  # log2(cells in the well / median cells in the plate's DMSO wells) is below
  # loss_log2, the same -1 (half the control's cells) as the toxicity flag.
  # lost_dose_mode decides, per entry, which doses the model-free metrics (floor,
  # half-way level, ICx, top dose, per-plate ICx) are computed on:
  #   "none"    all doses, always (original behaviour)
  #   "rebound" (chosen) the doses with surviving cells, but ONLY for entries that
  #             fail the efficacy rule on all doses (floor >= eff_gttop) and pass it
  #             on the surviving doses, i.e. where wells that lost their cells push
  #             the floor back up (hesperadin A2058). All other entries: all doses.
  #   "all"     the doses with surviving cells for every entry with a lost dose
  #             (changes ~250 of 496 displays; rejected)
  # Fits are not affected (no refitting).
  lost_dose_mode = "rebound",
  loss_log2      = -1,
  eff_gttop      = 0.5    # must equal eff_gttop in 05-potency-table.R (checked there)
)

s_dest <- file.path(path.expand(l_par$dir_core), l_par$dir_out)
dir.create(s_dest, showWarnings = FALSE, recursive = TRUE)

# ---- functions from the Rmd ----

# Evaluate only the function definitions (`name <- function ...`) of the chunk that
# follows the "# Custom functions" heading, so no data is loaded and nothing runs.
mySourceRmdFunctions <- function(in.rmd, in.heading = "# Custom functions", in.env = globalenv()) {
  loc_l   <- readLines(in.rmd)
  loc_h   <- which(loc_l == in.heading)[1]
  loc_beg <- loc_h + which(grepl("^```\\{r", loc_l[-seq_len(loc_h)]))[1]
  loc_end <- loc_beg + which(grepl("^```\\s*$", loc_l[-seq_len(loc_beg)]))[1]
  loc_ex  <- parse(text = loc_l[(loc_beg + 1):(loc_end - 1)])
  loc_n   <- 0L
  for (e in loc_ex) {
    if (is.call(e) && as.character(e[[1]]) %in% c("<-", "=") &&
        is.call(e[[3]]) && identical(e[[3]][[1]], as.name("function"))) {
      eval(e, in.env); loc_n <- loc_n + 1L
    }
  }
  loc_n
}
n_fun <- mySourceRmdFunctions(l_par$rmd)

sink(file.path(s_dest, "icx_per_plate_report.txt"), split = TRUE)
cat(sprintf("Sourced %d functions from %s\n", n_fun, l_par$rmd))
stopifnot("in.keep.plate" %in% names(formals(myPrepFitData)))

# ---- helpers ----

# The two doses bracketing the ICx, mirroring myThreshMetric exactly (median per
# dose, relative level, first above->below crossing). NA unless interpolated.
myIcxBracket <- function(in.dt, in.resp.col, in.nplateau = 2, in.upper = 1) {
  d <- data.table(dose = in.dt$conc, resp = in.dt[[in.resp.col]])
  d <- d[is.finite(dose) & is.finite(resp) & dose > 0][, .(resp = median(resp)), by = dose][order(dose)]
  if (nrow(d) < 2) return(c(NA_real_, NA_real_))
  loc_floor <- median(d[.N - seq_len(min(in.nplateau, nrow(d))) + 1]$resp)
  loc_level <- (in.upper + loc_floor) / 2
  above <- d$resp >= loc_level
  below <- d$resp <  loc_level
  if (all(above) || all(below)) return(c(NA_real_, NA_real_))
  loc_cross <- which(above[-nrow(d)] & below[-1])[1]
  if (is.na(loc_cross)) return(c(NA_real_, NA_real_))
  d$dose[c(loc_cross, loc_cross + 1)]
}

# Replicate envelope at the pooled level (the range shown in the tables, decided
# 2026-11-26): at each dose the lowest and the highest response over plates; the
# dose where each crosses the pooled ICx's level gives the low and high end. The
# median curve lies between them at every dose and all three share one level, so
# the range contains the pooled ICx (checked in 05-potency-table.R). Unlike the
# per-plate range it keeps plates that never cross on their own: a lower curve
# already below the level at the lowest dose gives "lt_bottom" (shown as "< lowest
# dose"), even if it rises and crosses again later; an upper curve that never
# crosses gives "gt_top" (shown as "> top dose"). env_lo / env_hi hold those doses.
myEnvelope <- function(in.dt, in.resp.col, in.level) {
  if (!is.finite(in.level))
    return(list(env_lo = NA_real_, env_lo_type = NA_character_,
                env_hi = NA_real_, env_hi_type = NA_character_))
  d <- data.table(conc = in.dt$conc, resp = in.dt[[in.resp.col]])
  d <- d[is.finite(conc) & is.finite(resp) & conc > 0]
  myOne <- function(in.fun) {
    e <- d[, .(resp = in.fun(resp)), by = conc][order(conc)]
    if (e$resp[1] < in.level) return(list(e$conc[1], "lt_bottom"))
    r <- myThreshMetric(e, "conc", "resp", in.level = in.level)
    if (r$icx_type == "gt_top") return(list(e[.N, conc], "gt_top"))
    list(r$icx_dose, r$icx_type)
  }
  lo <- myOne(min); hi <- myOne(max)
  list(env_lo = lo[[1]], env_lo_type = lo[[2]], env_hi = hi[[1]], env_hi_type = hi[[2]])
}

myThrRow <- function(in.thr) {
  data.table(icx = in.thr$icx_dose, icx_type = in.thr$icx_type,
             icx_level = in.thr$icx_level, floor = in.thr$resp_floor,
             top_dose = in.thr$top_dose)
}

# ---- per cell line ----

l_long <- list(); l_dose <- list()

for (ii_cell in l_par$cells) {

  cat(sprintf("\n== %s ==\n", ii_cell))
  s_tmp  <- file.path(l_dirs$raw, ii_cell)
  l_scf  <- list.files(s_tmp, pattern = "dataSingleCell.csv.gz", full.names = TRUE, recursive = TRUE)
  v_plates <- basename(dirname(dirname(dirname(l_scf))))   # <cell>/<plate>/cp.out/output-data/

  # identical to the Rmd's "Read data" chunk
  l_dat <- lapply(l_scf, myLoadData)
  l_dat <- lapply(l_dat, myCalcNPI)
  names(l_dat) <- v_plates
  l_dat <- lapply(l_dat, function(x) x[!(comp == "blank")])

  comps <- sort(unique(unlist(lapply(l_dat, function(x) x[well.type == "compound", unique(comp)]))))
  cat(length(v_plates), "plates,", length(comps), "compounds\n")

  # median cells per DMSO well, per plate and readout (cells with a finite npi,
  # i.e. counted the same way as ncells in myPrepFitData)
  dat_dmso <- rbindlist(lapply(v_plates, function(pl) rbindlist(lapply(l_par$readouts, function(ro) {
    loc_v <- sprintf("npi_%s", ro)
    data.table(plate = pl, readout = ro,
               dmso = l_dat[[pl]][well.type == "neg", .(n = sum(!is.na(get(loc_v)))),
                                  by = Image_Metadata_Well][, median(n)])
  }))))

  for (ii_comp in comps) {
    for (ii_ro in l_par$readouts) {

      loc_plot <- rbindlist(suppressWarnings(lapply(l_dat, myPrepPlotData, ii_comp, ii_ro)),
                            idcol = "plate")
      loc_fit  <- myPrepFitData(loc_plot, ii_ro, in.keep.plate = TRUE)
      loc_resp <- sprintf("npi_%s", ii_ro)

      # all doses: exactly what the fits CSV holds (Rmd calls it with defaults)
      loc_all <- myThrRow(myThreshMetric(loc_fit, "conc", loc_resp))

      # doses whose cells were lost
      loc_dose <- merge(loc_fit[, .(plate, conc, ncells)], dat_dmso[readout == ii_ro, .(plate, dmso)],
                        by = "plate")[, .(med_log2_cells = median(log2(ncells / dmso))), by = conc]
      loc_dose[, viable := med_log2_cells >= l_par$loss_log2]
      loc_fit_v <- loc_fit[conc %in% loc_dose[viable == TRUE, conc]]
      loc_v     <- myThrRow(myThreshMetric(loc_fit_v, "conc", loc_resp))
      loc_lost  <- loc_dose[, any(!viable)]
      loc_use_v <- switch(l_par$lost_dose_mode,
                          none    = FALSE,
                          all     = loc_lost,
                          rebound = loc_lost && isTRUE(loc_all$floor >= l_par$eff_gttop) &&
                                    isTRUE(loc_v$floor < l_par$eff_gttop))
      # informational: 50 % inhibition is reached only at doses whose cells were lost
      loc_only_lost <- loc_lost && isTRUE(loc_all$floor < l_par$eff_gttop) &&
                       !isTRUE(loc_v$floor < l_par$eff_gttop)
      loc_dose[, use_viable := loc_use_v]
      l_dose[[length(l_dose) + 1L]] <- cbind(data.table(cell_line = ii_cell, comp = ii_comp,
                                                        readout = ii_ro), loc_dose)
      if (loc_use_v) loc_fit <- loc_fit_v

      # pooled, on the doses used
      loc_pool <- myThrRow(myThreshMetric(loc_fit, "conc", loc_resp))
      loc_br   <- myIcxBracket(loc_fit, loc_resp)
      loc_pool[, `:=`(plate = "pooled", bracket_lo = loc_br[1], bracket_hi = loc_br[2],
                      icx_all = loc_all$icx, icx_type_all = loc_all$icx_type,
                      floor_all = loc_all$floor, top_dose_all = loc_all$top_dose,
                      n_doses_lost = loc_dose[, sum(!viable)],
                      floor_viable = loc_v$floor, icx_viable = loc_v$icx, icx_type_viable = loc_v$icx_type,
                      used_viable_doses = loc_use_v, inhibition_only_at_lost_doses = loc_only_lost)]
      loc_env  <- myEnvelope(loc_fit, loc_resp, loc_pool$icx_level)
      loc_pool[, names(loc_env) := loc_env]

      # per plate: own floor, own level (fully separate run)
      loc_pp <- loc_fit[, myThrRow(myThreshMetric(.SD, "conc", loc_resp)), by = plate]

      # per plate at the POOLED level: crossing scatter only, floor held fixed
      loc_pf <- loc_fit[, {
        if (is.finite(loc_pool$icx_level)) {
          r <- myThreshMetric(.SD, "conc", loc_resp, in.level = loc_pool$icx_level)
          .(icx_fixlev = r$icx_dose, icx_type_fixlev = r$icx_type)
        } else .(icx_fixlev = NA_real_, icx_type_fixlev = "none")
      }, by = plate]
      loc_pp <- merge(loc_pp, loc_pf, by = "plate")

      l_long[[length(l_long) + 1L]] <-
        cbind(data.table(cell_line = ii_cell, comp = ii_comp, readout = ii_ro),
              rbind(loc_pool, loc_pp, fill = TRUE))
    }
  }
  rm(l_dat); invisible(gc())
}

dat_long <- rbindlist(l_long, fill = TRUE)
dat_long[, rep := fifelse(plate == "pooled", "pooled", sub("^210607(R[0-9]).*$", "\\1", plate))]

# ---- check: pooled ICx reproduces the fits CSVs ----

s_fits <- file.path(path.expand(l_par$dir_core), "output-data")
dat_csv <- rbindlist(lapply(l_par$cells, function(cc) rbindlist(lapply(l_par$readouts, function(rr) {
  f <- file.path(s_fits, sprintf("output-data-%s", cc), sprintf("fits_%s_%s.csv", cc, rr))
  fread(f, colClasses = list(character = "comp"))[, .(cell_line = cc, comp, readout = rr,
                                                     thr_icx_dose, thr_icx_type)]
}))))
dat_chk <- merge(dat_long[rep == "pooled"], dat_csv, by = c("cell_line", "comp", "readout"), all = TRUE)
cat(sprintf("\nAll-dose pooled ICx vs fits CSV: %d rows; type agrees %d; value agrees (4 signif) %d of %d finite\n",
            nrow(dat_chk), dat_chk[, sum(icx_type_all == thr_icx_type, na.rm = TRUE)],
            dat_chk[is.finite(thr_icx_dose), sum(abs(icx_all / thr_icx_dose - 1) < 1e-3, na.rm = TRUE)],
            dat_chk[is.finite(thr_icx_dose), .N]))
dat_dose <- rbindlist(l_dose)
cat(sprintf("Lost doses (median log2 cells vs DMSO < %g): entries with >= 1 lost dose %d of %d; mode '%s': metrics on surviving doses for %d entries; inhibition only at lost doses: %d entries\n",
            l_par$loss_log2, dat_dose[, any(!viable), by = .(cell_line, comp, readout)][, sum(V1)],
            uniqueN(dat_dose[, .(cell_line, comp, readout)]), l_par$lost_dose_mode,
            dat_long[rep == "pooled", sum(used_viable_doses)],
            dat_long[rep == "pooled", sum(inhibition_only_at_lost_doses)]))
print(dat_long[rep == "pooled" & used_viable_doses == TRUE,
               .(cell_line, comp, readout, floor_all = signif(floor_all, 3), floor_used = signif(floor, 3),
                 icx_all = signif(icx_all, 3), icx_type_all, icx_used = signif(icx, 3), icx_type)])
fwrite(dat_dose[, .(cell_line, comp, readout, conc, med_log2_cells = signif(med_log2_cells, 4), viable, use_viable)],
       file.path(s_dest, "viable_doses.csv"))
cat("Bracket contains pooled ICx (interpolated rows):",
    dat_chk[icx_type == "interpolated", sum(icx >= bracket_lo & icx <= bracket_hi)], "of",
    dat_chk[icx_type == "interpolated", .N], "\n")

# ---- wide summary ----

dat_pp <- dat_long[rep != "pooled"]
dat_pp[, ok := icx_type == "interpolated" & is.finite(icx)]
dat_pp[, ok_fix := icx_type_fixlev == "interpolated" & is.finite(icx_fixlev)]

dat_sum <- dat_pp[, .(
  n_plates              = .N,
  n_plates_interpolated = sum(ok),
  icx_plate_gmean       = if (any(ok)) exp(mean(log(icx[ok]))) else NA_real_,
  icx_plate_min         = if (any(ok)) min(icx[ok]) else NA_real_,
  icx_plate_max         = if (any(ok)) max(icx[ok]) else NA_real_,
  pic50_plate_mean      = if (any(ok)) mean(6 - log10(icx[ok])) else NA_real_,
  pic50_plate_sd        = if (sum(ok) >= 2) sd(6 - log10(icx[ok])) else NA_real_,
  n_plates_interp_fixlev = sum(ok_fix),
  icx_fixlev_min        = if (any(ok_fix)) min(icx_fixlev[ok_fix]) else NA_real_,
  icx_fixlev_max        = if (any(ok_fix)) max(icx_fixlev[ok_fix]) else NA_real_
), by = .(cell_line, comp, readout)]
dat_sum[, icx_plate_fold := icx_plate_max / icx_plate_min]
dat_sum[, icx_fixlev_fold := icx_fixlev_max / icx_fixlev_min]

dat_w <- dcast(dat_pp, cell_line + comp + readout ~ rep, value.var = c("icx", "icx_type", "floor"))
dat_pool <- dat_long[rep == "pooled", .(cell_line, comp, readout, icx_pooled = icx,
                                       icx_pooled_type = icx_type, icx_level = icx_level,
                                       floor_pooled = floor, top_dose_viable = top_dose,
                                       env_lo, env_lo_type, env_hi, env_hi_type,
                                       bracket_lo, bracket_hi, n_doses_lost,
                                       icx_all, icx_type_all, floor_all, top_dose_all,
                                       floor_viable, icx_viable, icx_type_viable,
                                       used_viable_doses, inhibition_only_at_lost_doses)]
dat_out <- Reduce(function(a, b) merge(a, b, by = c("cell_line", "comp", "readout")),
                  list(dat_pool, dat_sum, dat_w))

dat_out[, pooled_in_plate_range := icx_pooled_type == "interpolated" & n_plates_interpolated >= 2 &
          icx_pooled >= icx_plate_min * (1 - 1e-9) & icx_pooled <= icx_plate_max * (1 + 1e-9)]
dat_out[, env_fold := env_hi / env_lo]   # with a censored end, the fold to that bound

dat_out[icx_pooled_type == "interpolated" & n_plates_interpolated >= 2,
        display_pic50 := sprintf("%.2f ± %.2f", 6 - log10(icx_pooled), pic50_plate_sd)]

setorder(dat_out, comp, cell_line, readout)
v_num <- names(dat_out)[sapply(dat_out, is.double)]
dat_out[, (v_num) := lapply(.SD, signif, 4), .SDcols = v_num]
fwrite(dat_out, file.path(s_dest, "icx_per_plate.csv"))
fwrite(dat_long[, .(cell_line, comp, readout, plate, rep, icx = signif(icx, 4), icx_type,
                    icx_level = signif(icx_level, 4), floor = signif(floor, 4), top_dose,
                    icx_fixlev = signif(icx_fixlev, 4), icx_type_fixlev,
                    bracket_lo = signif(bracket_lo, 4), bracket_hi = signif(bracket_hi, 4))],
       file.path(s_dest, "icx_per_plate_long.csv"))

# ---- report, against the interp entries of potency_table.csv ----

# The report needs potency_table.csv from 05-potency-table.R (which in turn
# reads this script's icx_per_plate.csv). On a first run it is skipped.
s_pot <- file.path(s_dest, "potency_table.csv")
if (!file.exists(s_pot)) {
  cat("\npotency_table.csv not found; run 05-potency-table.R, then this again for the report.\n")
  sink(); writeLines(capture.output(sessionInfo()), file.path(s_dest, "sessionInfo.txt")); quit(save = "no")
}
dat_pot <- fread(s_pot, colClasses = list(character = "comp"))
dat_rep <- merge(dat_pot[estimate_type == "interp", .(cell_line, comp, readout, rule_applied,
                                                     display, in_tableS8)],
                 dat_out, by = c("cell_line", "comp", "readout"))
cat("\n==== Interp entries of potency_table (n =", nrow(dat_rep), ") ====\n")
cat("Plates interpolating (own level):\n"); print(table(dat_rep$n_plates_interpolated))
cat("Plates interpolating (pooled level):\n"); print(table(dat_rep$n_plates_interp_fixlev))
cat("Per-plate fold range (max/min), own level, n>=2:\n")
print(round(quantile(dat_rep$icx_plate_fold, c(0, .25, .5, .75, .9, 1), na.rm = TRUE), 2))
cat("Per-plate fold range, pooled level, n>=2:\n")
print(round(quantile(dat_rep$icx_fixlev_fold, c(0, .25, .5, .75, .9, 1), na.rm = TRUE), 2))
cat("pIC50 SD across plates (own level):\n")
print(round(quantile(dat_rep$pic50_plate_sd, c(0, .25, .5, .75, .9, 1), na.rm = TRUE), 3))
cat("Pooled ICx inside the per-plate min-max (n>=2):",
    dat_rep[n_plates_interpolated >= 2, sum(pooled_in_plate_range)], "of",
    dat_rep[n_plates_interpolated >= 2, .N], "(the per-plate range is no longer shown; see the envelope)\n")

cat("\nReplicate envelope at the pooled level (the range shown in the tables):\n")
cat("  low end: ");  print(table(dat_rep$env_lo_type))
cat("  high end: "); print(table(dat_rep$env_hi_type))
cat("  pooled ICx inside the envelope:",
    dat_rep[(env_lo_type == "lt_bottom" | env_lo <= icx_pooled * (1 + 1e-9)) &
            (env_hi_type == "gt_top"   | env_hi >= icx_pooled * (1 - 1e-9)), .N], "of", nrow(dat_rep), "\n")
cat("  fold width (both ends interpolated), median by cell line, envelope vs per-plate:\n")
print(dat_rep[env_lo_type == "interpolated" & env_hi_type == "interpolated",
              .(n = .N, envelope = round(median(env_fold), 2),
                per_plate = round(median(icx_plate_fold, na.rm = TRUE), 2)), by = cell_line])

cat("\nWhy plates fail to interpolate (own level), interp entries:\n")
print(table(merge(dat_rep[, .(cell_line, comp, readout)], dat_pp,
                  by = c("cell_line", "comp", "readout"))[ok == FALSE, icx_type]))

cat("\nExamples (Table S8 interp entries):\n")
options(width = 200)
print(dat_rep[in_tableS8 == TRUE][order(comp, cell_line, readout),
              .(comp, cell_line, readout, display, n = n_plates_interpolated,
                R1 = signif(icx_R1, 3), R2 = signif(icx_R2, 3), R3 = signif(icx_R3, 3),
                fold = round(icx_plate_fold, 2), env_fold = round(env_fold, 2), display_pic50)])

sink()
writeLines(capture.output(sessionInfo()), file.path(s_dest, "sessionInfo.txt"))
