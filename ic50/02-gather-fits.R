#!/usr/bin/env Rscript
#
# Gather the per-cell-line fit tables written by 01-fit-dose-response.Rmd into one
# long table.
#
# 01-fit-dose-response.Rmd handles ONE cell line per render (l_par$cell_line) and
# writes output-data/output-data-<cell>/fits_<cell>_<readout>.csv. Run it once per
# cell line, then run this to combine whatever is on disk.
#
#   Rscript 02-gather-fits.R
#
# Writes output-data-pooled/fits_allcells.csv, one row per cell line x compound x
# readout, plus the two wide views alongside it, and one overview figure into
# output-plots-pooled/.

suppressMessages(library(data.table))
suppressMessages(library(ggplot2))
suppressMessages(library(ggpubr))

source("../config.R")   # l_dirs: project paths

l_par <- list(
  dir_core  = l_dirs$ic50,
  dir_in    = "output-data",          # holds the per-cell-line output-data-<cell>/
  dir_out   = "output-data-pooled",   # the combined tables land here
  dir_plot  = "output-plots-pooled",  # the overview figure lands here
  readouts  = c("erk", "akt"),
  out_name  = "fits_allcells.csv",
  wide_name = "nontoxic_bycellline.csv",
  all_name  = "all_bycellline.csv",
  plot_name = "screen-overview.pdf"
)

s_root <- file.path(path.expand(l_par$dir_core), l_par$dir_in)
s_dest <- file.path(path.expand(l_par$dir_core), l_par$dir_out)
s_plot <- file.path(path.expand(l_par$dir_core), l_par$dir_plot)

for (loc_d in c(s_dest, s_plot)) {
  if (!dir.exists(loc_d)) stop(sprintf("Output directory '%s' does not exist.", loc_d))
}

# Cell lines come from the output directories, so the set follows whatever has
# actually been run rather than a hard-coded list.
v_dirs  <- list.dirs(s_root, full.names = FALSE, recursive = FALSE)
v_cells <- sort(sub("^output-data-", "", grep("^output-data-", v_dirs, value = TRUE)))

if (!length(v_cells)) stop(sprintf("No output-data-* directories under '%s'.", s_root))

# Read one fits CSV, or report why it is not there.
# The filename is built explicitly from cell line + readout rather than globbed,
# so the legacy per-series files (fits_<cell>-40_erk.csv, written back when
# s_batch existed) are not picked up.
myReadFits <- function(in.cell, in.readout, in.root) {
  
  loc_file <- file.path(in.root,
                        sprintf("output-data-%s", in.cell),
                        sprintf("fits_%s_%s.csv", in.cell, in.readout))
  
  if (!file.exists(loc_file)) {
    message(sprintf("  %-10s %-3s  MISSING   %s", in.cell, in.readout, basename(loc_file)))
    return(NULL)
  }
  
  loc_dt <- fread(loc_file)
  message(sprintf("  %-10s %-3s  %4d rows  written %s",
                  in.cell, in.readout, nrow(loc_dt),
                  format(file.mtime(loc_file), "%Y-%m-%d %H:%M")))
  
  # The filename is authoritative for the readout: the loop passes "ERK"/"AKT"
  # to myDRfitRow while the rest of the codebase uses lowercase, so the column
  # as written disagrees with the house convention.
  loc_dt[, `:=`(cell_line = in.cell,
                readout   = in.readout)]
  
  setcolorder(loc_dt, c("cell_line", "comp", "readout"))
  loc_dt[]
}

# One row per compound, columns spanning cell lines.
#
# in.mask.toxic = TRUE  -> the curated view: keep only compounds non-toxic in at
#   least one cell line, and in the cell lines where a compound IS cytotoxic write
#   status "toxic" with the estimates suppressed. Three states stay
#   distinguishable, two of them blank cells:
#     compound not tested there  -> every field blank
#     tested but cytotoxic       -> status "toxic", estimates blank
#     tested and usable          -> status + whichever estimates hold
#
# in.mask.toxic = FALSE -> the complete record: every compound, the real fit
#   status everywhere, estimates written whether or not the compound was toxic,
#   plus a <cell>_toxic column per cell line so the contaminated ones are still
#   identifiable. Blank then means only one thing: not tested in that cell line.
#
# ed50 and its CI are emitted only for a reportable fit, and icx only where it was
# actually interpolated (not censored past the top dose): a non-reportable ED50
# can sit far outside the tested range — 101895/akt fits 209 uM on a 40 uM series.
# See the potency fallback in 01-fit-dose-response.Rmd.
#
# NOTE the SE column is named ed50_se_log because for a log fit drc's ED50 standard
# error stays on the LOG scale while the estimate and CI bounds are exponentiated
# back. It is not in uM and must not be compared against ed50 directly; the CI
# bounds are the interpretable spread.
myWide <- function(in.dt, in.readouts, in.mask.toxic = TRUE) {
  
  loc_dt <- copy(in.dt)
  
  for (loc_col in c("comp", "cell_line", "readout", "status", "toxic", "reportable",
                    "ed50", "ed50_se", "ed50_se_scale", "ed50_lower", "ed50_upper",
                    "thr_icx_dose", "thr_icx_type")) {
    if (!loc_col %in% names(loc_dt))
      stop(sprintf("Column '%s' missing; re-render the cell lines with the current Rmd.", loc_col))
  }
  
  loc_scale <- setdiff(unique(loc_dt$ed50_se_scale), NA)
  if (length(loc_scale) && !identical(loc_scale, "log"))
    warning("ed50_se is not uniformly on the log scale (", paste(loc_scale, collapse = "/"),
            "); the ed50_se_log column name is then misleading.", call. = FALSE)
  
  if (in.mask.toxic) {
    # a compound cytotoxic everywhere it was tested is dropped altogether
    loc_dt <- loc_dt[comp %in% loc_dt[toxic %in% FALSE, unique(comp)]]
    if (!nrow(loc_dt)) stop("No compound is non-toxic in any cell line.")
  }
  
  # gate: which rows may carry estimates at all
  loc_dt[, v_show := if (in.mask.toxic) toxic %in% FALSE else TRUE]
  
  loc_dt[, `:=`(
    v_status     = fifelse(in.mask.toxic & toxic %in% TRUE, "toxic", status),
    v_ed50       = fifelse(v_show & reportable %in% TRUE, signif(ed50, 4),       NA_real_),
    v_ed50_lo    = fifelse(v_show & reportable %in% TRUE, signif(ed50_lower, 4), NA_real_),
    v_ed50_hi    = fifelse(v_show & reportable %in% TRUE, signif(ed50_upper, 4), NA_real_),
    v_ed50_selog = fifelse(v_show & reportable %in% TRUE, signif(ed50_se, 4),    NA_real_),
    v_icx        = fifelse(v_show & thr_icx_type == "interpolated",
                           signif(thr_icx_dose, 4), NA_real_)
  )]
  
  v_fields <- c("status", "ed50", "ed50_lo", "ed50_hi", "ed50_se_log", "icx")
  loc_w <- dcast(loc_dt, comp ~ cell_line + readout,
                 value.var = c("v_status", "v_ed50", "v_ed50_lo", "v_ed50_hi",
                               "v_ed50_selog", "v_icx"), sep = "_")
  
  # dcast yields v_<field>_<cell>_<readout>; read better as <cell>_<readout>_<field>
  setnames(loc_w, names(loc_w),
           sub("^v_ed50_selog_(.*)$", "\\1_ed50_se_log", names(loc_w)))
  setnames(loc_w, names(loc_w),
           sub("^v_(status|ed50|ed50_lo|ed50_hi|icx)_(.*)$", "\\2_\\1", names(loc_w)))
  
  loc_cells <- sort(unique(loc_dt$cell_line))
  
  # toxicity is per compound x cell line, not per readout, so it gets one column
  # per cell line rather than one per cell line x readout
  if (!in.mask.toxic) {
    loc_tox <- dcast(unique(loc_dt[, .(comp, cell_line, toxic)]),
                     comp ~ cell_line, value.var = "toxic")
    setnames(loc_tox, setdiff(names(loc_tox), "comp"),
             paste0(setdiff(names(loc_tox), "comp"), "_toxic"))
    loc_w <- merge(loc_w, loc_tox, by = "comp", all.x = TRUE)
  }
  
  loc_order <- c("comp", unlist(lapply(loc_cells, function(cl) c(
    if (!in.mask.toxic) paste0(cl, "_toxic"),
    unlist(lapply(in.readouts, function(ro) paste(cl, ro, v_fields, sep = "_")))))))
  setcolorder(loc_w, intersect(loc_order, names(loc_w)))
  
  setorder(loc_w, comp)
  loc_w[]
}

message("Reading fit tables under ", s_root, ":")
l_fits <- unlist(lapply(v_cells,
                        function(cc) lapply(l_par$readouts,
                                            function(ro) myReadFits(cc, ro, s_root))),
                 recursive = FALSE)
l_fits <- Filter(Negate(is.null), l_fits)

if (!length(l_fits)) stop("Nothing to gather: no fits_<cell>_<readout>.csv found. ",
                          "Run the '# Loop over compounds' section of 01-fit-dose-response.Rmd first.")

# Column sets can differ if a cell line was rendered with an older version of the
# Rmd. Say so loudly rather than silently filling the gaps.
l_names <- lapply(l_fits, names)
if (length(unique(l_names)) > 1L) {
  loc_all <- Reduce(union, l_names)
  loc_com <- Reduce(intersect, l_names)
  warning(sprintf(paste0("Fit tables do not share a schema; filling with NA.\n",
                         "  columns missing from at least one table: %s\n",
                         "  re-render the affected cell lines to make them comparable."),
                  paste(setdiff(loc_all, loc_com), collapse = ", ")),
          call. = FALSE)
}

dat_all <- rbindlist(l_fits, use.names = TRUE, fill = TRUE)
setkey(dat_all, cell_line, comp, readout)

s_out <- file.path(s_dest, l_par$out_name)
fwrite(dat_all, s_out)

message("\nGathered ", nrow(dat_all), " rows x ", ncol(dat_all), " columns -> ", s_out)
message("\nrows per cell line x readout:")
print(dcast(dat_all[, .N, by = .(cell_line, readout)], cell_line ~ readout, value.var = "N", fill = 0))

if ("status" %in% names(dat_all)) {
  message("\nstatus per cell line:")
  print(dcast(dat_all[, .N, by = .(cell_line, status)], cell_line ~ status, value.var = "N", fill = 0))
}
if (all(c("toxic", "potency_source") %in% names(dat_all))) {
  message("\nnon-toxic compounds with a usable potency, per cell line x readout:")
  print(dcast(dat_all[toxic == FALSE & is.finite(potency), .N, by = .(cell_line, readout)],
              cell_line ~ readout, value.var = "N", fill = 0))
}

# ---- wide views: the curated non-toxic one, and the complete record ----
dat_wide <- myWide(dat_all, l_par$readouts, in.mask.toxic = TRUE)
s_wide   <- file.path(s_dest, l_par$wide_name)
fwrite(dat_wide, s_wide, na = "")   # blank, not "NA", for untested / toxic cells

message("\nNon-toxic compounds: ", nrow(dat_wide), " rows x ", ncol(dat_wide),
        " columns -> ", s_wide)
message("  (a compound cytotoxic in every cell line it was tested in is dropped;\n",
        "   'toxic' in a status column means tested there but not usable, an empty\n",
        "   status column means not tested there at all)")

dat_wide_all <- myWide(dat_all, l_par$readouts, in.mask.toxic = FALSE)
s_wide_all   <- file.path(s_dest, l_par$all_name)
fwrite(dat_wide_all, s_wide_all, na = "")

message("\nAll compounds     : ", nrow(dat_wide_all), " rows x ", ncol(dat_wide_all),
        " columns -> ", s_wide_all)
message("  (nothing suppressed; <cell>_toxic flags the contaminated ones, and a\n",
        "   blank means only that the compound was not tested in that cell line)")

v_stat <- grep("_status$", names(dat_wide), value = TRUE)
message("\nper cell line x readout: usable / toxic / not tested")
print(rbindlist(lapply(v_stat, function(cn) {
  loc_v <- dat_wide[[cn]]
  data.table(column     = cn,
             usable     = sum(!is.na(loc_v) & loc_v != "toxic"),
             toxic      = sum(loc_v %in% "toxic"),
             not_tested = sum(is.na(loc_v)))
})))

# ---- overview figure -------------------------------------------------------
# Two panels, one job each: how the fits behaved (A) and how many compounds each
# cell line actually contributes (B). Both draw the summaries printed above and
# compute nothing new, so the figure cannot drift from the tables.

# The status ladder from myDRfitRow, best to worst, plus the fit_failed row the
# NULL-fit branch emits. The levels are fixed here rather than read off the data
# so a status keeps its place on the axis whether or not it occurs in this run.
v_status <- c("ok", "imprecise_ed50", "lack_of_fit", "under_identified",
              "degenerate", "not_converged", "fit_failed")

# Panel A carries identity on the axis, not in colour, so one series colour does.
# Panel B stacks three states, and there hue is the encoding: blue/red clear the
# CVD gates (worst pair dE 10.2), and "not tested" is deliberately the one
# desaturated slot — it marks an absence, so it should recede rather than read as
# a third finding.
s_surface <- "#fcfcfb"   # panel ground; also the gap colour between stacked segments
s_ink     <- "#52514e"
s_series  <- "#2a78d6"
v_cov     <- c("usable", "toxic", "not tested")
v_cov_col <- c("usable" = "#2a78d6", "toxic" = "#d03b3b", "not tested" = "#8f8e88")

myThemeOverview <- function(in.base = 9) {
  theme_minimal(base_size = in.base) +
    theme(panel.grid.minor   = element_blank(),
          panel.grid.major.y = element_blank(),
          panel.grid.major.x = element_line(linewidth = .25, colour = "#e6e5e1"),
          plot.background    = element_rect(fill = s_surface, colour = NA),
          strip.text         = element_text(face = "bold", colour = s_ink),
          axis.text          = element_text(colour = s_ink),
          plot.title         = element_text(face = "bold", colour = "#0b0b0b"),
          plot.subtitle      = element_text(colour = s_ink),
          legend.position    = "bottom",
          legend.title       = element_blank())
}

# -- A: fit status, one small multiple per cell line x readout
dat_p_status <- dat_all[, .N, by = .(cell_line, readout, status)]
# rev() because a discrete y axis builds from the bottom: best status on top.
dat_p_status[, status := factor(status, levels = rev(v_status))]

if (anyNA(dat_p_status$status)) {
  warning(sprintf("Status values not in the known ladder, dropped from the figure: %s",
                  paste(setdiff(dat_all$status, v_status), collapse = ", ")), call. = FALSE)
}

p_status <- ggplot(dat_p_status[!is.na(status)], aes(x = N, y = status)) +
  geom_col(fill = s_series, width = .68) +
  geom_text(aes(label = N), hjust = -.3, size = 2.4, colour = s_ink) +
  facet_grid(readout ~ cell_line) +
  scale_x_continuous(expand = expansion(mult = c(0, .22))) +
  scale_y_discrete(drop = FALSE) +
  labs(title = "A  Fit status",
       subtitle = "compounds per cell line x readout; ok and imprecise_ed50 are the reportable pair",
       x = NULL, y = NULL) +
  myThemeOverview()

# -- B: compound coverage, per cell line over every compound in the screen.
# Toxicity is per compound x cell line, not per readout, so this panel does not
# split by readout. The universe is every compound seen anywhere, which is what
# makes "not tested" mean the plate layouts, not a missing fit.
dat_cov <- CJ(cell_line = sort(unique(dat_all$cell_line)),
              comp      = sort(unique(dat_all$comp)))

dat_seen <- unique(dat_all[, .(cell_line, comp, toxic)])
dat_seen[, tested := TRUE]

dat_cov <- merge(dat_cov, dat_seen, by = c("cell_line", "comp"), all.x = TRUE)

# toxic is NA for a compound absent from dat_tox even though it was tested, so
# presence is read from `tested`, never from is.na(toxic).
if (nrow(dat_cov[tested %in% TRUE & is.na(toxic)])) {
  message("\nNote: ", nrow(dat_cov[tested %in% TRUE & is.na(toxic)]),
          " tested compound x cell line pairs have no toxicity call and are ",
          "counted as usable in panel B.")
}

dat_cov[, coverage := fifelse(!(tested %in% TRUE), "not tested",
                       fifelse(toxic %in% TRUE,    "toxic", "usable"))]

dat_p_cov <- dat_cov[, .N, by = .(cell_line, coverage)]
dat_p_cov[, coverage := factor(coverage, levels = v_cov)]

p_cov <- ggplot(dat_p_cov, aes(x = N, y = cell_line, fill = coverage)) +
  geom_col(width = .6, colour = s_surface, linewidth = .5,
           position = position_stack(reverse = TRUE)) +
  geom_text(data = dat_p_cov[N > 0], aes(label = N),
            position = position_stack(vjust = .5, reverse = TRUE),
            size = 2.4, colour = "#ffffff") +
  scale_fill_manual(values = v_cov_col, breaks = v_cov, drop = FALSE) +
  scale_x_continuous(expand = expansion(mult = c(0, .02))) +
  labs(title = "B  Compound coverage",
       subtitle = sprintf("all %d compounds in the screen; usable = tested and not cytotoxic",
                          uniqueN(dat_all$comp)),
       x = NULL, y = NULL) +
  myThemeOverview()

p_all <- ggarrange(p_status, p_cov, ncol = 1, heights = c(1.9, 1))

s_fig <- file.path(s_plot, l_par$plot_name)
ggsave(s_fig, p_all, width = 9, height = 7.5, bg = s_surface)

message("\nOverview figure -> ", s_fig)
