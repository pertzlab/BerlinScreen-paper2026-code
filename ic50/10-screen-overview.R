#!/usr/bin/env Rscript
#
# Supplementary Figure S4 (screen overview).
#
#   Rscript 10-screen-overview.R   (after 02-gather-fits.R; reads only)
#
# Panels A (fit status) and B (compound coverage) are 02-gather-fits.R's own: its
# "overview figure" section is evaluated here on output-data-pooled/fits_allcells.csv,
# not copied, so they cannot drift from output-plots-pooled/screen-overview.pdf. Only
# A's subtitle is replaced, and the layout follows the manuscript.
#
# Panel C: how each value in Supplementary Table S8 (inputs/table_S8_reviewed.csv, the
# values after the authors' manual review) was obtained, per cell line x readout, read
# from the printed string: "1.64 (1.2–2.2)" fit, "0.059* (...)" threshold, "**" manual
# review, "> x" not reached, "no effect". n.t. entries are left out.
#
# Writes output-plots-potency/figure-S4-screen-overview.pdf.

suppressMessages(library(data.table))
suppressMessages(library(ggplot2))
suppressMessages(library(ggpubr))

source("../config.R")   # l_dirs: project paths

l_par <- list(
  dir_core   = l_dirs$ic50,
  fits       = "output-data-pooled/fits_allcells.csv",
  s8         = file.path(l_dirs$inputs, "table_S8_reviewed.csv"),
  dir_plot   = "output-plots-potency",
  plot_name  = "figure-S4-screen-overview.pdf",
  gather     = "02-gather-fits.R"            # panels A and B
)

s_core <- path.expand(l_par$dir_core)
for (f in c(file.path(s_core, l_par$fits), l_par$s8, l_par$gather))
  if (!file.exists(f)) stop("Missing ", f)
s_plot <- file.path(s_core, l_par$dir_plot)
if (!dir.exists(s_plot)) stop(sprintf("Output directory '%s' does not exist.", s_plot))

# ---- panels A and B: 02-gather-fits.R's figure section on the gathered table ----
dat_all <- fread(file.path(s_core, l_par$fits))

loc_l   <- readLines(l_par$gather)
loc_beg <- grep("^# ---- overview figure", loc_l)
loc_end <- grep("^p_all <-", loc_l)
if (length(loc_beg) != 1L || length(loc_end) != 1L || loc_end <= loc_beg)
  stop("Cannot locate the overview-figure section in ", l_par$gather)
eval(parse(text = loc_l[loc_beg:(loc_end - 1L)]), globalenv())
for (o in c("p_status", "p_cov", "myThemeOverview", "s_series", "s_ink", "s_surface"))
  if (!exists(o)) stop(sprintf("%s did not define '%s'", l_par$gather, o))

p_status <- p_status +
  labs(subtitle = "compounds per cell line x readout, by fit-quality category of the sigmoidal fit")

# ---- manuscript layout (applied to the plots, 02-gather-fits.R untouched) ----
# Cell lines in the manuscript's column order: patient-derived first.
v_cells_ms <- c("MM121224", "M000921", "A2058", "A375")
if (!setequal(v_cells_ms, unique(dat_all$cell_line)))
  stop("Cell lines differ from ", paste(v_cells_ms, collapse = "/"), ": ",
       paste(sort(unique(dat_all$cell_line)), collapse = "/"))

# Panel A: the legend's "imprecise_IC50", and only categories that occur. The dropped
# ones are checked to be empty, so an occurrence in a future run is not hidden.
v_status_drop <- c("not_converged", "fit_failed")
if (dat_all[status %in% v_status_drop, .N])
  stop("Panel A drops ", paste(v_status_drop, collapse = "/"), " but they occur: ",
       paste(dat_all[status %in% v_status_drop, unique(status)], collapse = ", "))
p_status$data <- copy(p_status$data)[, cell_line := factor(cell_line, levels = v_cells_ms)]
p_status <- p_status +
  scale_y_discrete(limits = rev(setdiff(v_status, v_status_drop)),
                   labels = c(imprecise_ed50 = "imprecise_IC50"))

# Panels A and C: one bar colour per readout, readout facets in capitals.
v_readout_col <- c(akt = "#ABD793", erk = "#F6AB83")
l_readout_fill <- list(
  scale_fill_manual(values = v_readout_col, guide = "none"),
  facet_grid(readout ~ cell_line, labeller = labeller(readout = toupper))
)
# 02-gather-fits.R sets the bar fill as a constant; map it to the readout instead
p_status$layers[[1]]$aes_params$fill <- NULL
p_status$layers[[1]]$mapping <- aes(fill = readout)
p_status <- p_status + l_readout_fill

# Panel B: first cell line on top (a discrete y axis builds from the bottom), and the
# manuscript's coverage colours.
v_cov_col_ms <- c("usable" = "#A56B3E", "toxic" = "#520100", "not tested" = "#8E8E88")
p_cov <- p_cov + scale_y_discrete(limits = rev(v_cells_ms)) +
  scale_fill_manual(values = v_cov_col_ms, breaks = names(v_cov_col_ms), drop = FALSE)

# ---- panel C: source of the value printed in the reviewed Table S8 ----
dat_s8 <- fread(l_par$s8, colClasses = list(character = "comp"), encoding = "UTF-8")[
  , .(comp, cell_line, readout, ms_raw = value)]

# order = how the value was obtained, from the fit to no estimate at all
v_src <- c("fit"       = "sigmoidal fit",
           "interp"    = "threshold-based *",
           "manual"    = "manual review **",
           "gt_top"    = "> x (not reached)",
           "no_effect" = "no effect")

dat_s8[, src := fcase(ms_raw == "n.t.",                    "nt",
                      grepl("\\*\\*", ms_raw),             "manual",
                      ms_raw == "no effect",               "no_effect",
                      grepl("^>", ms_raw),                 "gt_top",
                      grepl("^[0-9.]+\\* ?\\(", ms_raw),     "interp",
                      grepl("^[0-9.]+ ?\\([0-9.]+–[0-9.]+\\)$", ms_raw), "fit")]
if (anyNA(dat_s8$src))
  stop("Unrecognised S8 entries: ", paste(unique(dat_s8[is.na(src), ms_raw]), collapse = " | "))

# Consistency with panels A/B: an S8 entry is tested exactly where a fit row exists.
loc_chk <- merge(dat_s8[, .(comp, cell_line, readout, src)],
                 dat_all[, .(comp = as.character(comp), cell_line, readout, has_fit = TRUE)],
                 by = c("comp", "cell_line", "readout"), all.x = TRUE)
loc_bad <- loc_chk[(src == "nt") == (has_fit %in% TRUE)]
if (nrow(loc_bad)) { print(loc_bad); stop("S8 n.t. entries disagree with the fit tables.") }

dat_tested <- dat_s8[src != "nt"]
message(sprintf("Reviewed S8: %d compounds, %d entries, %d tested", uniqueN(dat_s8$comp),
                nrow(dat_s8), nrow(dat_tested)))
print(dcast(dat_tested[, .N, by = .(cell_line, readout, src)],
            cell_line + readout ~ factor(src, levels = names(v_src)), value.var = "N", fill = 0, drop = FALSE))

dat_p_src <- dat_tested[, .N, by = .(cell_line, readout, src)]
dat_p_src[, `:=`(src       = factor(v_src[src], levels = rev(v_src)),   # first level on top
                 cell_line = factor(cell_line, levels = v_cells_ms))]

p_src <- ggplot(dat_p_src, aes(x = N, y = src)) +
  geom_col(aes(fill = readout), width = .68) +
  geom_text(aes(label = N), hjust = -.3, size = 2.4, colour = s_ink) +
  l_readout_fill +
  scale_x_continuous(expand = expansion(mult = c(0, .22))) +
  scale_y_discrete(drop = FALSE) +
  labs(title = "C  Reported IC50",
       subtitle = sprintf("source of the value in Supplementary Table S8 (%d final hits, %d tested entries; n.t. omitted)",
                          uniqueN(dat_s8$comp), nrow(dat_tested)),
       x = NULL, y = NULL) +
  myThemeOverview()

p_all <- ggarrange(p_status, p_cov, p_src, ncol = 1, heights = c(1.45, 1, 1.45))

s_fig <- file.path(s_plot, l_par$plot_name)
ggsave(s_fig, p_all, width = 9, height = 9.5, bg = s_surface)
message("\nOverview figure -> ", s_fig)
