#!/usr/bin/env Rscript
#
# Cell-fraction endpoint against the mean-response potency (Supplementary Section S1.5):
# for every entry where both endpoints give a numeric value, the fold difference and
# whether they agree within one or two 2-fold dilution steps.
#
# Reads (output-data-potency/): potency_table.csv, fraction_endpoint.csv. Writes:
#   output-data-potency/endpoint_comparison.csv
#   output-plots-potency/endpoint_comparison.pdf   scatter of the two endpoints
#   output-data-potency/compare_endpoints_report.txt
#
# Run order: 03-icx-per-plate.R, 04-fraction-endpoint.R, 05-potency-table.R, then this.

suppressMessages(library(data.table))
suppressMessages(library(ggplot2))

source("../config.R")   # l_dirs: project paths

l_par <- list(
  dir_core = l_dirs$ic50,
  dir_data = "output-data-potency",
  dir_plot = "output-plots-potency",
  # cell lines in a fixed order -> fixed categorical colour + shape (never cycled)
  cells    = c("M000921", "MM121224", "A2058", "A375"),
  colours  = c("#2a78d6", "#eb6834", "#1baf7a", "#eda100"),
  shapes   = c(16, 17, 15, 18)
)

s_data <- file.path(path.expand(l_par$dir_core), l_par$dir_data)
s_plot <- file.path(path.expand(l_par$dir_core), l_par$dir_plot)
dir.create(s_plot, showWarnings = FALSE, recursive = TRUE)

myRead <- function(f) fread(file.path(s_data, f), colClasses = list(character = "comp"))
dat_mean <- myRead("potency_table.csv")
dat_frac <- myRead("fraction_endpoint.csv")

sink(file.path(s_data, "compare_endpoints_report.txt"), split = TRUE)

# ---- 4. pairs where both endpoints give a numeric estimate ----

dat_cmp <- merge(
  dat_mean[, .(cell_line, comp, readout, mean_type = estimate_type, mean_display = display,
               mean_estimate = estimate, in_tableS8)],
  dat_frac[, .(cell_line, comp, readout, frac_type = estimate_type, frac_display = display,
               frac_estimate = estimate, frac_status = status, low_separation)],
  by = c("cell_line", "comp", "readout"))
dat_cmp[, both := mean_type %in% c("fit", "interp") & frac_type %in% c("fit", "interp")]
dat_cmp[both == TRUE, `:=`(log2_frac_over_mean = log2(frac_estimate / mean_estimate))]
dat_cmp[, `:=`(within_1_step = abs(log2_frac_over_mean) <= 1,
               within_2_steps = abs(log2_frac_over_mean) <= 2)]

cat("==== Endpoint categories (rows: mean response, cols: fraction responding) ====\n")
print(table(mean = dat_cmp$mean_type, fraction = dat_cmp$frac_type))

mySummary <- function(dt) dt[, .(
  n                = .N,
  pct_within_1     = round(100 * mean(within_1_step), 1),
  pct_within_2     = round(100 * mean(within_2_steps), 1),
  median_fold      = signif(2^median(log2_frac_over_mean), 3),
  iqr_fold_lo      = signif(2^quantile(log2_frac_over_mean, .25), 3),
  iqr_fold_hi      = signif(2^quantile(log2_frac_over_mean, .75), 3),
  pct_frac_higher  = round(100 * mean(log2_frac_over_mean > 0), 1))]

dat_b <- dat_cmp[both == TRUE]
cat("\n==== Agreement (fold = fraction EC50 / mean-response potency; 1 step = 2-fold) ====\n")
cat("All pairs:\n"); print(mySummary(dat_b))
cat("Excluding low-separation cell line x readouts (A2058 ERK, A375 ERK/AKT):\n")
print(mySummary(dat_b[low_separation == FALSE]))
cat("By cell line x readout:\n")
print(dat_b[, mySummary(.SD), by = .(cell_line, readout, low_separation)][order(cell_line, readout)])
cat("By estimate types (mean / fraction):\n")
print(dat_b[, mySummary(.SD), by = .(mean_type, frac_type)])
cat("Table S8 entries only:\n"); print(mySummary(dat_b[in_tableS8 == TRUE]))

setorder(dat_cmp, comp, cell_line, readout)
fwrite(dat_cmp[, .(cell_line, comp, readout, in_tableS8, low_separation,
                   mean_type, mean_display, mean_estimate = signif(mean_estimate, 4),
                   frac_type, frac_display, frac_estimate = signif(frac_estimate, 4), frac_status,
                   fold_frac_over_mean = signif(2^log2_frac_over_mean, 3),
                   log2_frac_over_mean = round(log2_frac_over_mean, 3),
                   within_1_step, within_2_steps)],
       file.path(s_data, "endpoint_comparison.csv"))

# ---- plots ----

dat_b[, cell_line := factor(cell_line, levels = l_par$cells)]
v_rng <- range(c(dat_b$mean_estimate, dat_b$frac_estimate))
v_rng <- c(v_rng[1] / 1.5, v_rng[2] * 1.5)
dat_ln <- data.table(x = 10^seq(log10(v_rng[1]) - 1, log10(v_rng[2]) + 1, length.out = 50))

p1 <- ggplot(dat_b, aes(x = mean_estimate, y = frac_estimate)) +
  geom_ribbon(data = dat_ln, aes(x = x, ymin = x / 2, ymax = x * 2), inherit.aes = FALSE,
              fill = "grey85") +
  geom_ribbon(data = dat_ln, aes(x = x, ymin = x / 4, ymax = x / 2), inherit.aes = FALSE,
              fill = "grey94") +
  geom_ribbon(data = dat_ln, aes(x = x, ymin = x * 2, ymax = x * 4), inherit.aes = FALSE,
              fill = "grey94") +
  geom_abline(slope = 1, intercept = 0, colour = "grey40", linewidth = 0.4) +
  geom_point(aes(colour = cell_line, shape = cell_line,
                 alpha = ifelse(low_separation, "low single-cell separation", "ok")), size = 2) +
  scale_colour_manual(values = setNames(l_par$colours, l_par$cells), drop = FALSE) +
  scale_shape_manual(values = setNames(l_par$shapes, l_par$cells), drop = FALSE) +
  scale_alpha_manual(values = c("ok" = 0.9, "low single-cell separation" = 0.35), name = NULL) +
  guides(colour = guide_legend(order = 1), shape = guide_legend(order = 1),
         alpha = guide_legend(order = 2)) +
  scale_x_log10() + scale_y_log10() +
  coord_equal(xlim = v_rng, ylim = v_rng, expand = FALSE) +
  labs(x = "Mean-response potency: IC50 or model-free value [µM]",
       y = "Cell-fraction IC50 [µM]",
       colour = "Cell line", shape = "Cell line",
       title = "Cell-fraction vs mean-response potency",
       subtitle = sprintf("n = %d; dark band: within 1 dilution step (%.0f%%), light: within 2 (%.0f%%)",
                          nrow(dat_b), 100 * mean(dat_b$within_1_step), 100 * mean(dat_b$within_2_steps))) +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "grey92"))

s_pdf <- file.path(s_plot, "endpoint_comparison.pdf")
ggsave(s_pdf, p1, width = 7.5, height = 6, device = cairo_pdf)
cat("\nWrote", file.path(l_par$dir_plot, "endpoint_comparison.pdf"), "and endpoint_comparison.csv\n")

sink()
