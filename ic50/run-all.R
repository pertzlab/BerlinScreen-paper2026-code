#!/usr/bin/env Rscript
#
# Run the whole IC50 analysis, from the single-cell data to Tables 1 and S8,
# Supplementary Data S1 and Supplementary Figure S4. From this directory:
#
#   Rscript run-all.R              # everything (the fits take the longest)
#   Rscript run-all.R --skip-fits  # from the per-cell-line fit tables already in output-data/
#
# Step 1 renders 01-fit-dose-response.Rmd once per cell line; it writes the per-compound
# plots and summaries to output-plots/output-plots-<cell_line>/ and the fit tables to
# output-data/output-data-<cell_line>/. 03-icx-per-plate.R runs twice: first to write
# icx_per_plate.csv (read by 05-potency-table.R), then again for its report, which reads
# potency_table.csv.

v_cells <- c("M000921", "MM121224", "A2058", "A375")
b_fits  <- !("--skip-fits" %in% commandArgs(trailingOnly = TRUE))

for (d in c(file.path("output-plots", sprintf("output-plots-%s", v_cells)),
            file.path("output-data",  sprintf("output-data-%s",  v_cells)),
            "output-data-pooled", "output-plots-pooled",
            "output-data-potency", "output-plots-potency", "output-tables"))
  dir.create(d, showWarnings = FALSE, recursive = TRUE)

myRun <- function(in.cmd, in.args) {
  message(sprintf("==> %s", paste(in.args, collapse = " ")))
  rc <- system2(in.cmd, in.args, stdout = FALSE)
  if (rc != 0) stop(sprintf("%s failed (exit %d); its *_report.txt has the console log.",
                            in.args[length(in.args)], rc))
}

# The HTML report needs pandoc (bundled with RStudio); without it the Rmd is knitted to
# Markdown, which runs the same code and writes the same outputs.
if (b_fits) for (cc in v_cells)
  myRun("Rscript", c("-e", shQuote(sprintf(paste0(
    "if (rmarkdown::pandoc_available()) rmarkdown::render('01-fit-dose-response.Rmd', ",
    "params = list(cell_line = '%s'), output_file = '01-fit-dose-response-%s.html', quiet = TRUE) ",
    "else { params <- list(cell_line = '%s'); ",
    "knitr::knit('01-fit-dose-response.Rmd', output = '01-fit-dose-response-%s.md', quiet = TRUE) }"),
    cc, cc, cc, cc))))

v_steps <- c("02-gather-fits.R",          # pooled fit tables
             "03-icx-per-plate.R",        # per-plate ICx, replicate envelope, lost doses
             "04-fraction-endpoint.R",    # cell-fraction endpoint (Section S1.5)
             "05-potency-table.R",        # reporting rules -> potency_table.csv
             "06-compare-endpoints.R",    # mean response vs cell fraction (Section S1.5)
             "07-final-tables.py",        # Table 1 and Table S8 from the reviewed values
             "03-icx-per-plate.R",        # its report against potency_table.csv
             "08-supplementary-data.R",   # Supplementary Data S1 (CSV + README sheet)
             "09-supplementary-data-xlsx.py",  # Supplementary Data S1 workbook
             "10-screen-overview.R")      # Supplementary Figure S4

for (s in v_steps) {
  if (grepl("[.]py$", s)) myRun("python3", c("-I", s)) else myRun("Rscript", s)
}
message("Done. Tables and Supplementary Data S1 in output-tables/, Figure S4 in output-plots-potency/.")
