# Project paths: the one place that knows where things live.
#
# Every R script runs with its own folder (ic50/ or heatmaps-S3/) as the working
# directory and sources this file as source("../config.R"), so the repository root
# is one level up. The Python scripts derive the same paths from their own location.
#
# The single-cell data (CellProfiler output, Zenodo record, see README.md) are read
# from data/ in the repository root, or from the folder named in the environment
# variable BERLINSCREEN_DATA. Either holds one folder per cell line:
#   <cell_line>/<plate>/cp.out/output-data/dataSingleCell.csv.gz

l_dirs <- local({
  s_root <- normalizePath("..", mustWork = TRUE)
  if (!file.exists(file.path(s_root, "config.R")))
    stop("config.R must be sourced from ic50/ or heatmaps-S3/ (working directory is ", getwd(), ")")
  s_raw <- Sys.getenv("BERLINSCREEN_DATA", file.path(s_root, "data"))
  list(
    root   = s_root,
    raw    = normalizePath(path.expand(s_raw), mustWork = FALSE),
    ic50   = file.path(s_root, "ic50"),                 # holds every output-* dir of the IC50 analysis
    inputs = file.path(s_root, "ic50", "inputs")        # reviewed Table S8 values
  )
})
