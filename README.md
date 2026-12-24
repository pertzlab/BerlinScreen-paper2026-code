# BerlinScreen: IC50 analysis and hit clustering

Analysis code for the paper by Karpouchtsi, Dürr et al., *Frontiers in Drug Discovery*
([10.3389/fddsv.2026.2023252](https://doi.org/10.3389/fddsv.2026.2023252)), on the
high-content screen of natural, synthetic and drug-repurposing compounds for acute suppression
of ERK and AKT reporter activity in melanoma cells. It produces, from the single-cell imaging data:

| Paper item | Produced by | File |
|---|---|---|
| Table 1 | `ic50/07-final-tables.py` | `ic50/output-tables/Table_1.csv` |
| Supplementary Table S8 | `ic50/07-final-tables.py` | `ic50/output-tables/Supplementary_Table_S8.csv` |
| Supplementary Data S1 | `ic50/08-supplementary-data.R`, `ic50/09-supplementary-data-xlsx.py` | `ic50/output-tables/Supplementary_Data_S1_potency.xlsx` |
| Supplementary Figure S4 | `ic50/10-screen-overview.R` | `ic50/output-plots-potency/figure-S4-screen-overview.pdf` |
| Supplementary Section S1.5 (cell-fraction endpoint) | `ic50/04-fraction-endpoint.R`, `ic50/06-compare-endpoints.R` | `ic50/output-data-potency/compare_endpoints_report.txt` |
| Supplementary Figure S3 | `heatmaps-S3/cluster_hits.Rmd` | `heatmaps-S3/output-plots/` |

The methods are described in the paper's Methods and Supplementary Section S1; the comments at
the top of each script say what it reads and writes.

## Data

- **Single-cell data** (CellProfiler output of the IC50 screen, 24 plates, ~650 MB): Zenodo,
  [10.5281/zenodo.25288387](https://doi.org/10.5281/zenodo.25288387) (`data.zip`). Unpack
  them into `data/` (see `data/README.md`) or point the environment variable `BERLINSCREEN_DATA` to them. The same record holds the per-compound
  dose-response plots and fit summaries (`output-plots.zip`).
- **Images**: raw microscopy images in the BioImage Archive, accession
  [S-BIAD4664](https://www.ebi.ac.uk/biostudies/bioimages/studies/S-BIAD4664) (upload in progress).
- **Inputs in this repository**:
  - `ic50/inputs/table_S8_reviewed.csv`: the values of Table S8 after the authors' manual
    review (Supplementary Section S1.6), one row per compound x cell line x readout, as printed,
    with the cell-loss note. Entries set in the review are marked `**`. `07-final-tables.py`
    combines them with the automated values to give the final Tables 1 and S8.
  - `heatmaps-S3/inputs/HitList_CounterScreen_ForHeatMap_selcols.csv`: the counter-screen fold
    changes of the hit compounds (ERK and AKT reporter, three cell lines).

The outputs of every step are committed, so the tables and figures can be inspected without
running anything, and each step can be rerun from the outputs of the previous one.

## Requirements

R 4.6.1 with drc 3.0.1, data.table, ggplot2, ggpubr, scales, knitr, rmarkdown, rmdformats and
[ARCOS](https://github.com/dmattek/ARCOS) (`remotes::install_github("dmattek/ARCOS")`, used only
to round the fit tables). Figure S3 also needs proxy, ComplexHeatmap (Bioconductor), circlize,
RColorBrewer, ggthemes, dendextend, mclust and paletteer. Python 3 (standard library only).

Versions used for the paper: drc 3.0.1, data.table 1.18.4, ggplot2 4.0.3, ggpubr 1.0.0,
scales 1.4.0, knitr 1.51, rmarkdown 2.31, rmdformats 1.0.4, ARCOS 0.3.0, proxy 0.4.29,
ComplexHeatmap 2.28.0, circlize 0.4.18, RColorBrewer 1.1.3, ggthemes 5.2.0, dendextend 1.19.1,
mclust 6.1.3, paletteer 1.7.0; Python 3.10.

## Running

Every script runs with its own folder as the working directory and finds the rest through
`config.R`.

```sh
cd ic50
Rscript run-all.R               # everything, from the single-cell data (the fits take longest)
Rscript run-all.R --skip-fits   # from the committed fit tables in output-data/ (~2 min)

cd ../heatmaps-S3
Rscript -e 'rmarkdown::render("cluster_hits.Rmd")'   # or knitr::knit() without pandoc
```

`01-fit-dose-response.Rmd` can also be opened in RStudio and knitted for one cell line (the
`cell_line` parameter in its header); it then writes the per-compound concentration-response
plots and fit summaries to `output-plots/output-plots-<cell_line>/`.

## IC50 pipeline

| Step | Script | Does |
|---|---|---|
| 1 | `01-fit-dose-response.Rmd` | Per cell line: normalises the reporter ratios to the plate controls (NPI), averages per well, fits a three-parameter log-logistic model (drc `LL2.3u`, upper asymptote fixed at 1, weighted by cell count), computes the model-free half-way concentration and the cytotoxicity flag. Writes `output-data/output-data-<cell_line>/fits_<cell_line>_<readout>.csv`. |
| 2 | `02-gather-fits.R` | Pools the fit tables of the four cell lines (`output-data-pooled/`) and draws the overview figure that panels A and B of Figure S4 come from. |
| 3 | `03-icx-per-plate.R` | Model-free values per replicate plate, the replicate envelope (the range printed with the model-free values) and the concentrations lost to cell loss. |
| 4 | `04-fraction-endpoint.R` | The cell-fraction endpoint: fraction of inhibited cells per well, fitted and reported with the same model and rules. |
| 5 | `05-potency-table.R` | The reporting rules (efficacy, plateau, range, precision; Supplementary Section S1.3) applied to every entry: `output-data-potency/potency_table.csv`. |
| 6 | `06-compare-endpoints.R` | Agreement of the mean-response and cell-fraction estimates. |
| 7 | `07-final-tables.py` | Tables 1 and S8 from the reviewed values. |
| 8, 9 | `08-supplementary-data.R`, `09-supplementary-data-xlsx.py` | Supplementary Data S1. |
| 10 | `10-screen-overview.R` | Supplementary Figure S4. |

Scripts 3-5 take the functions of `01-fit-dose-response.Rmd` (and 4 the rules of
`05-potency-table.R`) from those files rather than copying them, so there is one definition of
each.

## Citation

Please cite the paper (above) and this code, archived on Zenodo:
[10.5281/zenodo.25298963](https://doi.org/10.5281/zenodo.25298963). `CITATION.cff` has both in machine-readable form.

## License

Code: MIT (see `LICENSE`).
