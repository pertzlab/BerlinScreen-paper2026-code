# Single-cell data

Data of the paper by Karpouchtsi, Dürr et al., *Frontiers in Drug Discovery*,
[10.3389/fddsv.2026.2023252](https://doi.org/10.3389/fddsv.2026.2023252). The analysis code is at
https://github.com/pertzlab/BerlinScreen-paper2026-code, archived on Zenodo: [10.5281/zenodo.25298963](https://doi.org/10.5281/zenodo.25298963).

Download `data.zip` from the Zenodo record
[10.5281/zenodo.25288387](https://doi.org/10.5281/zenodo.25288387) and unpack it here, or anywhere
else and set the environment variable `BERLINSCREEN_DATA` to that folder.

The scripts expect one folder per cell line and plate:

```
data/
  M000921/   210607R1A1P1/cp.out/output-data/dataSingleCell.csv.gz   ... 9 plates
  MM121224/  210607R1A2P1/cp.out/output-data/dataSingleCell.csv.gz   ... 9 plates
  A2058/     210607R1A3P1/cp.out/output-data/dataSingleCell.csv.gz   ... 3 plates
  A375/      210607R1A4P1/cp.out/output-data/dataSingleCell.csv.gz   ... 3 plates
```

Each plate folder also holds `plateMap.xlsx`, the plate map (sheet `IC50curve`: well, compound,
concentration). The scripts do not read it: the compound and concentration of each well are
already in `dataSingleCell.csv.gz`.

Plates are named `210607R<replicate>A<cell line>P<layout>`: three replicates (R1-R3) and up to
three plate layouts (P1-P3). Each `dataSingleCell.csv.gz` holds one row per cell (CellProfiler
measurements), with the well, the compound and concentration (`comp.conc`), the well type
(`neg`, `pos.erk`, `pos.akt`, `compound`), the cytoplasm/nucleus ratios of the ERK and AKT
reporters (`CNfrac_erk`, `CNfrac_akt`) and the `survival` flag of the cell-quality filter (the
analysis keeps cells with `survival > 0`).

Positive controls, as labelled in `comp.conc` and in the plate maps:

| Cell line | `pos.akt` | `pos.erk` |
|---|---|---|
| MM121224 | GDC0941 1 µM | cobimetinib 200 nM |
| M000921 | AZD5363 10 µM | cobimetinib 60 nM |
| A2058 | AZD5363 20 µM | cobimetinib 500 nM |
| A375 | AZD5363 2 µM | cobimetinib 400 nM |

# Dose-response plots and fit summaries

The Zenodo record also holds, in `output-plots.zip`, the per-compound plots and fit summaries
written by `ic50/01-fit-dose-response.Rmd` (47 MB). They are not needed to run the scripts, which
regenerate them; unpacked into `ic50/` they sit where the Rmd writes them:

```
output-plots/
  output-plots-M000921/    94 compounds
  output-plots-MM121224/   94 compounds
  output-plots-A2058/      30 compounds
  output-plots-A375/       30 compounds
```

Per compound (`<cell line>-<compound>-...`), all at 2 h of treatment:

| File | Content |
|---|---|
| `-2h-dr.pdf` | Concentration-response fit, ERK (top) and AKT (bottom): one circle per plate and concentration (mean NPI), the three-parameter log-logistic fit with its 95% confidence band, and the IC50 (red dashed) with its 95% CI (red band). The IC50 is drawn faint and dotted, without the band, when the fit is not reliable (see `Status` below). |
| `-2h-dr-viol-npi.pdf` | Single-cell NPI of ERK and AKT per concentration (violins: all cells pooled over plates; dots: well median per plate), next to the negative (C-) and positive (C+) controls. |
| `-2h-dr-viol-ncells.pdf` | Cells per well per concentration, next to the controls; the dashed line is the median of the negative control. |
| `-2h-dr-npi_erk.txt`, `-2h-dr-npi_akt.txt` | Fit summary: parameter estimates, IC50 with standard error and 95% CI, fit diagnostics, the model-free half-way concentration, and the fit `Status` (`ok`, `imprecise_ed50`, `under_identified`, `lack_of_fit`, `degenerate`). |

NPI is the reporter's cytoplasm/nucleus ratio scaled to the plate controls: 1 = mean of the
negative control (DMSO), 0 = mean of the positive control (ERK: Cobimetinib; AKT: AZD5363,
GDC0941). The fit parameters are also collected in the code repository, in
`ic50/output-data/output-data-<cell line>/fits_<cell line>_<readout>.csv`.

Per cell line, `<cell line>-ncells-topdose.pdf` shows the cell count of every compound at its
top dose relative to the negative control (log2), with the cytotoxicity flag, and
`<cell line>-403117-2h-npi.pdf` is the single-compound example of the Rmd's step-by-step
section; it shows the same violins as that compound's `-2h-dr-viol-npi.pdf`.
