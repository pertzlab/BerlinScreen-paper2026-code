# Single-cell data

Download the single-cell data from the Zenodo record (DOI: *to be added*) and unpack them here,
or anywhere else and set the environment variable `BERLINSCREEN_DATA` to that folder.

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
