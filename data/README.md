# Input data

Place your input files here as:

- **`counts.csv`** — gene × sample raw integer count matrix
  - Rows: gene symbols (e.g. `Runx2`, `Sp7`)
  - Columns: sample IDs (e.g. `Ctrl_1`, `HighGluc_1`)
  - First column = gene symbols (rownames)

- **`metadata.csv`** — sample sheet
  - Rows: sample IDs (must match count matrix column names, in order)
  - Required column: `condition` with values `control` and `high_glucose`
  - First column = sample IDs (rownames)

## Note

Input data files are excluded from the repository via `.gitignore`. To reproduce the workflow on a real GEO dataset, download the raw counts and a matching sample sheet, format them as above, and place them in the project root.
