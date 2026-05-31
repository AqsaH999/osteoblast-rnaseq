# Osteoblast RNA-seq: differential expression and miRNA target analysis

A bulk RNA-seq workflow analysing transcriptional changes in osteoblasts under hyperglycaemic (high-glucose) conditions, modelling the bone-cell biology relevant to diabetic bone disease. Differential expression is performed with DESeq2, and downstream miRNA regulators of differentially expressed genes are identified using the multiMiR interface to miRTarBase, miRecords, and TarBase.

> **Note:** this iteration uses a simulated dataset structured to mirror real diabetic-osteoblast studies (e.g. Jalava et al., 2024). The full workflow — including DESeq2 model fitting, results extraction, volcano plot visualisation, and miRNA target query — is production-ready and will be re-run on a real GEO dataset in the next iteration of this repository.

---

## Biological context

Type 2 diabetes is associated with impaired bone formation and increased fracture risk. At the cellular level, prolonged hyperglycaemia suppresses osteoblast differentiation, in part through dysregulation of micro-RNAs (miRNAs) that target master bone-formation transcription factors such as *Runx2*, *Sp7*, and *Alpl*.

This project asks: **which differentially expressed genes in hyperglycaemic osteoblasts have validated miRNA regulators, and do any of those miRNAs link to known diabetic-bone pathways?**

---

## Key findings

**Differential expression** identified 9 significantly altered genes (padj < 0.1):

| Direction | Genes | Biological role |
|-----------|-------|-----------------|
| Down in high glucose | *Sp7*, *Runx2*, *Alpl*, *Bglap* | Osteoblast differentiation, mineralisation |
| Up in high glucose | *Sost*, *Tnfsf11* (RANKL) | Wnt inhibition, osteoclast activation |

The pattern is consistent with suppressed bone formation and elevated bone-resorption signalling — the canonical diabetic-bone phenotype.

**miRNA target analysis** of the four downregulated bone genes (Runx2, Sp7, Alpl, Bglap) returned 74 experimentally validated miRNA–gene interactions covering 47 unique miRNAs. Notably, **miR-155-5p** — previously reported as elevated in diabetic bone — was confirmed as a direct, luciferase-validated regulator of *Runx2* (Zhang et al., 2010; PMID: 20427544), providing a plausible mechanistic link between hyperglycaemia, miRNA dysregulation, and impaired osteoblast function.

---

## Repository structure

```
osteoblast_rnaseq/
├── README.md                  # this file
├── LICENSE                    # MIT
├── scripts/
│   ├── 01_deseq2_analysis.R   # differential expression with DESeq2
│   └── 02_mirna_targets.R     # miRNA query via multiMiR
├── results/
│   ├── volcano_plot.png       # DE results visualised
│   └── mirna_targets.csv      # validated miRNA–gene pairs
└── data/
    └── README.md              # describes expected input format
```

---

## Reproducing the analysis

### Requirements

- R ≥ 4.3
- Bioconductor packages: `DESeq2`, `multiMiR`
- CRAN packages: `ggplot2`, `ggrepel`

### Install

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("DESeq2", "multiMiR"))
install.packages(c("ggplot2", "ggrepel"))
```

### Run

With `counts.csv` and `metadata.csv` placed in the project root:

```r
source("scripts/01_deseq2_analysis.R")
source("scripts/02_mirna_targets.R")
```

Outputs are written to the project root: `volcano_plot.png` and `mirna_targets.csv`.

### Input data format

- **`counts.csv`** — gene × sample raw integer count matrix, gene symbols as rownames
- **`metadata.csv`** — sample sheet with column `condition` (values: `control`, `high_glucose`), sample IDs as rownames matching count matrix column names

---

## Methods summary

1. **Quality filter** — genes with fewer than 10 total reads across all samples are removed
2. **Differential expression** — DESeq2 with default parameters: size-factor normalisation, gene-wise dispersion estimates with mean-dispersion fit, Wald test, Benjamini–Hochberg adjustment
3. **Significance threshold** — adjusted p-value < 0.1 (DESeq2 default; appropriate for exploratory analysis on small sample sizes)
4. **miRNA target retrieval** — `multiMiR::get_multimir()` queried against three validated-interaction databases (miRTarBase, miRecords, TarBase); non-functional and negative-result interactions filtered out

---

## Limitations and honest notes

- The count data is simulated to reflect realistic osteoblast biology. A real GEO dataset (e.g. GSE-series diabetic osteoblast studies) will replace it in the next iteration.
- miRNA target queries use human (`hsa`) identifiers as a stand-in for rat osteoblast biology, since human miRNA databases are substantially more complete. Cross-species miRNA conservation generally holds for well-studied bone miRNAs but should be verified per-target.
- One TarBase entry annotates miR-155-5p / RUNX2 as "negative" — i.e. one study did not detect the interaction. This is filtered from the final results but worth noting; biological reality is rarely unanimous.

---

## References

- Love MI, Huber W, Anders S (2014). *Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2.* Genome Biology, 15:550.
- Ru Y, Kechris KJ, Tabakoff B, et al. (2014). *The multiMiR R package and database: integration of microRNA–target interactions along with their disease and drug associations.* Nucleic Acids Research, 42:e133.
- Huang H-Y et al. (2022). *miRTarBase update 2022.* Nucleic Acids Research, 50(D1):D222–D230.
- Jalava N, Arponen M, Widjaja N, et al. (2024). *Short- and long-term exposure to high glucose induces unique transcriptional changes in osteoblasts in vitro.* Biology Open, 13(5):bio060239.
- Zhang J et al. (2010). *miR-155 regulates the proliferation and osteogenic differentiation of human bone marrow stromal cells.* PMID: 20427544.

---

## Author

**Aqsa Hamdani** — [@AqsaH999](https://github.com/AqsaH999)

## License

MIT — see [LICENSE](LICENSE). Free to use, modify, and learn from.
