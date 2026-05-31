# ============================================================
# 02_mirna_targets.R
# Identify validated miRNA regulators of differentially expressed
# bone-formation genes using the multiMiR Bioconductor package.
#
# Queries miRTarBase, miRecords, and TarBase for experimentally
# validated miRNA–gene interactions.
#
# Output: mirna_targets.csv
# ============================================================

library(multiMiR)

# --- Define target genes -----------------------------------------------------
# Top downregulated osteoblast-marker genes from 01_deseq2_analysis.R.
# Human symbols used because human miRNA databases are most complete;
# bone-relevant miRNAs are highly conserved across mammals.
targets <- c("RUNX2", "SP7", "ALPL", "BGLAP")

# --- Query multiMiR ----------------------------------------------------------
mirna_results <- get_multimir(
  org     = "hsa",         # human
  target  = targets,
  table   = "validated",   # experimentally confirmed only
  summary = TRUE
)

cat("Total interactions returned:", nrow(mirna_results@data), "\n")

# --- Clean: drop weak / negative evidence ------------------------------------
mirna_clean <- mirna_results@data[
  mirna_results@data$support_type != "Non-Functional MTI (Weak)" &
  mirna_results@data$support_type != "negative",
]

# Unique miRNA–gene pairs with their supporting experiments
mirna_unique <- unique(
  mirna_clean[, c("mature_mirna_id", "target_symbol", "experiment", "pubmed_id")]
)

# --- Frequency: which miRNAs hit multiple bone genes? ------------------------
# A miRNA that targets several bone-formation genes simultaneously is
# a stronger mechanistic candidate than one with a single target.
mirna_counts <- sort(table(mirna_unique$mature_mirna_id), decreasing = TRUE)

cat("\n--- Top 20 miRNAs by number of validated bone-gene targets ---\n")
print(head(mirna_counts, 20))

# --- Highlight miR-155-5p ----------------------------------------------------
# Reported as elevated in diabetic bone (Mohsin et al.); a validated
# regulator of RUNX2 in this dataset.
cat("\n--- miR-155-5p validated targets in our DE genes ---\n")
print(subset(mirna_unique, mature_mirna_id == "hsa-miR-155-5p"))

# --- Save --------------------------------------------------------------------
write.csv(mirna_unique, "mirna_targets.csv", row.names = FALSE)

cat("\nResults saved to mirna_targets.csv\n")
cat("Unique miRNA–gene pairs:", nrow(mirna_unique), "\n")
cat("Unique miRNAs:",          length(unique(mirna_unique$mature_mirna_id)), "\n")
