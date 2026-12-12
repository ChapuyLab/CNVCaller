# =============================================================================
# Extract Ranked PureCN Purity/Ploidy Solutions (extract_solution.R)
# =============================================================================
# Invoked by `rule purecn_extract_solutions` (purity.smk) via Snakemake `script:`.
# Reads the PureCN `.rds` object and writes a TSV summarizing every candidate
# local optimum for manual curation.
# =============================================================================

library(PureCN)

# Load serialized PureCN runAbsoluteCN() result object
res <- readRDS(snakemake@input[["rds_file"]])

# Guard against empty results (e.g., when PureCN fails to find any valid optimum)
if (is.null(res$results) || length(res$results) == 0) {
  solution_table <- data.frame(
    ID = integer(0),
    ploidy_val = numeric(0),
    purity_val = numeric(0),
    log_likelihood = numeric(0),
    gof = numeric(0),
    flagged = logical(0),
    sex = character(0),
    stringsAsFactors = FALSE
  )
} else {
  solution_table <- do.call(rbind, lapply(seq_along(res$results), function(i) {
    x <- res$results[[i]]
    data.frame(
      ID = i,  # Solution index used by PureCN::predictSomatic(id = i)
      ploidy_val = if (is.null(x$ploidy)) NA else round(x$ploidy, 3),
      purity_val = if (is.null(x$purity)) NA else round(x$purity, 3),
      log_likelihood = if (is.null(x$log.likelihood)) NA else round(x$log.likelihood, 3),
      gof = if (is.null(x$gof)) NA else round(x$gof, 4),
      flagged = if (is.null(x$flagged)) NA else isTRUE(x$flagged),
      sex = if (is.null(x$sex)) NA_character_ else as.character(x$sex),
      stringsAsFactors = FALSE
    )
  }))
}

# Write candidate solutions table to Snakemake output TSV
write.table(
  solution_table,
  snakemake@output[["solutions"]],
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)
