library(PureCN)
res <- readRDS(snakemake@input[["rds_file"]])
solution_table <- do.call(rbind, lapply(1:length(res$results), function(i) {
  x <- res$results[[i]]
  data.frame(
    ID = i,                         # This is the ID you need for predictSomatic
    ploidy_val = if(is.null(x$ploidy)) NA else round(x$ploidy, 3),
  purity_val = if(is.null(x$purity)) NA else round(x$purity, 3)
  )
}))

# Now view the clean table
write.table(solution_table, snakemake@output[["solutions"]], sep="\t", row.names=FALSE)
