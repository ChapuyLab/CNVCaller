PSCBS_RSCRIPT = """\
#!/usr/bin/env Rscript

# Calculate copy number segmentation by CBS.
# Input: log2 coverage data in CNVkit's tabular format
# Output: the CBS data table (SEG)

library('PSCBS')

future::plan("multisession")

write("Loading probe coverages into a data frame", stderr())
tbl = read.delim("%(probes_fname)s")
tbl$chromosome <- as.character(tbl$chromosome)  # ensure it's character


# Filter the original .cnr to valid rows (usually they're all valid)
if (!is.null(tbl$weight) && (sum(!is.na(tbl$weight)) > 0)) {
    # Drop any null or 0-weight bins
    tbl = tbl[!is.na(tbl$weight) & (tbl$weight > 0),]
} else {
    # No bin weight information; set all equal weights
    tbl$weight = 1.0
}
if ((sum(is.na(tbl$log2)) > 0)) {
    # Drop any bins with null/missing log2 ratios
    tbl = tbl[!is.na(tbl$log2),]
}

write("Segmenting the probe data", stderr())
set.seed(0xA5EED)
names(tbl)<-c('chromosome','x','logR','betaT', 'gene','weight', 'depth', 'bin_start', 'bin_end')

tbl$CT<-2 * (2 ^ tbl$logR)
gaps <- findLargeGaps(tbl, minLength = 1e+06)
knownSegments <- gapsToSegments(gaps)
tbl$chromosome<-as.integer(tbl$chromosome)
#setorder(tbl, chromosome, start)

tbl$w<-tbl$weight

# Run Non-Paired PSCBS (tumor-only)
fit <- segmentByNonPairedPSCBS(
    # CT = tbl$CT,
    # betaT = tbl$betaT,
    # chromosome = tbl$chromosome,
    # x = tbl$x,
    tbl[, c("chromosome", "x", "CT", "betaT", "w")],
    #verbose = TRUE,
    tauA = 0.1,
    knownSegments=knownSegments,
    undoTCN=%(threshold)s,
    min.width=5,
    flavor="tcn&dh"
)
# fit <- pruneByHClust(fit, h = 0.0)

segs <- getSegments(fit, simplify = TRUE)

pdf("%(output_prefix)s/pscbs_segment.pdf", width=15, height=8)
plotTracks(fit, tracks=c("tcn,c1,c2", "betaT"))
dev.off()

if (nrow(fit$output) == 0) {
    stop("Segmentation failed; no segments produced. Check input data or reduce min.width.")
}

write("Setting segment endpoints to original bin start/end positions", stderr())
write("and recalculating segment means with bin weights", stderr())

fit$tcnSegRows<- fit$tcnSegRows[rowSums(is.na(fit$tcnSegRows)) != ncol(fit$tcnSegRows), ]
fit$output <- fit$output[!is.na(fit$output$tcnMean), ]


for (idx in 1:nrow(fit$output)) {
    if (!is.na(fit$tcnSegRows$startRow[idx])) {
        start_bin = fit$tcnSegRows$startRow[idx]  # 1-based
        end_bin = fit$tcnSegRows$endRow[idx]
        seg_rows <- start_bin:end_bin  # Rows in this segment (1-based)
        
        # Snap to full span of bins touched by segment's loci
        fit$output$loc.start[idx] = min(tbl$bin_start[seg_rows])
        fit$output$loc.end[idx] = max(tbl$bin_end[seg_rows])
        
        # Recalculate weighted mean (using 1-based indices for slicing)
        fit$output$seg.mean[idx] = weighted.mean(tbl$logR[seg_rows],
                                                 tbl$weight[seg_rows])
    }
}



# NEW: Resolve any overlaps by adjusting starts of later segments
write("Resolving potential overlaps in snapped segments", stderr())
for (i in 2:nrow(fit$output)) {
    if (fit$output$chromosome[i] == fit$output$chromosome[i-1] &&
        fit$output$loc.end[i-1] >= fit$output$loc.start[i]) {
        old_start <- fit$output$loc.start[i]
        fit$output$loc.start[i] <- fit$output$loc.end[i-1] + 1
        # write(paste0("Adjusted overlap for seg ",i,": start from ",old_start,"to ",fit$output$loc.start[i]), stderr())
    }
}

write("Printing the CBS table to standard output", stderr())
fit$output$ID = '%(sample_id)s'
fit$output$chromosome <- as.character(fit$output$chromosome)

fit$output$chromosome[fit$output$chromosome == "23"] <- "X"
fit$output$chromosome[fit$output$chromosome == "24"] <- "Y"

write(names(fit$output),stderr())

write.table(fit$output[, c("ID", "chromosome", "loc.start", "loc.end","tcnNbrOfLoci", "seg.mean" )], '', sep='\t', row.names=FALSE)
"""