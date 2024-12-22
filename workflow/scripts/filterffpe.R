library(FilterFFPE)


file <- snakemake@input[['tumor']]
outFolder<-snakemake@params[['outdir']]
outBAM<-snakemake@output[['tumor']]


print(file)
print(outFolder)


FFPEReadsFile <- snakemake@output[['FFPEReadsFile']]
dupChimFile <- snakemake@output[['dupChimFile']]
destination <- snakemake@output[['tumor']]

FFPEReadFilter(file = file, threads=snakemake@threads, destination = destination,overwrite=TRUE, FFPEReadsFile = FFPEReadsFile, dupChimFile = dupChimFile)


