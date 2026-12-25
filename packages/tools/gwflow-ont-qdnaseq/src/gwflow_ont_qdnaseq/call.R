# Call copy-number variants on chr1 to chr22 with QDNAseq. The Task carries this text in its command.
#
# Usage: call.R PARAMETERS, where PARAMETERS is a JSON object. It reads alignment.bam and bins.rda.
# The steps are those of the QDNAseq vignette for one sample.

suppressPackageStartupMessages({
    library(QDNAseq)
    library(Biobase)
    library(jsonlite)
})
options(scipen = 999)
parameters <- fromJSON(commandArgs(trailingOnly = TRUE)[1])

annotation <- new.env()
load("bins.rda", envir = annotation)
bins <- get(ls(annotation)[1], envir = annotation)
bins <- bins[pData(bins)$chromosome %in% as.character(1:22), ]
stopifnot("bins.rda has no bin on chr1 to chr22" = nrow(bins) > 0)

write_json_file <- function(document, path) {
    writeLines(toJSON(document, auto_unbox = TRUE, null = "null", na = "null", digits = NA, pretty = TRUE), path)
}

# The counts of one bin are few, so the logarithm of an empty bin would dominate a segment. The square root also evens out the noise.
segment <- function(counts) {
    counts <- correctBins(estimateCorrection(counts))
    depths <- smoothOutlierBins(normalizeBins(counts))
    set.seed(1)
    depths <- segmentBins(depths, transformFun = "sqrt", alpha = parameters$segment_alpha, undo.SD = parameters$segment_undo_sd)
    depths <- normalizeSegmentedBins(depths)
    callBins(depths, method = "cutoff", cutoffs = log2(c(loss = parameters$loss_below, gain = parameters$gain_above) / 2))
}

counts <- applyFilters(binReadCounts(bins, bamfiles = "alignment.bam", minMapq = parameters$min_mapping_quality), residual = TRUE, blacklist = TRUE)
used <- fData(counts)$use
reads_per_bin <- mean(assayDataElement(counts, "counts")[used, 1])

calls <- list()
reason <- NULL
table <- data.frame(chromosome = character(), start = integer(), end = integer(), reads = integer(), copies = numeric(), segment = numeric())
if (reads_per_bin < parameters$min_reads_per_bin) {
    reason <- sprintf("There are %.1f reads per bin, and at least %g are needed.", reads_per_bin, parameters$min_reads_per_bin)
} else {
    result <- segment(counts)
    used <- fData(result)$use
    place <- fData(result)[used, ]
    depth <- assayDataElement(result, "segmented")[used, 1]
    direction <- assayDataElement(result, "calls")[used, 1]
    table <- data.frame(
        chromosome = paste0("chr", place$chromosome), start = place$start - 1, end = place$end, reads = assayDataElement(counts, "counts")[used, 1],
        copies = round(2 * assayDataElement(result, "copynumber")[used, 1], 3), segment = round(2 * depth, 3)
    )
    # A segment is a run of bins with the same depth on the same chromosome.
    runs <- rle(paste(place$chromosome, depth))$lengths
    last <- cumsum(runs)
    first <- last - runs + 1
    called <- which(direction[first] != 0)
    calls <- lapply(unname(called), function(i) list(
        chromosome = table$chromosome[first[i]], start = table$start[first[i]], end = table$end[last[i]],
        type = if (direction[first[i]] < 0) "DEL" else "DUP", copies = table$segment[first[i]]
    ))
}

ends <- tapply(pData(bins)$end, factor(pData(bins)$chromosome, levels = unique(pData(bins)$chromosome)), max)
regions <- lapply(names(ends), function(name) list(
    chromosome = paste0("chr", name), start = 0L, end = as.integer(ends[[name]]), expected_copies = 2L, reason = reason
))
write.table(table, gzfile("bins.tsv.gz"), sep = "\t", quote = FALSE, row.names = FALSE)
write_json_file(list(schema_version = 1L, caller = "qdnaseq", regions = regions, calls = calls), "calls.json")
write_json_file(list(qdnaseq = as.character(packageVersion("QDNAseq")), r = paste(R.version$major, R.version$minor, sep = ".")), "versions.json")
