#!/usr/bin/env Rscript
# Time just the original regression calls against complete native annotation.
# Inputs are generated once. Comparing results and making fixtures are not timed.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1)
binary <- normalizePath(args[1], mustWork = TRUE)
source("bin/glm_rob_nb.r")
set.seed(427)
dp <- round(seq(8000, 12000, length.out = 24))
ao <- replicate(450, rnbinom(length(dp), size = 20, mu = dp / 1500))
ao[1, c(11, 61, 91)] <- ao[1, c(11, 61, 91)] + 100
stopifnot(all(apply(ao, 2, max) >= 3))
header <- c("##fileformat=VCFv4.3", "##contig=<ID=panel,length=450>",
            '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
            '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">',
            paste(c("#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT",
                    paste0("s", seq_along(dp))), collapse = "\t"))
rows <- sapply(seq_len(ncol(ao)), function(i) {
    alt <- ao[, i]
    sample <- paste0(dp, ":", dp - alt, ",", alt)
    paste(c("panel",i,".","A","T",".","PASS",".","DP:AD",sample), collapse = "\t")
})
input <- tempfile(fileext = ".vcf")
writeLines(c(header, rows), input)
reference <- function() {
    apply(ao, 2, function(y) glmrob.nb(y, dp, min_coverage = 30, min_reads = 3, extra_rob = FALSE)$GQ)
}
annotate <- function(t, out, option = NULL) {
    status <- system2(binary, c("annotate", "--quiet", option, "-t", t, shQuote(input)), stdout = out)
    stopifnot(status == 0L)
}
scores <- function(path) {
    lines <- readLines(path)
    records <- strsplit(lines[!startsWith(lines, "#")], "\t")
    vapply(records, function(fields) {
        col <- match("QVAL", strsplit(fields[9], ":")[[1]])
        as.numeric(vapply(strsplit(fields[-(1:9)], ":"), "[", "", col))
    }, numeric(length(dp)))
}

times <- matrix(0, nrow = 5, ncol = 3, dimnames = list(NULL, c("R", "native_1", "native_4")))
for (i in seq_len(nrow(times))) {
    times[i, 1] <- system.time(q <- reference())[["elapsed"]]
    for (j in 2:3) {
        out <- tempfile(fileext = ".vcf")
        times[i, j] <- system.time(annotate(c(1, 4)[j - 1], out, "--legacy-model"))[["elapsed"]]
        actual <- scores(out)
        unlink(out)
        stopifnot(identical(dim(q), dim(actual)), all((q >= 50) == (actual >= 50)))
        if (j == 2) single <- actual else stopifnot(identical(single, actual))
    }
}
out <- tempfile(fileext = ".vcf")
annotate(1, out, c("--p-adjust", "bh", "--no-extra-robust"))
compat_bh <- scores(out)
annotate(1, out, c("--solver", "profile", "--p-adjust", "bh", "--no-extra-robust"))
profile <- scores(out)
annotate(1, out)
v2_1 <- scores(out)
annotate(4, out)
v2_4 <- scores(out)
unlink(c(input, out))
stopifnot(max(abs(q - actual)) < .01, identical(compat_bh, actual), identical(v2_1, v2_4))
print(times)
cat("Median seconds per 450 regressions\n")
print(apply(times, 2, median))
cat("Maximum QVAL difference over", length(q), "scores versus R\n")
print(c(legacy = max(abs(q - actual)), compat = max(abs(q - compat_bh)),
        profile = max(abs(q - profile))))
