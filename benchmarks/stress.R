#!/usr/bin/env Rscript
# Compare the native annotation path to the historical regression implementation.
# Run from the repository root with: Rscript benchmarks/stress.R build/needlestack
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1)
binary <- normalizePath(args[1], mustWork = TRUE)
source("bin/glm_rob_nb.r")
source("benchmarks/equations.R")
set.seed(42)
options(scipen = 99)

make_case <- function(i) {
    n <- sample(16:65, 1)
    base <- sample(c(75, 150, 300, 500, 5000, 10000, 50000, 100000), 1)
    dp <- if (i %% 5 == 0) rep(base, n) else round(runif(n, .1, 1.9) * base)
    er <- 10^runif(1, -5, -.4)
    ao <- pmin(rnbinom(n, mu = dp * er, size = 10^runif(1, -.5, 3)), dp)
    k <- sample(1:floor(.3*n), 1)
    ao[1:k] <- pmax(2, round(dp[1:k] * runif(k, .05, .97)))
    if (i %% 4 == 0) dp[n] <- ao[n] <- 0
    list(dp = dp, ao = ao, extra = i %% 3 == 0)
}
cases <- lapply(1:350, make_case)
groups <- split(seq_along(cases), sapply(cases, function(x) paste(length(x$dp), x$extra)))
results <- vector("list", length(cases))
input <- tempfile(fileext = ".vcf")
for (group in groups) {
    first <- cases[[group[1]]]
    n <- length(first$dp)
    header <- c("##fileformat=VCFv4.3", "##contig=<ID=panel,length=350>",
                '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
                '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">',
                paste(c("#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT",
                        paste0("s",seq_len(n))), collapse = "\t"))
    rows <- sapply(group, function(i) {
        x <- cases[[i]]
        sample <- paste0(x$dp, ":", x$dp-x$ao, ",", x$ao)
        paste(c("panel",i,".","A","T",".","PASS",".","DP:AD",sample), collapse = "\t")
    })
    writeLines(c(header, rows), input)
    run <- function(option = NULL) {
        out <- system2(binary, c("annotate", "--quiet", "--min-dp", 1, "--min-ao", 1,
                                 option, if (first$extra) "--extra-robust", shQuote(input)), stdout = TRUE)
        records <- strsplit(out[!startsWith(out, "#")], "\t")
        stopifnot(is.null(attr(out, "status")), length(records) == length(group))
        records
    }
    old <- run("--legacy-model")
    new <- run()
    for (j in seq_along(group)) {
        i <- group[j]
        stopifnot(as.integer(old[[j]][2]) == i, as.integer(new[[j]][2]) == i)
        x <- cases[[i]]
        inv <- sum(x$ao > .8*x$dp) > n/2
        y <- if (inv) x$dp-x$ao else x$ao
        legacy <- glmrob.nb(y, x$dp, min_coverage = 1, min_reads = 1, extra_rob = x$extra)
        key <- if (inv) "QVAL_INV" else "QVAL"
        q <- values(old[[j]], key)
        stopifnot(length(q) == n, all(is.finite(q)), all(is.finite(legacy$GQ)),
                  info(old[[j]], "FIT") == "LEGACY", all((q >= 50) == (legacy$GQ >= 50)))
        checked <- check_fit(new[[j]], x$dp, y, key, legacy)
        if (i == 68) stopifnot(checked["conflicts"] == 1, checked["solutions"] == 2)
        results[[i]] <- c(samples = n, positive = sum(legacy$GQ >= 50),
                          limited = grepl("ITER_LIMIT", old[[j]][8]),
                          delta = max(abs(q - legacy$GQ)), checked)
    }
}
unlink(input)
tab <- as.data.frame(do.call(rbind, results))
cat("Legacy solver versus R\n")
print(aggregate(delta ~ limited, tab, max))
cat(sum(tab$limited), "iteration limits in", nrow(tab), "fits\n")
cat("Profile solver versus direct summation from printed VCF parameters\n")
print(sapply(tab[, c("slope", "dispersion", "tails")], max))
print(aggregate(cbind(samples, positive, conflicts, gained, lost, withheld) ~ solutions, tab, sum))
print(table(tab$solutions))
# Printed VCF parameters have six significant digits.
stopifnot(nrow(tab) == length(cases), max(tab$delta[!tab$limited]) < .02,
          max(tab$delta) < 1, max(tab$slope) < 1e-4, max(tab$dispersion) < 1e-3,
          max(tab$tails) < .02)
