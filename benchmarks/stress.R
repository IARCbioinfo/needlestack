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
    extra_flags <- if (first$extra) c("--extra-robust", "--extra-min", "0.1") else "--no-extra-robust"
    run <- function(option = NULL) {
        out <- system2(binary, c("annotate", "--quiet", "--min-dp", 1, "--min-ao", 1,
                                 "--p-adjust", "bh", extra_flags, option, shQuote(input)),
                       stdout = TRUE)
        records <- strsplit(out[!startsWith(out, "#")], "\t")
        stopifnot(is.null(attr(out, "status")), length(records) == length(group))
        records
    }
    old <- run("--legacy-model")
    current <- run()
    new <- run(c("--solver", "profile"))
    for (j in seq_along(group)) {
        i <- group[j]
        stopifnot(as.integer(old[[j]][2]) == i, as.integer(current[[j]][2]) == i,
                  as.integer(new[[j]][2]) == i)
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
        # Verify the advisory flag independently of compatibility scores.
        rec <- current[[j]]
        keep <- x$dp > 0
        if (isTRUE(legacy$extra_rob)) keep <- keep & y <= .2 * x$dp
        empty <- all(y[keep] == 0)
        stopifnot(grepl("ZERO_BACKGROUND", rec[8]) == empty)
        sig_cur <- as.numeric(info(rec, "SIG"))
        sig_old <- as.numeric(info(old[[j]], "SIG"))
        kkt_diverged <- !identical(info(rec, "ERR"), info(old[[j]], "ERR")) ||
                        !identical(info(rec, "SIG"), info(old[[j]], "SIG"))
        stopifnot(info(rec, "FIT") == "COMPAT",
                  grepl("SINGLE_SUPPORT", rec[8]) == (sum(y[keep] > 0) == 1))
        actual <- as.numeric(c(info(rec, "SLOPE_RES"), info(rec, "DISP_RES")))
        expected <- residuals_nb(x$dp[keep], y[keep], as.numeric(info(rec, "ERR")),
                                 sig_cur, profile = FALSE)
        stopifnot(all(is.finite(actual)),
                  grepl("SLOPE_RESIDUAL", rec[8]) == (abs(actual[1]) > 1e-6),
                  grepl("DISPERSION_RESIDUAL", rec[8]) == (abs(actual[2]) > 1e-6))
        if (!kkt_diverged) {
            stopifnot(identical(q, values(rec, key)))
        } else {
            p_cur <- pnbinom(y - 1, mu = x$dp * as.numeric(info(rec, "ERR")),
                             size = 1 / sig_cur, lower.tail = FALSE)
            q_exp <- pmin(1000, -10 * log10(pmax(1e-100, p.adjust(p_cur, "BH"))))
            stopifnot(max(abs(values(rec, key) - q_exp)) < .01)
        }
        diff <- abs(actual - expected)
        results[[i]] <- c(samples = n, positive = sum(legacy$GQ >= 50),
                          limited = grepl("ITER_LIMIT", old[[j]][8]),
                          empty = empty, compat_positive = sum(values(rec, key) >= 50, na.rm = TRUE),
                          kkt_diverged = kkt_diverged, kkt_fixed = sig_cur > sig_old,
                          residual = grepl("RESIDUAL", rec[8]), single = grepl("SINGLE_SUPPORT", rec[8]),
                          slope_diff = unname(diff[1]), dispersion_diff = unname(diff[2]),
                          delta = max(abs(q - legacy$GQ)), checked)
    }
}
unlink(input)
tab <- as.data.frame(do.call(rbind, results))
cat("Legacy solver versus R\n")
print(aggregate(delta ~ limited, tab, max))
cat(sum(tab$limited), "iteration limits in", nrow(tab), "fits\n")
cat("Default versus historical scores and independent residuals\n")
print(aggregate(cbind(samples, positive, compat_positive, residual, single) ~ empty, tab, sum))
print(table(limited = tab$limited, residual = tab$residual))
print(sapply(tab[, c("slope_diff", "dispersion_diff")], max))
cat("Profile solver versus direct summation from printed VCF parameters\n")
print(sapply(tab[, c("slope", "dispersion", "tails")], max))
print(aggregate(cbind(samples, positive, conflicts, gained, lost, withheld) ~ solutions, tab, sum))
print(table(tab$solutions))
cat("Case 68, historical QVAL at different iteration limits\n")
x <- cases[[68]]
limits <- c(30, 60, 100, 200)
print(setNames(vapply(limits, function(limit) {
    glmrob.nb(x$ao, x$dp, min_coverage = 1, min_reads = 1, extra_rob = FALSE,
              maxit = limit)$GQ[1]
}, 0), limits))
# Printed VCF parameters have six significant digits. Pin the exact 59 cohorts
# (out of 350) where compat's negative-endpoint dispersion rule diverges from legacy.
expected_diverged <- c(
    3L, 9L, 22L, 24L, 28L, 30L, 35L, 36L, 37L, 39L, 42L, 48L, 54L, 55L, 57L,
    68L, 77L, 85L, 90L, 91L, 92L, 93L, 95L, 99L, 103L, 109L, 118L, 120L, 126L, 153L,
    157L, 165L, 182L, 183L, 184L, 185L, 186L, 197L, 200L, 219L, 223L, 230L, 238L, 242L, 246L,
    257L, 272L, 280L, 281L, 282L, 287L, 303L, 304L, 309L, 322L, 328L, 334L, 335L, 336L
)
stopifnot(nrow(tab) == length(cases), identical(which(tab$kkt_diverged == 1), expected_diverged),
          max(tab$delta[!tab$limited]) < .02,
          max(tab$slope_diff) < 1e-4, max(tab$dispersion_diff) < 1e-3,
          max(tab$delta) < 1, max(tab$slope) < 1e-4, max(tab$dispersion) < 1e-3,
          max(tab$tails) < .02)
