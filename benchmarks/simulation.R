#!/usr/bin/env Rscript
# A separate low-frequency challenge. Scores use the annotation path, so this
# evaluates the count model without alignment, BAQ, strand or pairing effects.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1 || (length(args) == 2 && args[2] == "--high-dispersion"))
high <- length(args) == 2
seeds <- if (high) 43001:43005 else 42001:42005
binary <- normalizePath(args[1], mustWork = TRUE)
source("benchmarks/equations.R")
options(width = 160)
n <- 40
design <- expand.grid(depth = c(100, 500, 5000, 50000), af = c(0, .001, .01, .05),
                      replicate = 1:500)
header <- c("##fileformat=VCFv4.3", paste0("##contig=<ID=panel,length=", nrow(design), ">"),
            '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
            '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">',
            paste(c("#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT",
                    paste0("s",seq_len(n))), collapse = "\t"))
make_cohort <- function(seed) {
    set.seed(seed)
    lapply(seq_len(nrow(design)), function(i) {
        dp <- round(runif(n, .6, 1.4) * design$depth[i])
        rate <- 10^runif(1, -5, -2)
        dispersion <- if (high) 10^runif(1, 0, 1) else 10^runif(1, -3, 0)
        y <- pmin(dp, rnbinom(n, mu = dp * rate, size = 1 / dispersion))
        y[1] <- y[1] + rbinom(1, dp[1] - y[1], design$af[i])
        cells <- paste0(dp, ":", dp - y, ",", y)
        row <- paste(c("panel", i, ".", "A", "C", ".", "PASS", ".", "DP:AD", cells), collapse = "\t")
        # All depths exceed 30. Use the same candidate gate and BH threshold
        # to isolate the effect of estimating the background from the cohort.
        p <- pnbinom(y - 1, mu = dp * rate, size = 1 / dispersion, lower.tail = FALSE)
        known <- max(y) >= 3 & p.adjust(p, "BH") <= 1e-5
        list(row = row, known = known, background_reads = sum(y[-1]))
    })
}
input <- tempfile(fileext = ".vcf")
run <- function(mode) {
    out <- tempfile(fileext = ".vcf")
    status <- system2(binary, c("annotate", "-t", 4, "--p-adjust", "bh",
                                "--no-extra-robust", "--solver", mode, shQuote(input)),
                      stdout = out)
    stopifnot(status == 0L)
    raw <- readLines(out)
    unlink(out)
    sites <- strsplit(raw[!startsWith(raw, "#")], "\t")
    stopifnot(length(sites) == nrow(design))
    lapply(seq_along(sites), function(i) {
        fields <- sites[[i]]
        stopifnot(as.integer(fields[2]) == i)
        q <- lo <- hi <- values(fields, "QVAL")
        if (length(info(fields, "OTHER_FITS"))) {
            lo <- values(fields, "QVAL_LO")
            hi <- values(fields, "QVAL_HI")
        }
        fit <- info(fields, "FIT")
        stopifnot(length(q) == n, isTRUE(fit %in% c("SKIPPED", "LEGACY", "COMPAT", "INTERIOR",
                  "SIG_MIN", "SIG_MAX", "UNRESOLVED")), !grepl("INV_REF", fields[8]),
                  all(is.na(q) == (fit %in% c("SKIPPED", "UNRESOLVED"))),
                  all(is.na(q) | (lo <= q & q <= hi)))
        err <- info(fields, "ERR")
        sig_str <- info(fields, "SIG")
        sig <- if (sig_str == ".") NA_real_ else as.numeric(sig_str)
        disp_res <- if (mode == "compat" && fit == "COMPAT") as.numeric(info(fields, "DISP_RES")) else NA_real_
        list(hit = !is.na(lo) & lo >= 50, conflict = !is.na(lo) & lo < 50 & hi >= 50,
             primary = !is.na(q) & q >= 50, fit = fit, q = q, err = err, sig = sig,
             disp_res = disp_res, limited = grepl("ITER_LIMIT", fields[8]))
    })
}
results <- do.call(rbind, lapply(seeds, function(seed) {
    cohort <- make_cohort(seed)
    writeLines(c(header, vapply(cohort, "[[", "", "row")), input)
    legacy <- run("legacy")
    compat <- run("compat")
    profile <- run("profile")
    counts <- vapply(seq_along(cohort), function(i) {
        signal <- design$af[i] > 0
        null <- seq_len(n) > as.integer(signal)
        a <- compat[[i]]
        b <- profile[[i]]
        # Compatibility mode preserves exact legacy scores unless the KKT
        # boundary fix (a < 0 && b < 0) changed the dispersion trajectory.
        if (identical(a$err, legacy[[i]]$err) && identical(a$sig, legacy[[i]]$sig)) {
            stopifnot(all(is.na(a$q) == is.na(legacy[[i]]$q)),
                      identical(a$q, legacy[[i]]$q) ||
                          max(abs(a$q - legacy[[i]]$q), na.rm = TRUE) <= 0.002)
        } else {
            stopifnot(a$fit == "COMPAT",
                      legacy[[i]]$sig == 0.001 || a$sig > legacy[[i]]$sig ||
                          abs(a$disp_res) <= 1e-6 || legacy[[i]]$limited || a$err == "1")
        }
        known <- cohort[[i]]$known
        lost <- signal && a$hit[1] && !b$hit[1]
        stopifnot((a$fit == "SKIPPED") == (b$fit == "SKIPPED"))
        c(targets = signal, compat = signal && a$hit[1], profile = signal && b$hit[1],
          primary = signal && b$primary[1], known = signal && known[1],
          withheld = signal && b$conflict[1], lost = lost, lost_conflict = lost && b$conflict[1],
          lost_known = lost && known[1], lost_upper = lost && b$fit == "SIG_MAX",
          lost_no_reads = lost && cohort[[i]]$background_reads == 0,
          gained = signal && !a$hit[1] && b$hit[1],
          negatives = sum(null), fp_compat = sum(null & a$hit), fp_profile = sum(null & b$hit),
          fp_primary = sum(null & b$primary), fp_known = sum(null & known),
          null_conflict = sum(null & b$conflict), unresolved = b$fit == "UNRESOLVED",
          skipped = b$fit == "SKIPPED")
    }, numeric(20))
    background <- cut(vapply(cohort, "[[", 0, "background_reads"), c(-1, 0, 4, 19, Inf),
                      labels = c("0", "1-4", "5-19", "20+"))
    data.frame(seed = seed, depth = design$depth, af = design$af, background, t(counts))
}))
unlink(input)
counts <- results[, 5:ncol(results)]
print(aggregate(counts, results[c("depth", "af")], sum))
print(aggregate(counts, results["seed"], sum))
print(aggregate(counts[c("targets", "compat", "primary", "profile", "lost", "gained")],
                results["background"], sum))
cat("Pure null cohorts\n")
print(colSums(counts[results$af == 0, c("negatives", "fp_compat", "fp_primary",
                                       "fp_profile", "fp_known")]))
cat("All cohorts\n")
print(colSums(counts))
