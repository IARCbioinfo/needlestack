#!/usr/bin/env Rscript
# Independent check of the near-tie in tests/cli.py. At these depths and
# trial means only zero has nonzero weight under either Tukey cutoff.
source("bin/glm_rob_nb.r")
y <- c(5, rep(0, 39))
for (d in 99:101) {
    dp <- c(100, d, rep(100, 38))
    v1 <- glmrob.nb(y, dp, min_coverage = 30, min_reads = 3, extra_rob = FALSE)
    evaluate <- function(s) {
        slope <- function(e) {
            mu <- e * dp
            w <- (1 - mu / (25 * (1 + s * mu)))^2
            p <- dnbinom(0, mu = mu, size = 1 / s)
            sum(-mu * w * ((y == 0) - p) / (1 + s * mu))
        }
        rate <- uniroot(slope, c(.00015, .0005), tol = 1e-16)$root
        mu <- rate * dp
        stopifnot(all(mu + 5 * sqrt(mu * (1 + s * mu)) < 1))
        w <- (1 - mu / (9 * (1 + s * mu)))^2
        psi <- -log1p(mu * s) + mu / (mu + 1 / s)
        observed <- w * psi * (y == 0)
        expected <- w * psi * dnbinom(0, mu = mu, size = 1 / s)
        score <- sum(observed - expected) / sum(abs(observed) + abs(expected))
        p <- pnbinom(y - 1, size = 1 / s, mu = mu, lower.tail = FALSE)
        c(score = score, q = -10 * log10(p.adjust(p, "BH")[1]))
    }
    grid <- vapply(10^seq(-3, 1, length.out = 1001), evaluate, numeric(2))
    bounds <- range(grid["score", ])
    stopifnot(if (d == 100) max(abs(bounds)) < 1e-10 else all(sign(bounds) == sign(100 - d)))
    print(c(depth = d, v1 = unname(v1$GQ[1]), min_score = bounds[1], max_score = bounds[2],
            at_lower = unname(grid["q", 1]), at_upper = unname(grid["q", ncol(grid)])))
}
