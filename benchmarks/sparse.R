#!/usr/bin/env Rscript
# Independent check of the near-ties in tests/cli.py and tests/model.cpp. At these depths and
# trial means only zero has nonzero weight under either Tukey cutoff.
source("bin/glm_rob_nb.r")
for (depth in c(100, 500)) for (d in depth + (-1:1)) {
    y <- c(if (depth == 100) 5 else 7, rep(0, 39))
    dp <- c(depth, d, rep(depth, 38))
    v1 <- glmrob.nb(y, dp, min_coverage = 30, min_reads = 3, extra_rob = FALSE)
    evaluate <- function(s) {
        slope <- function(e) {
            mu <- e * dp
            w <- (1 - mu / (25 * (1 + s * mu)))^2
            p <- dnbinom(0, mu = mu, size = 1 / s)
            sum(-mu * w * ((y == 0) - p) / (1 + s * mu))
        }
        rate <- uniroot(slope, c(.015, .05) / depth, tol = 1e-16)$root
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
    stopifnot(if (d == depth) max(abs(bounds)) < 1e-10 else all(sign(bounds) == sign(depth - d)),
              (max(abs(bounds)) <= 1e-6) == (d == depth || depth == 500))
    print(c(depth = d, v1 = unname(v1$GQ[1]), min_score = bounds[1], max_score = bounds[2],
            at_lower = unname(grid["q", 1]), at_upper = unname(grid["q", ncol(grid)])))
}
