# Numerical reference for stress.R. Evaluate the original estimating equations
# directly, without splines, recurrence, quadrature or a root finder.
residuals_nb <- function(dp, y, error, sigma, profile = TRUE, clamp_bounds = TRUE) {
    mu <- dp * error
    r <- 1 / sigma
    expected <- function(m) {
        sd <- sqrt(m * (1 + sigma * m))
        j <- seq(max(0, ceiling(m - 5 * sd)), floor(m + 5 * sd))
        mass <- dnbinom(j, mu = m, size = r)
        z <- j - m
        w <- pmax(0, 1 - (z / (5 * sd))^2)^2 * mass
        keep <- abs(z) < 3 * sd
        v <- pmax(0, 1 - (z[keep] / (3 * sd))^2)^2 * mass[keep]
        psi <- digamma(j[keep] + r) - digamma(r) - log1p(m / r) - z[keep] / (m + r)
        c(sum(z * w), sum(z^2 * w), sum(v * psi))
    }
    ex <- vapply(unique(mu), expected, numeric(3))[, match(mu, unique(mu)), drop = FALSE]
    d <- y - mu
    scale <- 1 + sigma * mu
    sd <- sqrt(mu * scale)
    w <- pmax(0, 1 - (d / (5 * sd))^2)^2
    if (profile) stopifnot(sum(w > 0) > length(y) / 2)
    slope <- sum((w * d - ex[1, ]) / scale) / sum(ex[2, ] / scale^2)
    v <- pmax(0, 1 - (d / (3 * sd))^2)^2
    psi <- digamma(y + r) - digamma(r) - log1p(mu / r) - d / (mu + r)
    score <- sum(v * psi - ex[3, ]) / (sum(abs(v * psi)) + sum(abs(ex[3, ])))
    # The dispersion score differentiates with respect to size = 1/sigma.
    if (clamp_bounds && sigma == .001) score <- min(0, score)
    if (clamp_bounds && sigma == 10) score <- max(0, score)
    c(slope = slope, dispersion = score)
}

initial_error_nb <- function(dp, y) {
    low <- y[y / dp < .1]
    max(.1, if (length(low)) mean(low) else .1) / mean(dp)
}

info <- function(fields, key) {
    parts <- strsplit(fields[8], ";", fixed = TRUE)[[1]]
    value <- parts[startsWith(parts, paste0(key, "="))]
    if (!length(value)) return(NULL)
    stopifnot(length(value) == 1)
    substring(value, nchar(key) + 2)
}

values <- function(fields, key) {
    column <- match(key, strsplit(fields[9], ":", fixed = TRUE)[[1]])
    stopifnot(!is.na(column))
    v <- vapply(strsplit(fields[-(1:9)], ":", fixed = TRUE), "[", "", column)
    v[v == "."] <- NA_character_
    as.numeric(v)
}

check_fit <- function(fields, dp, y, key, legacy, p_adjust = "bh") {
    keep <- dp > 0
    if (isTRUE(legacy$extra_rob)) keep <- keep & y <= .2 * dp
    q <- values(fields, key)
    status <- info(fields, "FIT")
    if (all(y[keep] == 0)) {
        stopifnot(status == "NO_BACKGROUND", all(is.na(q)),
                  info(fields, "ERR") == ".", info(fields, "SIG") == ".")
        return(c(solutions = 0, slope = 0, dispersion = 0, tails = 0, conflicts = 0,
                 gained = 0, lost = 0, withheld = sum(legacy$GQ >= 50)))
    }
    stopifnot(status %in% c("INTERIOR", "SIG_MIN", "SIG_MAX"))
    models <- matrix(c(as.numeric(info(fields, "ERR")), as.numeric(info(fields, "SIG"))), nrow = 1)
    other <- info(fields, "OTHER_FITS")
    if (length(other)) {
        params <- strsplit(other, "[/|]")[[1]]
        models <- rbind(models, matrix(as.numeric(params), ncol = 2, byrow = TRUE))
        # Two distinct conditional rates can share a dispersion boundary.
        ds <- diff(models[, 2])
        stopifnot(all(ds > 0 | (ds == 0 & diff(models[, 1]) > 0)),
                  grepl("MULTIPLE_FITS", fields[8]))
    }
    stopifnot(all(models[, 1] > 0 & models[, 1] <= 1),
              all(models[, 2] >= .001 & models[, 2] <= 10))
    residuals <- abs(apply(models, 1, function(m) residuals_nb(dp[keep], y[keep], m[1], m[2])))
    scores <- apply(models, 1, function(m) {
        p <- pnbinom(y - 1, mu = dp * m[1], size = 1 / m[2], lower.tail = FALSE)
        adj <- if (p_adjust == "bh") p.adjust(p, "BH") else p
        -10 * log10(pmax(1e-100, adj))
    })
    lo <- hi <- q
    if (length(other)) {
        lo <- values(fields, "QVAL_LO")
        hi <- values(fields, "QVAL_HI")
    }
    delta <- max(abs(q - scores[, 1]), abs(lo - apply(scores, 1, min)),
                 abs(hi - apply(scores, 1, max)))
    stopifnot(all(is.finite(q)), all(lo <= q & q <= hi))
    conflict <- lo < 50 & hi >= 50
    c(solutions = nrow(models), slope = max(residuals[1, ]), dispersion = max(residuals[2, ]),
      tails = delta, conflicts = sum(conflict), gained = sum(lo >= 50 & legacy$GQ < 50),
      lost = sum(hi < 50 & legacy$GQ >= 50), withheld = sum(conflict & legacy$GQ >= 50))
}
