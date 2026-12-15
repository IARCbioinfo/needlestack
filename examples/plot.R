#!/usr/bin/env Rscript
# Render selected native call records with the original plotting routine, without refitting.
args <- commandArgs(trailingOnly = TRUE)
show_labels <- "--labels" %in% args
args <- args[args != "--labels"]
if (length(args) != 1L) stop("Usage: bcftools view calls.bcf | Rscript examples/plot.R [--labels] report.pdf")
if (file.exists(args[1])) stop("Output already exists")
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))
source(file.path(dirname(normalizePath(script)), "..", "bin", "plot_rob_nb.r"))

plot_calls <- function(path) {
    input <- file("stdin", open="r")
    on.exit(close(input))
    threshold <- 65
    labels <- NULL
    pages <- 0L
    while (length(line <- readLines(input, n=1L, warn=FALSE))) {
        if (startsWith(line, "##needlestackCall="))
            threshold <- as.numeric(sub('.*minQVAL="?([^",]+)"?,.*', "\\1", line))
        if (startsWith(line, "##")) next
        f <- strsplit(line, "\t")[[1]]
        if (f[1]=="#CHROM") {
            labels <- f[-(1:9)]
            next
        }
        if (is.null(labels)) stop("Expected a VCF header")
        tags <- strsplit(f[9], ":")[[1]]
        inverse <- "QVAL_INV" %in% tags
        score <- if (inverse) "QVAL_INV" else "QVAL"
        count <- if (inverse) "RO" else "AO"
        if (!all(c("DP",count,score,"SOR") %in% tags)) stop("Expected needlestack call output")
        values <- strsplit(f[-(1:9)], ":")
        get_field <- function(key) as.numeric(vapply(values, "[", "", match(key,tags)))
        info <- strsplit(f[8], ";")[[1]]
        if ("ERR=." %in% info) next
        stat <- function(key) as.numeric(sub("^[^=]+=", "", info[startsWith(info, paste0(key,"="))]))
        q <- get_field(score)
        fit <- list(coverage=get_field("DP"), ma_count=get_field(count),
                    coef=c(sigma=stat("SIG"), slope=stat("ERR")), GQ=q, qvalues=10^(-q/10))
        if (!any(fit$ma_count>0)) next
        if (!pages) {
            pdf(path, width=8, height=7, onefile=TRUE)
            on.exit(dev.off(), add=TRUE)
        }
        label <- sprintf("%s:%s  %s > %s%s", f[1],f[2],f[4],f[5],
                         if (inverse) " (inverted, AO axis shows RO)" else "")
        if ("QVAL_LO" %in% tags)
            label <- paste0(label, " (primary fit only, see FT and QVAL_LO)")
        plot_rob_nb(fit, 10^(-threshold/10), plot_title=label, sbs=get_field("SOR"),
                    names=labels, plot_labels=show_labels, add_contours=FALSE)
        pages <- pages + 1L
    }
    if (!pages) stop("No fitted records to plot")
    message("Plotted ", pages, " fitted allele(s)")
}
plot_calls(args[1])
