#!/usr/bin/env Rscript
#
# Bayesian enrichment estimation with BEER, continuing from the edgeR step.
#
# BEER runs an MCMC per sample, so it is far slower than edgeR and is off by
# default. It reads the PhIPData object edgeR wrote, which is why it cannot run
# without the edgeR step.
#
# A peptide is called enriched when its posterior probability exceeds the
# threshold, or when it is "super-enriched": present in a sample that was run
# but with a missing posterior, which is how BEER reports peptides too enriched
# to model. The threshold was fixed at 0.5 in the script and is now an argument.

suppressPackageStartupMessages({
    library(beer)
    library(PhIPData)
})

args <- commandArgs(trailingOnly = TRUE)

value_of <- function(flag, default) {
    hit <- which(args == flag)
    if (length(hit) == 0) return(default)
    args[hit[1] + 1]
}

threshold <- as.double(value_of("--threshold", "0.5"))
rds_in    <- value_of("--rds", "PhIPData.rds")
rds_out   <- value_of("--rds-out", "PhIPData.rds")

if (is.na(threshold) || threshold <= 0 || threshold >= 1) {
    stop(sprintf("--threshold must be in (0, 1), got '%s'", threshold))
}
if (!file.exists(rds_in)) {
    stop(sprintf("%s does not exist; BEER continues from the edgeR step", rds_in))
}

edgeR_out <- readRDS(rds_in)

assay_locations <- c(
    phi   = "beer_fc_marg",
    phi_Z = "beer_fc_cond",
    Z     = "beer_prob",
    c     = "sampleInfo",
    pi    = "sampleInfo"
)

message("[run-beer] running brew; this samples an MCMC per non-control sample")
beer_out <- brew(edgeR_out, assay.names = assay_locations)

was_run <- matrix(
    rep(beer_out$group != "beads", each = nrow(beer_out)),
    nrow = nrow(beer_out)
)
super_enriched <- was_run & is.na(assay(beer_out, "beer_prob"))

message(sprintf("[run-beer] calling hits at posterior probability > %g", threshold))
assay(beer_out, "beer_hits") <- assay(beer_out, "beer_prob") > threshold | super_enriched

hits_per_sample <- colSums(assay(beer_out, "beer_hits"), na.rm = TRUE)
message("[run-beer] hits per sample: ",
        paste(sprintf("%s %d", names(hits_per_sample), hits_per_sample), collapse = ", "))
message(sprintf("[run-beer] %d peptide-sample pairs were super-enriched",
                sum(super_enriched, na.rm = TRUE)))

write.csv(assays(beer_out)$beer_prob, file = "beer_prob.csv")
write.csv(assays(beer_out)$beer_hits, file = "beer_hits.csv")
saveRDS(beer_out, rds_out)
message("[run-beer] done")
