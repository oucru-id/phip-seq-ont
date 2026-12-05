#!/usr/bin/env Rscript
#
# Differential enrichment with edgeR, via beer's runEdgeR wrapper.
#
# runEdgeR comes from the beer package, not from edgeR, so beer has to load
# even when BEER itself is not being run. The image this used to run in
# (bioconductor-beer 1.2.0--r42) cannot load beer at all: it fails with
# "object 'progress' is not exported by 'namespace:progressr'", which is why
# this step failed in earlier runs. A newer beer image fixes it.
#
# Hits are edgeR p-values with a Benjamini-Hochberg correction applied per
# sample. That is the correction this pipeline can most defend, because the
# p-values come from a negative binomial model of the counts rather than from
# z-scores standardised against a handful of control samples.

suppressPackageStartupMessages({
    library(beer)
    library(PhIPData)
})

args <- commandArgs(trailingOnly = TRUE)

value_of <- function(flag, default = NULL) {
    hit <- which(args == flag)
    if (length(hit) == 0) {
        if (is.null(default)) stop(sprintf("missing required argument %s", flag))
        return(default)
    }
    args[hit[1] + 1]
}

threshold    <- as.double(value_of("--threshold", "0.05"))
counts_csv   <- value_of("--counts", "dataset_counts.csv")
peptides_csv <- value_of("--peptides", "dataset_peptide_annotation_table.csv")
samples_csv  <- value_of("--samples", "dataset_sample_annotation_table.csv")
rds_out      <- value_of("--rds", "PhIPData.rds")

if (is.na(threshold) || threshold <= 0 || threshold > 1) {
    stop(sprintf("--threshold must be in (0, 1], got '%s'", threshold))
}

# beer expects its own names for the sample groups.
GROUPS <- c(empirical = "trt", beads_only = "beads", library = "ctrl")

build_phipdata <- function() {
    peptide_info <- read.csv(peptides_csv)
    sample_meta  <- read.csv(samples_csv)

    if (!"control_status" %in% colnames(sample_meta)) {
        stop("the sample annotation table has no 'control_status' column, which beer needs to tell samples from controls")
    }
    names(sample_meta)[names(sample_meta) == "control_status"] <- "group"
    mapped <- GROUPS[sample_meta$group]
    sample_meta$group <- ifelse(is.na(mapped), sample_meta$group, mapped)

    if (!any(sample_meta$group == "beads")) {
        stop("no sample has control_status 'beads_only'; edgeR needs beads-only controls to compare against")
    }

    counts_dat <- read.csv(counts_csv, row.names = 1)
    empty <- data.frame(matrix(ncol = ncol(counts_dat), nrow = nrow(counts_dat)))
    logfc_dat <- prob_dat <- empty

    rownames(counts_dat) <- rownames(logfc_dat) <- rownames(prob_dat) <-
        rownames(peptide_info) <- peptide_info$peptide_id
    colnames(counts_dat) <- colnames(logfc_dat) <- colnames(prob_dat) <-
        rownames(sample_meta) <- sample_meta$sample_id

    # date_run was a fixed date in 2021 regardless of when the run happened.
    exp_meta <- list(
        date_run = Sys.Date(),
        reads_per_sample = colSums(counts_dat)
    )

    PhIPData(counts_dat, logfc_dat, prob_dat, peptide_info, sample_meta, exp_meta)
}

message("[run-edger] building the PhIPData object")
phip_obj <- build_phipdata()
message(sprintf("[run-edger] %d peptides, %d samples", nrow(phip_obj), ncol(phip_obj)))

message("[run-edger] running edgeR")
edgeR_out <- runEdgeR(
    phip_obj,
    assay.names = c(logfc = "edgeR_logfc", prob = "edgeR_logpval")
)

message(sprintf("[run-edger] calling hits at BH-adjusted p < %g", threshold))
assay(edgeR_out, "edgeR_hits") <- apply(
    assay(edgeR_out, "edgeR_logpval"), 2,
    function(sample_column) {
        pval <- 10^(-sample_column)
        p.adjust(pval, method = "BH") < threshold
    }
)

hits_per_sample <- colSums(assay(edgeR_out, "edgeR_hits"), na.rm = TRUE)
message("[run-edger] hits per sample: ",
        paste(sprintf("%s %d", names(hits_per_sample), hits_per_sample), collapse = ", "))

saveRDS(edgeR_out, rds_out)
write.csv(assays(edgeR_out)$edgeR_logpval, file = "edgeR_logpval.csv")
write.csv(assays(edgeR_out)$edgeR_logfc,   file = "edgeR_logfc.csv")
write.csv(assays(edgeR_out)$edgeR_hits,    file = "edgeR_hits.csv")
message("[run-edger] done")
