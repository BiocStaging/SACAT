# Run from the SACAT source directory with SACAT 0.99.3 installed.
# HMP16SData 1.32.0, HMP16SData::V35(metadata = FALSE), ExperimentHub EH1118.
# Package: https://bioconductor.org/packages/HMP16SData/
# HMP data use: https://doi.org/10.1093/nar/gkaa996
# NIH sharing policy: https://commonfund.nih.gov/hmp/datareleaseguidelines
# Code credits: inst/COPYRIGHT.

# Retrieve the exact archived resource used by the V35() accessor.
archive <- tempfile(fileext = ".rda")
url <- paste0("https://mghp.osn.xsede.org/bir190004-bucket01/",
              "ExperimentHub/HMP16SData/20180328.V35.rda")
utils::download.file(url, archive, mode = "wb", quiet = TRUE)
expected_md5 <- "9cd98624dde32a452e2ed14d1218691b"
stopifnot(unname(tools::md5sum(archive)) == expected_md5)
load(archive)  # The archive contains the object V35.
unlink(archive)

# Use baseline specimens sequenced at Washington University.
sites <- c("Buccal Mucosa", "Tongue Dorsum")
samples <- as.data.frame(SummarizedExperiment::colData(V35))
eligible <- samples$VISITNO == 1L & samples$RUN_CENTER == "WUGC" &
    samples$HMP_BODY_SUBSITE %in% sites
samples <- samples[eligible, , drop = FALSE]
pairs <- table(samples$RSID, factor(samples$HMP_BODY_SUBSITE, levels = sites))
donors <- rownames(pairs)[rowSums(pairs == 1L) == 2L]

# Choose one site per donor, balancing the two groups without using counts.
set.seed(1L, kind = "Mersenne-Twister", sample.kind = "Rejection")
donors <- sample(sort(donors, method = "radix"))
assigned_sites <- rep(sites, length.out = length(donors))
index <- match(paste(donors, assigned_sites),
               paste(samples$RSID, samples$HMP_BODY_SUBSITE))
samples <- samples[index, , drop = FALSE]
stopifnot(!anyNA(index), !anyDuplicated(samples$RSID))

# Sum the original OTU counts before restricting taxa, to preserve total reads.
otu <- as.matrix(SummarizedExperiment::assay(V35)[, rownames(samples)])
reads <- colSums(otu)
tax <- as.data.frame(SummarizedExperiment::rowData(V35))
named <- tax$SUPERKINGDOM == "Bacteria" & !is.na(tax$GENUS) &
    grepl("^[A-Z][a-z]+$", tax$GENUS)
named[is.na(named)] <- FALSE
genus <- rowsum(otu[named, , drop = FALSE], as.character(tax$GENUS[named]))
genus <- genus[rowMeans(genus > 0) >= 0.20, , drop = FALSE]
storage.mode(genus) <- "integer"

metadata <- data.frame(
    site = factor(samples$HMP_BODY_SUBSITE, levels = sites),
    reads = as.integer(reads), donor = as.character(samples$RSID),
    visit = as.integer(as.character(samples$VISITNO)),
    center = as.character(samples$RUN_CENTER), sex = as.character(samples$SEX),
    row.names = rownames(samples)
)
hmp_oral <- SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = genus), colData = metadata
)
save(hmp_oral, file = "data/hmp_oral.rda", compress = "xz")

hmp_oral_fit <- SACAT::sacat_se(
    hmp_oral, ~ site, group = "site", reference = "Buccal Mucosa",
    library_size = "reads", store_plot_data = TRUE
)
save(hmp_oral_fit, file = "data/hmp_oral_fit.rda", compress = "xz")
