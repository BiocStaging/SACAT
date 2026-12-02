#' Buccal and tongue microbiomes from the Human Microbiome Project
#'
#' First-visit oral 16S rRNA gene counts from healthy adult participants in
#' the Human Microbiome Project (HMP). The example compares the lining of
#' the cheek (buccal mucosa) with the upper surface of the tongue (dorsum).
#'
#' @format A [SummarizedExperiment::SummarizedExperiment-class] with 41
#'   bacterial genera in rows and 61 specimens in columns. The `counts`
#'   assay contains integer genus-level counts. Column names are HMP
#'   sample identifiers (PSN). The sample metadata in `colData()` include
#'   \describe{
#'     \item{`site`}{Oral site, either `Buccal Mucosa` (31 specimens) or
#'       `Tongue Dorsum` (30 specimens).}
#'     \item{`reads`}{Total reads in the complete original OTU count table
#'       for that specimen, before genus aggregation or filtering.}
#'     \item{`donor`}{Public random subject identifier (RSID).}
#'     \item{`visit`}{Visit number, 1 for all specimens.}
#'     \item{`center`}{Sequencing center, Washington University (WUGC)
#'       for all specimens.}
#'     \item{`sex`}{Sex as recorded in the public sample metadata.}
#'   }
#'
#' @details At the first visit, 61 donors had exactly one specimen from
#'   each site sequenced at WUGC. To obtain independent observations, the
#'   preparation script randomly orders those donors with a fixed seed
#'   and alternates the site retained for each donor. It sums V3--V5
#'   counts for OTUs assigned to the same named bacterial genus and keeps
#'   all genera detected in at least 20% of the selected specimens.
#'
#' @source Counts and public sample metadata come from the HMP Data
#'   Coordination Center through the Bioconductor package `HMP16SData`
#'   (version 1.32.0, `V35()`, ExperimentHub record `EH1118`,
#'   \doi{10.18129/B9.bioc.HMP16SData}). HMPDACC makes its public data
#'   available for unrestricted use (Creasy et al., 2021).
#'   `HMP16SData` is distributed under the Artistic License 2.0.
#'   The installed script `scripts/prepare_hmp_oral.R` reconstructs the
#'   dataset and its [hmp_oral_fit] from the archived count table.
#'
#' @references
#' Human Microbiome Project Consortium (2012). A framework for human
#' microbiome research. Nature, 486, 215--221. \doi{10.1038/nature11209}.
#'
#' Human Microbiome Project Consortium (2012). Structure, function and
#' diversity of the healthy human microbiome. Nature, 486, 207--214.
#' \doi{10.1038/nature11234}.
#'
#' Creasy HH, Felix V, Aluvathingal J, et al. (2021). HMPDACC: a Human
#' Microbiome Project Multi-omic data resource. Nucleic Acids Research,
#' 49, D734--D742. \doi{10.1093/nar/gkaa996}.
#'
#' @examples
#' data("hmp_oral")
#' dim(hmp_oral)
#' table(hmp_oral$site)
"hmp_oral"

#' Fitted cheek-versus-tongue microbiome comparison
#'
#' A SACAT fit to all 41 genera in [hmp_oral], using buccal mucosa as the
#' reference and tongue dorsum as the comparison. The design contains an
#' intercept and oral site. The fit uses the original OTU library sizes
#' and stores the data needed by [plot.sacat()].
#'
#' @format A `sacat` object returned by [sacat_se()]. Its `results` and
#'   `diagnostics` contain one row per genus.
#'
#' @details The preparation script fits the model with
#'   ```
#'   hmp_oral_fit <- sacat_se(
#'       hmp_oral, ~ site, group = "site", reference = "Buccal Mucosa",
#'       library_size = "reads", store_plot_data = TRUE
#'   )
#'   ```
#'
#' @source See [hmp_oral] for study provenance and preparation.
#'
#' @examples
#' data("hmp_oral_fit")
#' plot(
#'     hmp_oral_fit, features = c("Eikenella", "Actinobacillus", "Megasphaera"),
#'     group_labels = c("Cheek", "Tongue")
#' )
"hmp_oral_fit"
