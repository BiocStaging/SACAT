.sacat_component_labels <- function(sa, ra, retained) {
    used <- rep("none", length(retained))
    used[sa] <- "structural_absence"
    used[ra] <- "relative_abundance"
    used[sa & ra] <- "both"
    used[!retained] <- "not_retained"
    used
}

.sacat_cauchy_p <- function(structural, abundance, retained) {
    p <- rep(NA_real_, length(retained))
    p[retained] <- 1
    sa <- structural$regular & retained
    ra <- abundance$formed & retained
    p[sa] <- structural$p[sa]
    p[ra] <- abundance$p[ra]
    both <- which(sa & ra)
    p[both] <- vapply(both, function(j) {
        cauchy_combination(c(structural$p[j], abundance$p[j]))
    }, numeric(1))
    p
}

.sacat_result_table <- function(taxa, retained, structural, abundance,
                                p_adjust_method) {
    J <- length(taxa)
    adjust_family <- function(p_values) {
        adjusted <- rep(NA_real_, J)
        family <- retained & is.finite(p_values)
        if (any(family)) {
            adjusted[family] <- stats::p.adjust(
                p_values[family], method = p_adjust_method
            )
        }
        adjusted
    }

    results <- data.frame(
        taxon = taxa,
        retained = retained,
        row.names = taxa,
        stringsAsFactors = FALSE,
        check.names = FALSE
    )

    if (!is.null(structural) && !is.null(abundance)) {
        p <- rep(NA_real_, J)
        p[retained] <- pmin(
            1, 2 * pmin(structural$p[retained], abundance$p[retained])
        )
        p_cauchy <- .sacat_cauchy_p(structural, abundance, retained)
        results$p_omnibus <- p
        results$p_adj_omnibus <- adjust_family(p)
        results$p_omnibus_cauchy <- p_cauchy
        results$p_adj_omnibus_cauchy <- adjust_family(p_cauchy)
        results$components_used <- .sacat_component_labels(
            structural$formed, abundance$formed, retained
        )
        results$components_used_cauchy <- .sacat_component_labels(
            structural$regular, abundance$formed, retained
        )
    }
    if (!is.null(structural)) {
        results$p_structural_absence <- structural$p
        results$p_adj_structural_absence <- adjust_family(structural$p)
        results$z_structural_absence <- structural$score_z
    }

    if (!is.null(abundance)) {
        results$p_relative_abundance <- abundance$p
        results$p_adj_relative_abundance <- adjust_family(abundance$p)
        results$estimate_relative_abundance <- abundance$estimate
        results$se_relative_abundance <- abundance$se
        results$z_relative_abundance <- abundance$z
    }

    results
}

.sacat_result_diagnostics <- function(Y, g, retained, structural, abundance) {
    taxa <- colnames(Y)
    diagnostics <- data.frame(
        taxon = taxa,
        retained = retained,
        n_positive_reference = colSums(Y[g == 0, , drop = FALSE] > 0),
        n_positive_comparison = colSums(Y[g == 1, , drop = FALSE] > 0),
        n_zero = colSums(Y == 0),
        row.names = taxa,
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
    if (!is.null(structural)) {
        diagnostics$formed_structural_absence <- structural$formed
        diagnostics$regular_structural_absence <- structural$regular
        diagnostics$nonregular_structural_absence <-
            structural$formed & !structural$regular
        diagnostics$reason_structural_absence <- structural$reason
        diagnostics$warning_structural_absence <- structural$warning
    }
    if (!is.null(abundance)) {
        diagnostics$formed_relative_abundance <- abundance$formed
        diagnostics$reason_relative_abundance <- abundance$reason
        diagnostics$warning_relative_abundance <- abundance$warning
    }
    if (!is.null(structural) && !is.null(abundance)) {
        diagnostics$formed_omnibus <-
            structural$formed | abundance$formed
    }

    diagnostics
}

.sacat_method_settings <- function(
        settings, structural_quadrature_points, abundance_quadrature_points) {
    if (settings$component %in% c("all", "structural_absence")) {
        settings$structural_method <- paste(
            "two-stage zero-truncated/detection stacked estimating-function",
            "test with nuisance orthogonalization and adaptive",
            "Gauss-Hermite quadrature"
        )
        settings$structural_quadrature_Q <- structural_quadrature_points
        settings$structural_derivative_base <- 1e-4
        settings$structural_derivative_reference_n <- 120L
    }
    if (settings$component %in% c("all", "relative_abundance")) {
        settings$relative_abundance_method <- paste(
            "zero-truncated conditional-mark estimation of the",
            "depth-aware present-conditional mean-log-relative-abundance",
            "with target-excluded robust compositional correction"
        )
        settings$abundance_quadrature_Q <- abundance_quadrature_points
        settings$abundance_derivative_base <- 1e-4
        settings$abundance_derivative_reference_n <- 120L
        settings$abundance_score_tolerance <- 1e-8
        settings$abundance_jacobian_condition_limit <- 1e12
        settings$abundance_variance <- "centered HC0 sandwich"
        settings$abundance_test <- "sandwich-adjusted profile likelihood ratio"
        settings$abundance_reference_distribution <-
            "chi-squared with one degree of freedom"
        settings$abundance_reference_method <- paste(
            "target-excluded least-trimmed-squares-initialized",
            "Gaussian kernel mode"
        )
    }
    if (settings$component == "all") {
        settings$omnibus <- "Bonferroni minimum-p"
        settings$sensitivity_omnibus <- "equal-weight Cauchy combination"
    }

    settings
}
