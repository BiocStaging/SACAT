.sacat_count_matrix <- function(counts, taxa_are_rows) {
    raw_counts <- as.matrix(counts)
    if (length(dim(raw_counts)) != 2L || !is.numeric(raw_counts) ||
        nrow(raw_counts) < 2L || ncol(raw_counts) < 2L) {
        stop(
            "`counts` must be a numeric matrix or data frame with at least ",
            "two rows and columns.",
            call. = FALSE
        )
    }
    if (any(!is.finite(raw_counts)) || any(raw_counts < 0) ||
        any(abs(raw_counts - round(raw_counts)) > 1e-8)) {
        stop("`counts` must contain finite, non-negative integer counts.",
            call. = FALSE)
    }
    if (length(taxa_are_rows) != 1L || is.na(taxa_are_rows) ||
        !is.logical(taxa_are_rows)) {
        stop("`taxa_are_rows` must be TRUE or FALSE.", call. = FALSE)
    }
    if (isTRUE(taxa_are_rows)) {
        taxa <- rownames(raw_counts)
        samples <- colnames(raw_counts)
        Y <- t(raw_counts)
    } else {
        taxa <- colnames(raw_counts)
        samples <- rownames(raw_counts)
        Y <- raw_counts
    }
    if (is.null(taxa) || anyNA(taxa) || any(!nzchar(taxa)) ||
        anyDuplicated(taxa)) {
        stop("Taxon names must be unique and non-empty.", call. = FALSE)
    }
    if (is.null(samples) || anyNA(samples) || any(!nzchar(samples)) ||
        anyDuplicated(samples)) {
        stop("Sample names in `counts` must be unique and non-empty.",
            call. = FALSE)
    }
    colnames(Y) <- taxa
    rownames(Y) <- samples
    Y
}

.sacat_align_metadata <- function(metadata, samples) {
    if (!is.data.frame(metadata)) metadata <- as.data.frame(metadata)
    metadata_columns <- colnames(metadata)
    if (is.null(metadata_columns) || anyNA(metadata_columns) ||
        any(!nzchar(metadata_columns)) || anyDuplicated(metadata_columns)) {
        stop("`metadata` column names must be unique and non-empty.",
            call. = FALSE)
    }
    metadata_names <- rownames(metadata)
    if (is.null(metadata_names) || anyNA(metadata_names) ||
        any(!nzchar(metadata_names)) || anyDuplicated(metadata_names)) {
        stop("`metadata` must have unique, non-empty sample row names.",
            call. = FALSE)
    }
    missing_metadata <- setdiff(samples, metadata_names)
    if (length(missing_metadata)) {
        shown <- paste(
            missing_metadata[seq_len(min(5L, length(missing_metadata)))],
            collapse = ", "
        )
        suffix <- if (length(missing_metadata) > 5L) ", ..." else ""
        stop("Metadata are missing for count samples: ", shown, suffix,
            call. = FALSE)
    }
    extra_metadata <- setdiff(metadata_names, samples)
    if (length(extra_metadata)) {
        warning(
            sprintf("Ignoring %d metadata row(s) not present in `counts`.",
                    length(extra_metadata)),
            call. = FALSE
        )
    }
    metadata[samples, , drop = FALSE]
}

.sacat_covariate_matrix <- function(formula, group, metadata) {
    if (!inherits(formula, "formula") || length(formula) != 2L) {
        stop("`formula` must be a one-sided formula.", call. = FALSE)
    }
    if (length(group) != 1L || is.na(group) || !is.character(group) ||
        !(group %in% colnames(metadata))) {
        stop("`group` must name one column of `metadata`.", call. = FALSE)
    }
    if (grepl("\\|", paste(deparse(formula), collapse = ""))) {
        stop("Random-effect terms are not supported.", call. = FALSE)
    }
    terms_object <- stats::terms(formula, data = metadata)
    if (length(attr(terms_object, "offset"))) {
        stop("Offset terms are not supported in `formula`.", call. = FALSE)
    }
    missing_formula_variables <- setdiff(
        all.vars(terms_object), colnames(metadata)
    )
    if (length(missing_formula_variables)) {
        missing_names <- paste(missing_formula_variables, collapse = ", ")
        stop(
            "Every variable in `formula` must be a column of `metadata`; ",
            "missing: ", missing_names, ".", call. = FALSE
        )
    }
    if (!identical(as.integer(attr(terms_object, "intercept")), 1L)) {
        stop("`formula` must retain its intercept.", call. = FALSE)
    }
    term_labels <- attr(terms_object, "term.labels")
    factor_map <- attr(terms_object, "factors")
    unquote_name <- function(x) sub("^`(.*)`$", "\\1", x)
    group_rows <- which(unquote_name(rownames(factor_map)) == group)
    group_terms <- if (length(group_rows) == 1L) {
        which(factor_map[group_rows, ] != 0)
    } else {
        integer()
    }
    main_group_terms <- group_terms[
        colSums(factor_map[, group_terms, drop = FALSE] != 0) == 1L &
            unquote_name(term_labels[group_terms]) == group
    ]
    if (length(main_group_terms) != 1L) {
        stop("`formula` must contain `group` as one additive main effect.",
            call. = FALSE)
    }
    if (length(setdiff(group_terms, main_group_terms))) {
        stop("Interactions involving `group` are not supported.",
            call. = FALSE)
    }
    model_frame <- tryCatch(
        stats::model.frame(
            terms_object, data = metadata, na.action = stats::na.fail,
            drop.unused.levels = TRUE
        ),
        error = function(e) {
            stop("Could not construct the model from `metadata`: ",
                conditionMessage(e), call. = FALSE)
        }
    )
    model_matrix <- stats::model.matrix(terms_object, data = model_frame)
    assignment <- attr(model_matrix, "assign")
    group_term <- main_group_terms
    z <- model_matrix[
        , !(assignment %in% c(0L, group_term)), drop = FALSE
    ]
    if (!ncol(z)) z <- NULL
    if (!is.null(z) && any(!is.finite(z))) {
        stop("The covariate model matrix contains non-finite values.",
            call. = FALSE)
    }
    z
}

.sacat_library_depths <- function(library_size, metadata, Y) {
    samples <- rownames(Y)
    if (is.character(library_size)) {
        if (length(library_size) != 1L ||
            !(library_size %in% colnames(metadata))) {
            stop("Character `library_size` must name one metadata column.",
                call. = FALSE)
        }
        depth_column <- metadata[[library_size]]
        if (!is.numeric(depth_column) || is.factor(depth_column) ||
            is.logical(depth_column) || inherits(depth_column, "Date") ||
            !is.null(dim(depth_column))) {
            stop(
                "The metadata column named by `library_size` ",
                "must be a numeric vector.",
                call. = FALSE
            )
        }
        N <- as.numeric(depth_column)
        library_size_source <- paste0("metadata$", library_size)
    } else {
        if (!is.numeric(library_size) || is.factor(library_size) ||
            is.logical(library_size) || inherits(library_size, "Date") ||
            !is.null(dim(library_size))) {
            stop("Numeric `library_size` must be a vector named by sample.",
                call. = FALSE)
        }
        depth_names <- names(library_size)
        if (is.null(depth_names) ||
            length(depth_names) != length(library_size) ||
            anyNA(depth_names) || any(!nzchar(depth_names)) ||
            anyDuplicated(depth_names)) {
            stop(
                "Numeric `library_size` must have unique, ",
                "non-empty sample names.", call. = FALSE
            )
        }
        if (!all(samples %in% depth_names)) {
            stop("Named `library_size` is missing count samples.",
                call. = FALSE)
        }
        N <- as.numeric(library_size[samples])
        library_size_source <- "numeric vector"
    }
    if (length(N) != nrow(Y) || any(!is.finite(N)) || any(N <= 0) ||
        any(abs(N - round(N)) > 1e-8)) {
        stop(
            "`library_size` must provide one finite, positive integer ",
            "per sample.",
            call. = FALSE
        )
    }
    if (any(N < rowSums(Y))) {
        stop(
            "`library_size` cannot be smaller than ",
            "the corresponding count total.",
            call. = FALSE
        )
    }
    list(values = N, source = library_size_source)
}
