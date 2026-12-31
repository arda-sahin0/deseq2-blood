#' Find genes whose expression differs between groups of samples
#'
#' Runs the standard DESeq2 analysis and returns what `results(DESeq(dds))` would give, computed by a
#' compiled port of DESeq2.
#'
#' As in DESeq2, numeric columns in the design are measurements, whose fold change is per unit; all
#' other columns are categories, and the first level of a factor is its reference. Center and scale
#' large measurements. Interactions and design matrices are not supported.
#'
#' @param counts Raw read counts: a matrix or data frame with genes as rows and samples as columns.
#'   Or a `DESeqDataSet`, which brings its own samples and design.
#' @param samples A data frame with one row per sample. If its row names are the sample names, they are
#'   matched to the columns of `counts`; otherwise the rows must be in the same order.
#' @param design A formula naming the columns to account for, such as `~ batch + condition`.
#' @param contrast The comparison, as in DESeq2: `c("condition", "treated", "control")` gives
#'   fold changes that are positive where treated is higher. By default, the last level of the last
#'   variable in the design is compared with its first level.
#' @param shrink If `TRUE`, also give fold changes shrunken with the method of
#'   `lfcShrink(type = "apeglm")`, for ranking and plots.
#' @param alpha The adjusted p-value cutoff you will use, as in DESeq2's `results()`. It does not remove
#'   genes from the result; the filtering step aims to find the most genes at this cutoff.
#' @param lfcThreshold Test for a change larger than this log2 fold change, instead of any change, as in
#'   DESeq2's `results()` with `altHypothesis = "greaterAbs"`. For example, `log2(1.5)` asks for more
#'   than 1.5 times, up or down.
#' @return A data frame with one row per gene: `baseMean`, `log2FoldChange`, `lfcSE`, `stat`, `pvalue`,
#'   `padj` and `dispersion`, and with `shrink` also `shrunkLFC` and `shrunkSD`. `NA` marks values that
#'   DESeq2 leaves out on purpose. The attributes `compared`, `sizeFactors`, `genesRefitted`,
#'   `meanCountFilter`, `dispersionTrend`, `alpha`, `lfcThreshold` and `priorScale` describe the run.
#' @examples
#' set.seed(1)
#' mean <- 2^rnorm(1000, 6, 2)
#' counts <- matrix(rnbinom(6000, mu = mean, size = 1 / (0.1 + 4 / mean)), ncol = 6,
#'                  dimnames = list(paste0("gene", 1:1000), paste0("s", 1:6)))
#' samples <- data.frame(condition = factor(rep(c("control", "treated"), each = 3)),
#'                       row.names = colnames(counts))
#' res <- deseq2(counts, samples, ~ condition, contrast = c("condition", "treated", "control"))
#' head(res[order(res$pvalue), ])
#' @useDynLib deseq2blood, .registration = TRUE
#' @export
deseq2 <- function(counts, samples, design, contrast = NULL, shrink = FALSE, alpha = 0.1, lfcThreshold = 0) {
  for (cutoff in list(alpha, lfcThreshold)) {
    if (!is.numeric(cutoff) || length(cutoff) != 1L) stop("alpha and lfcThreshold must each be one number")
  }
  given <- NULL
  if (inherits(counts, "DESeqDataSet")) {
    if (!missing(samples) || !missing(design)) stop("a DESeqDataSet already has its samples and design")
    dataset <- unpack(counts)
    counts <- dataset$counts
    samples <- dataset$samples
    design <- dataset$design
    given <- dataset$size_factors
  }
  counts <- check_counts(counts)
  model <- describe(counts, samples, design, contrast)
  out <- .Call(call_blood, counts[, model$order, drop = FALSE], enc2utf8(model$texts), isTRUE(shrink),
               as.double(alpha), as.double(lfcThreshold))
  if (out[[1]] == 2L) stop(out[[2]])
  if (out[[1]] != 1L) stop("the DESeq2 library failed: ", out[[2]])

  table <- out[[3]]
  colnames(table) <- c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj", "dispersion",
                       "shrunkLFC", "shrunkSD")
  if (!isTRUE(shrink)) table <- table[, 1:7, drop = FALSE]
  result <- as.data.frame(table)
  if (!is.null(rownames(counts))) rownames(result) <- rownames(counts)
  factors <- numeric(ncol(counts))
  factors[model$order] <- out[[4]]
  names(factors) <- colnames(counts)
  if (!is.null(given) && !isTRUE(all.equal(unname(given), unname(factors), tolerance = 1e-6))) {
    warning("the size factors stored in the DESeqDataSet were not used; the standard ones were estimated instead")
  }
  attr(result, "compared") <- if (is.null(model$compared)) out[[2]] else model$compared
  attr(result, "sizeFactors") <- factors
  attr(result, "genesRefitted") <- as.integer(out[[5]][1])
  attr(result, "meanCountFilter") <- out[[5]][2]
  local <- out[[5]][4] == 1
  if (local) message("note: the usual dispersion curve did not fit these data, so a local regression was used, as in DESeq2")
  attr(result, "dispersionTrend") <- if (local) "local" else "parametric"
  attr(result, "alpha") <- alpha
  attr(result, "lfcThreshold") <- lfcThreshold
  if (isTRUE(shrink)) attr(result, "priorScale") <- out[[5]][3]
  result
}

unpack <- function(dds) {
  if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) stop("reading a DESeqDataSet needs SummarizedExperiment")
  present <- SummarizedExperiment::assayNames(dds)
  for (unsupported in intersect(c("normalizationFactors", "weights"), present)) {
    stop("the DESeqDataSet has ", unsupported, ", which are not supported")
  }
  samples <- as.data.frame(SummarizedExperiment::colData(dds))
  list(counts = SummarizedExperiment::assay(dds, "counts"), samples = samples,
       design = dds@design, size_factors = samples$sizeFactor)
}

check_counts <- function(counts) {
  if (is.data.frame(counts)) {
    odd <- names(counts)[!vapply(counts, is.numeric, NA)]
    if (length(odd)) stop("column '", odd[1], "' of counts is not numeric; gene names belong in the row names")
  }
  counts <- as.matrix(counts)
  if (!is.numeric(counts)) stop("counts must be numeric")
  if (!length(counts)) stop("counts is empty")
  if (!all(is.finite(counts)) || any(counts < 0) || any(counts != floor(counts))) {
    stop("counts must be whole numbers, zero or more, without missing values: use raw, not normalised, counts")
  }
  if (max(counts) >= 2^53) stop("counts are too large")
  if (anyDuplicated(colnames(counts))) stop("counts has several columns with the same sample name")
  if (anyDuplicated(rownames(counts))) stop("counts has several rows with the same gene name")
  storage.mode(counts) <- "double"
  counts
}

# Turns the samples and design into the texts that library.blood reads, and says in which order to pass
# the samples: there, the first group seen is the reference and the last one is compared with it.
describe <- function(counts, samples, design, contrast) {
  if (!is.data.frame(samples)) samples <- as.data.frame(samples)
  named <- !is.null(colnames(counts)) && .row_names_info(samples) > 0L
  if (named) {
    if (!setequal(colnames(counts), rownames(samples))) {
      if (!is.null(rownames(counts)) && all(rownames(samples) %in% rownames(counts))) {
        stop("counts has samples as rows; it needs genes as rows, so pass t(counts)")
      }
      odd <- c(setdiff(colnames(counts), rownames(samples)), setdiff(rownames(samples), colnames(counts)))
      stop("counts and samples must have the same samples; only in one of them: ", toString(utils::head(odd, 5)))
    }
    samples <- samples[colnames(counts), , drop = FALSE]
  } else if (nrow(samples) != ncol(counts)) {
    stop("counts has ", ncol(counts), " columns, but samples has ", nrow(samples), " rows")
  }

  if (!inherits(design, "formula")) stop("design must be a formula, such as ~ batch + condition")
  if (length(design) != 2L) stop("the design formula must have nothing before the ~")
  parsed <- stats::terms(design)
  variables <- attr(parsed, "term.labels")
  if (!length(variables)) stop("the design has nothing to compare")
  if (any(attr(parsed, "order") > 1L)) stop("interactions in the design are not supported")
  if (attr(parsed, "intercept") == 0L || !is.null(attr(parsed, "offset"))) {
    stop("designs without an intercept, or with an offset, are not supported")
  }
  variables <- gsub("^`|`$", "", variables)
  absent <- setdiff(variables, names(samples))
  if (length(absent)) {
    stop("samples has no column called '", absent[1], "'; it has: ", toString(names(samples)))
  }

  groups <- c("", "")
  if (!is.null(contrast)) {
    if (!is.character(contrast) || length(contrast) != 3L || anyNA(contrast)) {
      stop("contrast must have three names, such as c(\"condition\", \"treated\", \"control\")")
    }
    if (!contrast[1] %in% variables) stop("'", contrast[1], "' is not in the design")
    # The same model with the compared variable written last.
    variables <- c(setdiff(variables, contrast[1]), contrast[1])
    groups <- contrast[2:3]
  }
  last <- variables[length(variables)]

  columns <- list()
  for (v in variables) {
    column <- samples[[v]]
    if (anyNA(column)) stop("column '", v, "' of samples has missing values")
    if (is.numeric(column)) {
      if (any(!is.finite(column))) stop("column '", v, "' of samples has infinite values")
      if (all(column == floor(column))) {
        message("'", v, "' holds whole numbers and is treated as a measurement; if it is a category, use factor(", v, ")")
      }
      columns[[v]] <- sprintf("%.17g", column)
    } else {
      columns[[v]] <- droplevels(as.factor(column))
    }
  }
  order <- seq_len(nrow(samples))
  compared <- NULL
  if (is.factor(columns[[last]])) {
    if (is.null(contrast)) {
      order <- order(columns[[last]])
      shown <- levels(columns[[last]])
      compared <- paste(last, shown[length(shown)], "with", shown[1])
    }
  } else if (!is.null(contrast)) {
    stop("leave out contrast: '", last, "' is a measurement, and its fold change is per unit")
  }

  text <- vapply(columns, as.character, character(nrow(samples)))
  dim(text) <- c(nrow(samples), length(columns))
  everything <- c(variables, text, groups)
  if (any(grepl("[\t\r\n]", everything))) stop("names and groups cannot contain tabs or line breaks")
  if (any(grepl("[+~]|^number\\(", variables))) stop("column names in the design cannot contain + or ~")
  lines <- c(paste(c("sample", variables), collapse = "\t"),
             apply(cbind(seq_along(order), text[order, , drop = FALSE]), 1, paste, collapse = "\t"))
  is_number <- !vapply(columns, is.factor, NA)
  written <- paste(ifelse(is_number, paste0("number(", variables, ")"), variables), collapse = " + ")
  list(texts = c(paste0(paste(lines, collapse = "\n"), "\n"), written, groups), order = order, compared = compared)
}
