#' Find genes whose expression differs between groups of samples
#'
#' Runs the standard DESeq2 analysis and returns what `results(DESeq(dds))` would give, computed by a
#' compiled port of DESeq2.
#'
#' As in DESeq2, numeric columns in the design are measurements, whose fold change is per unit; all
#' other columns are categories, and the first level of a factor is its reference. Center and scale
#' large measurements. Design matrices are not supported.
#'
#' With an interaction such as `~ cell * drug`, the effect of drug may differ between cells. As in DESeq2,
#' the default is then the last interaction coefficient: how much the effect differs between the last
#' and first levels. `contrast = c("drug", "treated", "control")` gives the effect in the first cell.
#'
#' @param counts Raw read counts: a matrix or data frame with genes as rows and samples as columns.
#'   Or a `DESeqDataSet`, which brings its own samples and design. Or the list that `tximport` returns for
#'   Salmon or kallisto results: its estimated counts are rounded, and its average transcript lengths
#'   corrected for, as with `DESeqDataSetFromTximport`.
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
#' @param within With an interaction, where to measure the effect: `c(cell = "B")` compares the groups in
#'   cell B. In DESeq2 this takes a list contrast that adds the interaction coefficient.
#' @param between With an interaction, how much the effect differs: `c("cell", "B", "A")` gives the effect
#'   in cell B minus the effect in cell A. Use a list of these for interactions of three variables or more.
#' @param threads How many processor threads to use: all available ones by default. The results are the same.
#' @param reduced Makes the p-values those of a likelihood ratio test, as `DESeq(dds, test = "LRT", reduced)`
#'   does: whether the terms of `design` left out here matter at all. For any difference between three or
#'   more groups, use `~ batch` with the design `~ batch + condition`, or `~ 1` to leave out everything.
#'   Fold changes are still for `contrast`.
#' @return A data frame with one row per gene: `baseMean`, `log2FoldChange`, `lfcSE`, `stat`, `pvalue`,
#'   `padj` and `dispersion`, and with `shrink` also `shrunkLFC` and `shrunkSD`. `NA` marks values that
#'   DESeq2 leaves out on purpose. The attributes `compared`, `sizeFactors`, `genesRefitted`,
#'   `meanCountFilter`, `dispersionTrend`, `test`, `alpha`, `lfcThreshold` and `priorScale` describe the run.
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
deseq2 <- function(counts, samples, design, contrast = NULL, shrink = FALSE, alpha = 0.1, lfcThreshold = 0,
                   within = NULL, between = NULL, threads = NULL, reduced = NULL) {
  if (!is.null(threads) && !(is.numeric(threads) && length(threads) == 1L && isTRUE(threads >= 1 && threads == floor(threads)))) {
    stop("threads must be a whole number of 1 or more")
  }
  for (cutoff in list(alpha, lfcThreshold)) {
    if (!is.numeric(cutoff) || length(cutoff) != 1L) stop("alpha and lfcThreshold must each be one number")
  }
  given <- NULL
  lengths <- NULL
  if (inherits(counts, "DESeqDataSet")) {
    if (!missing(samples) || !missing(design)) stop("a DESeqDataSet already has its samples and design")
    dataset <- unpack(counts)
    counts <- dataset$counts
    samples <- dataset$samples
    design <- dataset$design
    given <- dataset$size_factors
    lengths <- dataset$lengths
  } else if (is.list(counts) && !is.data.frame(counts)) {
    if (!all(c("counts", "length", "countsFromAbundance") %in% names(counts))) {
      stop("counts must be a matrix, a data frame, a DESeqDataSet or the result of tximport")
    }
    if (counts$countsFromAbundance == "no") {
      lengths <- counts$length
    } else if (!counts$countsFromAbundance %in% c("scaledTPM", "lengthScaledTPM")) {
      stop("counts made with countsFromAbundance = \"", counts$countsFromAbundance, "\" are not supported, nor are they by DESeq2")
    }
    counts <- round(counts$counts)
  }
  counts <- check_counts(counts)
  if (!is.null(lengths)) {
    lengths <- as.matrix(lengths)
    if (!identical(dim(lengths), dim(counts)) || !is.numeric(lengths) || !all(is.finite(lengths) & lengths > 0)) {
      stop("the average transcript lengths must be numbers above zero, one for each count")
    }
    storage.mode(lengths) <- "double"
  }
  model <- describe(counts, samples, design, contrast, within, between, reduced)
  out <- .Call(call_blood, counts, lengths, enc2utf8(model$texts), isTRUE(shrink),
               as.double(alpha), as.double(lfcThreshold), as.double(if (is.null(threads)) 0 else threads))
  if (out[[1]] == 2L) stop(out[[2]])
  if (out[[1]] != 1L) stop("the DESeq2 library failed: ", out[[2]])

  table <- out[[3]]
  colnames(table) <- c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj", "dispersion",
                       "shrunkLFC", "shrunkSD")
  if (!isTRUE(shrink)) table <- table[, 1:7, drop = FALSE]
  result <- as.data.frame(table)
  if (!is.null(rownames(counts))) rownames(result) <- rownames(counts)
  factors <- out[[4]]
  names(factors) <- colnames(counts)
  if (!is.null(given) && !isTRUE(all.equal(unname(given), unname(factors), tolerance = 1e-6))) {
    warning("the size factors stored in the DESeqDataSet were not used; the standard ones were estimated instead")
  }
  if (model$explain) message("comparing ", out[[2]], "; choose other effects with contrast, within and between")
  attr(result, "compared") <- out[[2]]
  attr(result, "sizeFactors") <- factors
  attr(result, "genesRefitted") <- as.integer(out[[5]][1])
  attr(result, "meanCountFilter") <- out[[5]][2]
  local <- out[[5]][4] == 1
  if (local) message("note: the usual dispersion curve did not fit these data, so a local regression was used, as in DESeq2")
  attr(result, "dispersionTrend") <- if (local) "local" else "parametric"
  attr(result, "test") <- if (is.null(reduced)) "Wald" else "LRT"
  attr(result, "alpha") <- alpha
  attr(result, "lfcThreshold") <- lfcThreshold
  if (isTRUE(shrink)) attr(result, "priorScale") <- out[[5]][3]
  result
}

unpack <- function(dds) {
  if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) stop("reading a DESeqDataSet needs SummarizedExperiment")
  present <- SummarizedExperiment::assayNames(dds)
  # With average transcript lengths, DESeq2 itself makes the normalization factors, as the library does.
  measured <- "avgTxLength" %in% present
  for (unsupported in intersect(c(if (!measured) "normalizationFactors", "weights"), present)) {
    stop("the DESeqDataSet has ", unsupported, ", which are not supported")
  }
  samples <- as.data.frame(SummarizedExperiment::colData(dds))
  list(counts = SummarizedExperiment::assay(dds, "counts"), samples = samples,
       design = dds@design, size_factors = if (!measured) samples$sizeFactor,
       lengths = if (measured) SummarizedExperiment::assay(dds, "avgTxLength"))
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

# Turns the samples, design and comparison into the texts that library.blood reads.
describe <- function(counts, samples, design, contrast, within, between, reduced = NULL) {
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
  if (!length(attr(parsed, "term.labels"))) stop("the design has nothing to compare")
  if (attr(parsed, "intercept") == 0L || !is.null(attr(parsed, "offset"))) {
    stop("designs without an intercept, or with an offset, are not supported")
  }
  used <- attr(parsed, "factors") > 0L
  variables <- gsub("^`|`$", "", rownames(used))
  terms <- lapply(seq_len(ncol(used)), function(j) variables[used[, j]])
  absent <- setdiff(variables, names(samples))
  if (length(absent)) {
    stop("samples has no column called '", absent[1], "'; it has: ", toString(names(samples)))
  }

  # The library compares the last variable of the last term.
  lines <- character()
  if (!is.null(contrast)) {
    if (is.list(contrast)) stop("contrast cannot be a list; use within and between to choose effects of an interaction")
    if (!is.character(contrast) || length(contrast) != 3L || anyNA(contrast)) {
      stop("contrast must have three names, such as c(\"condition\", \"treated\", \"control\")")
    }
    if (!contrast[1] %in% variables) stop("'", contrast[1], "' is not in the design")
    with <- which(vapply(terms, function(term) contrast[1] %in% term, NA))
    alone <- with[lengths(terms[with]) == 1L]
    last <- if (length(alone)) alone else with[length(with)]
    terms <- c(terms[-last], list(c(setdiff(terms[[last]], contrast[1]), contrast[1])))
    lines <- paste(c("groups", contrast[2:3]), collapse = "\t")
  }
  compared <- utils::tail(terms[[length(terms)]], 1L)
  if (!is.null(within)) {
    if (is.null(names(within)) || !all(lengths(within) == 1L)) stop("within must be named, such as c(cell = \"B\")")
    lines <- c(lines, paste("within", names(within), vapply(within, as.character, ""), sep = "\t"))
  }
  if (!is.null(between)) {
    for (item in if (is.list(between)) between else list(between)) {
      if (length(item) != 3L || anyNA(item)) stop("between must have three names, such as c(\"cell\", \"B\", \"A\")")
      lines <- c(lines, paste(c("between", as.character(item)), collapse = "\t"))
    }
  }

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
  is_number <- !vapply(columns, is.factor, NA)
  if (!is.null(contrast) && is_number[[compared]]) {
    stop("leave out contrast: '", compared, "' is a measurement, and its fold change is per unit")
  }

  text <- vapply(columns, as.character, character(nrow(samples)))
  dim(text) <- c(nrow(samples), length(columns))
  if (any(grepl("[\t\r\n]", c(variables, text, contrast, names(within), unlist(within), unlist(between))))) {
    stop("names and groups cannot contain tabs or line breaks")
  }
  if (any(grepl("[+~]|^number\\(", variables)) || any(grepl("[:*]", unlist(terms[lengths(terms) > 1L])))) {
    stop("column names in the design cannot contain + or ~, nor : or * in an interaction")
  }
  table <- c(paste(c("sample", variables), collapse = "\t"),
             apply(cbind(seq_len(nrow(text)), text), 1, paste, collapse = "\t"))
  for (v in variables[!is_number]) lines <- c(lines, paste(c("levels", v, levels(columns[[v]])), collapse = "\t"))
  shown <- ifelse(is_number, paste0("number(", variables, ")"), variables)
  names(shown) <- variables
  written <- paste(vapply(terms, function(term) paste(shown[term], collapse = ":"), ""), collapse = " + ")
  if (!is.null(reduced)) {
    if (!inherits(reduced, "formula") || length(reduced) != 2L) stop("reduced must be a formula, such as ~ batch or ~ 1")
    simpler <- stats::terms(reduced)
    if (attr(simpler, "intercept") == 0L || !is.null(attr(simpler, "offset"))) {
      stop("designs without an intercept, or with an offset, are not supported")
    }
    kept <- character()
    if (length(attr(simpler, "term.labels"))) {
      used <- attr(simpler, "factors") > 0L
      own <- gsub("^`|`$", "", rownames(used))
      absent <- setdiff(own, variables)
      if (length(absent)) stop("reduced has '", absent[1], "', which is not in the design")
      kept <- apply(used, 2, function(uses) paste(shown[own[uses]], collapse = ":"))
    }
    lines <- c(lines, paste0("reduced\t", if (length(kept)) paste(kept, collapse = " + ") else "1"))
  }
  list(texts = c(paste0(paste(table, collapse = "\n"), "\n"), written, paste(lines, collapse = "\n")),
       explain = is.null(contrast) && is.null(within) && is.null(between) && length(terms[[length(terms)]]) > 1L)
}
