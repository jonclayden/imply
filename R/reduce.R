#' Built-in reductions
#'
#' `imreduce()` computes a summary over the margins of an image without
#' calling back into R for each one. That matters for two reasons: there is no
#' per-call interpreter overhead, and (since nothing touches R) the loop can
#' run on worker threads. `imapply()` recognises the equivalent base functions
#' and routes calls here automatically where the answer is the same, rounding
#' error and a few edge cases aside; see [imapply()].
#'
#' Accumulation is done in double mode whatever the values are stored as, so
#' the answer does not depend on the storage type. Nor does it depend on the
#' number of threads.
#'
#' Note that for the arithmetic reductions this may not agree with the base
#' equivalent to the last bit: R accumulates `sum()` and `mean()` in long
#' double, which on some platforms is wider than double, and `mean()` makes a
#' second pass to refine its answer. Rounding error grows slowly with the number
#' of values, so relative differences are typically around `1e-15` for a few
#' dozen values, and `1e-14` for hundreds of thousands. They can be larger for a
#' sum or mean in which positive and negative values almost cancel, but are
#' still tiny relative to the values themselves.
#'
#' `"var"` is the variance of the values, as `var(as.vector(x))` would give.
#' It is not [stats::var()] applied to a sub-array, which for a matrix returns
#' a covariance matrix.
#'
#' @param x An image, or any array.
#' @param margin The dimensions to retain, by number or name, as for
#'   [base::apply()].
#' @param what The reduction: one of `"sum"`, `"mean"`, `"min"`, `"max"`,
#'   `"range"`, `"prod"`, `"var"`, `"sd"`, `"which.min"`, `"which.max"`,
#'   `"any"`, `"all"` or `"countNA"`.
#' @param na.rm Whether to ignore missing values. `"which.min"` and
#'   `"which.max"` always do, like their base equivalents.
#' @param threads Number of threads, or `NULL` for the default. See
#'   [parallelism].
#' @return A vector or array, shaped over `margin` as [base::apply()] would
#'   shape it. `"range"` yields two values per call, so it gains a leading
#'   dimension. `"which.min"` and `"which.max"` give `NA` where there is no
#'   value that is not missing.
#' @name imreduce
NULL

## Names as imreduce() knows them, against the functions imapply() will
## recognise as equivalent. Most are base, but var and sd come from stats
reductionSources <- c(sum = "base", mean = "base", min = "base", max = "base",
                      range = "base", prod = "base", var = "stats", sd = "stats",
                      which.min = "base", which.max = "base", any = "base", all = "base")

reductionNames <- names(reductionSources)

#' @rdname imreduce
#' @export
imreduce <- function (x, margin, what, na.rm = FALSE, threads = NULL)
{
    what <- match.arg(what, c(reductionNames, "countNA"))

    dims <- dim(x)
    if (is.null(dims))
        dims <- length(x)
    reduceMargins(x, resolveMargin(margin, length(dims), dimnames(x)), what, na.rm, threads)
}

## Does the work of imreduce(), given its margin in canonical form. As for
## applyMargins(), the reduction can be restricted to certain positions
reduceMargins <- function (x, margin, what, na.rm, threads, selected = NULL)
{
    nThreads <- resolveThreads(threads)

    values <- if (isPackedImage(x))
        reduceOverMarginPacked(x@values, x@storageType, x@dims, margin, what,
                               x@slope, x@intercept, na.rm, nThreads, layoutArg(x), selected)
    else if (isSparseImage(x))
        reduceOverMarginSparse(x@mask, x@values, x@dims, spatial(x), margin, what, na.rm, nThreads,
                               layoutArg(x), selected)
    else
        reduceOverMargin(if (isDenseImage(x)) as.array(x) else x, margin, what, na.rm, nThreads, selected)

    shape <- marginShape(x, margin, selected)
    marginDims <- shape$marginDims
    marginNames <- shape$marginNames

    ## which.min and which.max report positions, which are whole numbers
    if (what %in% c("which.min", "which.max", "countNA"))
        values <- as.integer(values)
    else if (what %in% c("any", "all"))
        values <- as.logical(values)

    if (what == "range")
        return(array(values, c(2L, marginDims),
                     leadingNames(NULL, marginNames, shape$callNames, length(marginDims))))

    ## With no margins at all, the whole image has been reduced to one value
    if (length(marginDims) < 2L)
    {
        if (length(marginNames) > 0L)
            names(values) <- marginNames[[1L]]
        return(values)
    }

    array(values, marginDims, marginNames)
}

## The base functions imapply() will route to imreduce(), keyed by the name
## imreduce() knows them under. Populated on load, since the functions have to
## be compared by identity
knownReductions <- new.env(parent = emptyenv())

registerReductions <- function ()
{
    for (name in reductionNames)
        assign(name, getExportedValue(reductionSources[[name]], name), envir = knownReductions)
    invisible(NULL)
}

## Only these are routed automatically. Those that involve comparison rather
## than arithmetic give bit-identical answers to base::apply(), with ties going
## to the first value exactly as which.min() and which.max() do. The exception
## is a sub-array with no non-missing values, where base R gives a zero-length
## position, or warns about an infinite extreme. We give NA and stay quiet, by
## design, rather than pay to reproduce that. Likewise, any and all give base R's
## answers, but without its warning about coercing double data to logical.
##
## sum, mean and sd agree only to within rounding error, because R accumulates
## in long double, which may be wider than double, and mean() makes a second
## pass. That is far below the noise in any image, and matching it exactly would
## mean an interpreter call per sub-array, which is many times slower
##
## Deliberately absent:
##
##   prod       long double also has a greater range, so a product that
##              overflows or underflows part-way through could differ by far
##              more than rounding error
##
##   var        not the same function at all. var() of a matrix is a
##              covariance matrix, whereas imreduce() gives the variance of the
##              values, as var(as.vector(x)) would
##
## Both remain available through imreduce() itself, which is documented
## as computing in double with its own accumulation order.
routedReductions <- c("min", "max", "range", "which.min", "which.max", "any", "all",
                      "sum", "mean", "sd")

routableReduction <- function (fun, x, extras, simplify)
{
    if (!simplify)
        return(NULL)
    if (length(extras) > 0L && !(identical(names(extras), "na.rm") &&
                                 (isTRUE(extras$na.rm) || isFALSE(extras$na.rm))))
        return(NULL)

    ## imreduce() always works in double, so routing integer or logical data
    ## would generally change the type of the answer: sum() of integers is an
    ## integer, and min() preserves its input type. But any() and all() are
    ## logical regardless.
    ##
    ## A packed image is always widened to double on the way out, whatever it
    ## is stored as, so it is routable regardless
    values <- if (isPackedImage(x)) 1.0 else if (isSparseImage(x)) x@values else x
    candidates <- if (is.double(values)) routedReductions
                  else if (is.integer(values) || is.logical(values)) c("any", "all")

    for (name in candidates)
    {
        ## The position functions have no na.rm argument, so passing one is an
        ## error, which is left to them to raise
        if (identical(fun, get(name, envir = knownReductions)))
            return(if (length(extras) > 0L && startsWith(name, "which")) NULL else name)
    }

    NULL
}
