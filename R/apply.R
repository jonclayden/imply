#' Apply a function over an image
#'
#' `imapply()` is a memory-efficient analogue of [base::apply()]. It gives the
#' same answer, with minor exceptions described below, but where `apply()`
#' permutes the whole array into a fresh copy before looping, `imapply()`
#' gathers each sub-array directly through the stride vector. Peak memory is
#' therefore the input plus the result, rather than twice the input plus the
#' result, which matters once an image is larger than a comfortable fraction of
#' memory.
#'
#' The remaining functions differ only in how much of the *space* they hand to
#' `fun` at a time: a single location for `voxelApply()`, a one-dimensional
#' line for `lineApply()`, and a two-dimensional slice for `sliceApply()`.
#'
#' In every case the values held at each location travel with the unit. So for
#' an image with a time series at each location, `voxelApply()` passes one
#' series, `lineApply()` passes a line's worth of series, and `sliceApply()`
#' passes a slice's worth:
#'
#' \preformatted{
#'   dim(x) = 4 x 5 x 6 x 10, spatial = 3
#'
#'   voxelApply(x, f)           f sees  10 values
#'   lineApply(x, f, axis = 1)  f sees  4 x 10
#'   sliceApply(x, f, axis = 3) f sees  4 x 5 x 10
#' }
#'
#' `axis` always names a spatial dimension, but means what the name of each
#' function implies: a line *runs along* its axis, whereas a slice is *cut
#' across* its axis. Use `imapply()` directly to iterate over a non-spatial
#' dimension, such as applying a function to each volume in a time series.
#'
#' @section Differences from `apply()`:
#' Results are identical to those of [base::apply()], except when `sum`,
#' `mean`, `sd`, `min`, `max`, `range`, `which.min`, `which.max`, `any` or
#' `all` is applied to double-precision data. These are handled by
#' [imreduce()], which is much faster when there are many sub-arrays, but
#' differs from base R as follows.
#'
#' - `sum`, `mean` and `sd` agree with base R to within rounding error, rather
#'   than exactly. See [imreduce()] for details.
#' - For a sub-array with no non-missing values, where base R behaves quirkily,
#'   `which.min` and `which.max` give `NA`. In base R they give a zero-length
#'   result, which generally turns the whole result into a list. Similarly,
#'   `min`, `max` and `range` give infinite values, as in base R when missing
#'   values are removed, but without a warning.
#' - `any` and `all` do not warn that values are being coerced to logical.
#'
#' Wrapping the function, as in `function(x) mean(x)`, avoids the special
#' handling and gives base R's result.
#'
#' @param x An image or a plain array.
#' @param margin The dimensions to retain, by number or name, as for
#'   [base::apply()].
#' @param fun A function to apply.
#' @param ... Further arguments to `fun`.
#' @param simplify Whether to simplify the result to an array where possible.
#' @param threads Number of threads to use, or `NULL` to consult
#'   `getOption("imply.threads")`. See [parallelism].
#' @param progress `FALSE` for none, `TRUE` for a text progress bar showing
#'   the percentage complete and the rate in voxels per second, or a function
#'   of `(done, total)`.
#' @param axis For `lineApply()`, the axis lines run along; for `sliceApply()`,
#'   the axis slices cut across.
#' @param mask For `voxelApply()`, a logical or numeric array over the
#'   spatial dimensions, an image, or `NULL` for none; see [asMaskVector()].
#'   Locations outside it are not visited at all, and the values there are not
#'   unpacked if the image is packed or sparse.
#' @param fill The value given to locations outside `mask`. If the mask selects
#'   nothing, `fun` is not called, and the result has this value everywhere, with
#'   a single value per location.
#' @return For `imapply()`, as [base::apply()]. For `voxelApply()`,
#'   `lineApply()` and `sliceApply()` applied to an image, a dense image when
#'   the function returns a single value per location, line or slice,
#'   respectively, and otherwise as for `imapply()`. The geometry of the
#'   result is that of `x` with the axes traversed removed, each remaining
#'   location being placed at the centre of the line or slice it summarises,
#'   so [centre()] is unchanged. A plain array in gives a plain array out.
#' @name imapply
NULL

#' @rdname imapply
#' @export
imapply <- function (x, margin, fun, ..., simplify = TRUE, threads = NULL, progress = FALSE)
{
    fun <- match.fun(fun)

    dims <- dim(x)
    if (is.null(dims))
        dims <- length(x)
    margin <- resolveMargin(margin, length(dims), dimnames(x))

    ## Wrapping here means the compiled loop only ever calls a function of one
    ## argument, so the call can be built once and reused
    wrapped <- function (v) fun(v, ...)

    applyMargins(x, margin, fun, wrapped, list(...), simplify, threads, progress)
}

## The dimensions of a result over the given margins, and the names that go with
## them. Selected positions are treated as a single dimension
marginShape <- function (x, margin, selected = NULL)
{
    dims <- dim(x) %||% length(x)
    dimNames <- dimnames(x)
    list(marginDims = if (is.null(selected)) dims[margin] else length(selected),
         marginNames = if (is.null(selected)) dimNames[margin],
         callDims = dims[-margin],
         callNames = dimNames[-margin])
}

## Does the work of imapply(), given its margin in canonical form, and the function
## both as it was given and `wrapped` up with its other arguments, `extras`. The
## function can be applied only at certain positions within the margins, given as
## linear indices, in which case the result is shaped as if they were all of a
## single margin
applyMargins <- function (x, margin, fun, wrapped, extras, simplify, threads, progress, selected = NULL)
{
    dims <- dim(x) %||% length(x)
    shape <- marginShape(x, margin, selected)
    marginDims <- shape$marginDims
    marginNames <- shape$marginNames
    callDims <- shape$callDims
    callNames <- shape$callNames
    nCalls <- prod(marginDims)

    ## Tested before routing, because base::apply() calls the function once on
    ## a dummy sub-array to establish the type of an empty result, and the
    ## compiled kernels have nothing to say about that
    if (nCalls == 0L)
    {
        dummy <- array(vector(typeof(x), 1L), dim = c(prod(callDims), 1L))
        value <- wrapped(if (length(callDims) < 2L) dummy[, 1L] else array(dummy[, 1L], callDims, callNames))

        if (is.null(value))
            return(value)
        if (length(marginDims) < 2L)
            return(value[1L][-1L])
        return(array(value, marginDims, marginNames))
    }

    unit <- progressUnit(x, dims, margin)

    ## The compiled code can't get at a dense image's values without R making a
    ## copy of them all, so if only some are needed they are extracted first.
    ## Packed and sparse images are read in place
    if (!is.null(selected) && isDenseImage(x))
    {
        x <- as.array(x)
        dim(x) <- c(prod(dims[margin]), prod(callDims))
        x <- x[selected, , drop = FALSE]
        dim(x) <- c(nCalls, callDims)
        if (!is.null(callNames))
            dimnames(x) <- c(list(NULL), callNames)
        margin <- 1L
        selected <- NULL
    }

    ## A recognised reduction is answered by the compiled kernel instead, which
    ## avoids an interpreter call per sub-array and can use worker threads. The
    ## check is conservative, so the answer changes only by rounding error, or
    ## where a sub-array has no non-missing values, as documented
    routed <- routableReduction(fun, x, extras, simplify)
    reporter <- newProgress(progress, nCalls, unit)
    if (!is.null(reporter))
        on.exit(reporter$close(), add = TRUE)

    if (!is.null(routed))
    {
        ## The kernel cannot report as it goes, but completion is still noted
        result <- reduceMargins(x, margin, routed, isTRUE(extras$na.rm), threads, selected)
        if (!is.null(reporter))
            reporter$report(nCalls)
        return(result)
    }

    ## Packed and sparse images are passed through untouched, since the
    ## compiled loop reads them in place. Only a dense image needs unclassing,
    ## which avoids any chance of a method being invoked during the loop
    out <- runOverMargin(if (isDenseImage(x)) as.array(x) else x, margin, wrapped, callNames, simplify,
                         nCalls, resolveThreads(threads), reporter, selected)
    shapeResult(out, marginDims, marginNames, callNames, simplify)
}

## The dimensions a margin refers to, by number, or by name where the
## dimensions have names
resolveMargin <- function (margin, nDims, dimNames)
{
    if (is.character(margin))
    {
        if (is.null(names(dimNames)))
            stop("Margin can only be given by name for an array with named dimnames")
        margin <- match(margin, names(dimNames))
        if (anyNA(margin))
            stop("Not all elements of the margin are names of dimensions")
    }
    margin <- as.integer(margin)

    if (length(margin) == 0L)
        stop("Margin must name at least one dimension")
    if (anyNA(margin) || any(margin < 1L) || any(margin > nDims))
        stop("Margin is out of range for an array with ", nDims, " dimensions")
    if (anyDuplicated(margin))
        stop("Margin contains a repeated dimension")
    margin
}

isAllNull <- function (x) is.null(x) || all(vapply(x, is.null, logical(1)))

## The dimension names of a result with several values per call, which lead.
## The new dimension takes the name of the first one that was collapsed if it
## could be the same dimension, going by the number of names each has
leadingNames <- function (innerNames, marginNames, callNames, nMargin)
{
    result <- c(list(innerNames), if (is.null(marginNames)) vector("list", nMargin) else marginNames)
    label <- names(callNames)[1L]
    if (length(label) == 1L && nzchar(label) && length(innerNames) == length(callNames[[1L]]))
        names(result) <- c(label, names(marginNames) %||% rep("", nMargin))
    if (is.null(names(result)) && isAllNull(result)) NULL else result
}

## The result-shaping rules are base::apply()'s, reproduced rather than
## reinvented so that the two agree exactly. In particular a run of calls that
## all return NULL simplifies to NULL, not to a list of NULLs
shapeResult <- function (out, marginDims, marginNames, callNames, simplify)
{
    nCalls <- prod(marginDims)
    innerNames <- NULL

    if (out$isList)
    {
        results <- out$values
        first <- results[[1L]]

        asList <- !simplify || is.recursive(first)
        innerLength <- length(first)
        innerNames <- names(first)

        if (!asList)
            asList <- any(lengths(results) != innerLength)
        if (!asList && length(innerNames) > 0L)
        {
            same <- vapply(results, function (r) identical(names(r), innerNames), NA)
            if (!all(same))
                innerNames <- NULL
        }

        ## A list that cannot be simplified is still shaped over the margins,
        ## which for more than one margin means an array of mode list
        if (asList)
        {
            values <- results
            total <- nCalls
            innerNames <- NULL
        }
        else
        {
            values <- unlist(results, recursive = FALSE)
            total <- length(values)
        }
    }
    else
    {
        values <- out$values
        total <- length(values)
    }

    if (length(marginDims) == 1L && total == nCalls)
    {
        if (!is.null(marginNames))
            names(values) <- marginNames[[1L]]
        values
    }
    else if (total == nCalls)
        array(values, marginDims, marginNames)
    else if (total > 0L && total %% nCalls == 0L)
    {
        allNames <- leadingNames(innerNames, marginNames, callNames, length(marginDims))
        array(values, c(total %/% nCalls, marginDims), allNames)
    }
    else
        values
}

#' @rdname imapply
#' @export
voxelApply <- function (x, fun, ..., mask = NULL, fill = 0, simplify = TRUE,
                        threads = NULL, progress = FALSE)
{
    nSpatial <- spatial(x)
    dims <- dim(x)
    if (is.null(dims))
        dims <- length(x)

    if (nSpatial < 1L)
        stop("Image has no spatial dimensions to apply over")
    if (nSpatial == length(dims))
        stop("Image holds a single value at each location, so there is nothing to apply over")

    if (!is.null(mask))
        return(maskedVoxelApply(x, fun, ..., mask = mask, fill = fill, simplify = simplify,
                                threads = threads, progress = progress))

    result <- imapply(x, seq_len(nSpatial), fun, ..., simplify = simplify, threads = threads, progress = progress)
    resultImage(result, x, simplify, function (geometry) geometry)
}

## A single value per location, line or slice is itself an image, whichever
## way the input was stored. Its geometry is the input's with the axes that
## were traversed removed, which `reduce` does; it is only called when the
## result really does have that shape. Anything else is returned untouched
resultImage <- function (result, x, simplify, reduce)
{
    if (!isImage(x) || !simplify || !is.atomic(result) ||
        !typeof(result) %in% c("logical", "integer", "double", "complex"))
        return(result)

    geometry <- reduce(geometry(x))
    if (length(result) != prod(geometry@dims))
        return(result)
    denseImage(array(result, geometry@dims), geometry = geometry)
}

#' @rdname imapply
#' @export
lineApply <- function (x, fun, ..., axis = 1L, simplify = TRUE, threads = NULL, progress = FALSE)
{
    nSpatial <- spatial(x)
    axis <- checkAxis(axis, nSpatial)

    if (nSpatial < 2L)
        stop("An image with one spatial dimension is a single line, so apply the function to it directly")

    ## Every spatial dimension but the axis is retained, so fun sees one line
    ## running along the axis, together with the values at each of its
    ## locations. Lines never overlap, which is what makes this decomposition
    ## safe to parallelise
    result <- imapply(x, seq_len(nSpatial)[-axis], fun, ..., simplify = simplify, threads = threads, progress = progress)
    resultImage(result, x, simplify, function (geometry) dropAxes(geometry, axis))
}

checkAxis <- function (axis, nSpatial)
{
    axis <- as.integer(axis)
    if (length(axis) != 1L || is.na(axis) || axis < 1L || axis > nSpatial)
        stop("Axis must be a single spatial dimension of the image (1 to ", nSpatial,
             "); use imapply() to iterate over a non-spatial dimension")
    axis
}

#' @rdname imapply
#' @export
sliceApply <- function (x, fun, ..., axis = 3L, simplify = TRUE, threads = NULL, progress = FALSE)
{
    nSpatial <- spatial(x)

    if (nSpatial < 3L)
        stop("Slices need three spatial dimensions; use lineApply() for a two-dimensional image")
    axis <- checkAxis(axis, nSpatial)

    ## Only the axis is retained, so fun sees the plane cut across it, together
    ## with the values at each of its locations
    result <- imapply(x, axis, fun, ..., simplify = simplify, threads = threads, progress = progress)
    resultImage(result, x, simplify, function (geometry) dropAxes(geometry, seq_len(nSpatial)[-axis]))
}


## Applying only where a mask holds. The function sees just what it would
## without the mask, but it is only called for the selected locations, whose
## values are read straight from the image. The answers are then put back where
## they came from. This is what saves work with a sparse image, since otherwise
## there is still a call for each location not stored
maskedVoxelApply <- function (x, fun, ..., mask, fill, simplify, threads, progress)
{
    dims <- dim(x)
    if (is.null(dims))
        dims <- length(x)
    nSpatial <- spatial(x)
    spatialDims <- dims[seq_len(nSpatial)]
    nLocations <- prod(spatialDims)

    selected <- asMaskVector(mask, spatialDims)
    index <- which(selected)

    fun <- match.fun(fun)

    ## A single value per location is an image if its type allows
    asResult <- function (values)
    {
        dim(values) <- spatialDims
        if (isImage(x) && typeof(values) %in% c("logical", "integer", "double", "complex"))
            denseImage(values, geometry = x)
        else
            values
    }

    ## With nothing selected the function is never called, so there is no way to
    ## know what it would return. One value per location is the usual case
    if (length(index) == 0L)
        return(if (simplify) asResult(rep_len(fill, nLocations)) else list())

    wrapped <- function (v) fun(v, ...)
    result <- applyMargins(x, seq_len(nSpatial), fun, wrapped, list(...), simplify, threads, progress,
                           selected = as.double(index))

    ## Put the answers back where they came from, leaving fill everywhere else
    if (!is.atomic(result) || length(result) %% length(index) != 0L)
        return(result)

    perLocation <- length(result) %/% length(index)
    full <- array(as.vector(fill, mode = typeof(result)), c(perLocation, nLocations))
    full[, index] <- result

    if (perLocation == 1L)
        return(asResult(full))

    dim(full) <- c(perLocation, spatialDims)
    full
}
