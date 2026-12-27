#' Parallelism
#'
#' Work is parallelised in one of two ways, according to what is being run.
#'
#' Compiled kernels run concurrently in process, using Grand Central Dispatch
#' or OpenMP where one or the other is available. Which of these was compiled
#' in is reported by `parallelBackend()`.
#'
#' An R function cannot be called from a worker thread, because R is
#' single-threaded and its interpreter is not reentrant. Applying an R function
#' is therefore parallelised by forking the R session instead, dividing the
#' calls between workers. Forked workers share the image through copy-on-write,
#' so nothing large is duplicated. Forking is unavailable on Windows, where
#' such work runs serially; the alternative, a socket cluster, would copy the
#' whole image to every worker and so defeat the purpose.
#'
#' The number of threads may be given per call, or set globally with
#' `options(imply.threads=n)`. Leaving both unset means serial, for compiled
#' kernels and R functions alike. Multi-core use is opt-in.
#'
#' Work is never divided twice. Within a forked process, whether started by this
#' package or by something like [parallel::mclapply()], everything runs
#' serially whatever number of threads is asked for, and `resolveThreads()`
#' returns 1. Besides avoiding using far more cores than intended, this is a
#' matter of safety, since threads cannot reliably be used after forking.
#'
#' @param threads A thread count, or `NULL` to consult
#'   `getOption("imply.threads")`. Leaving both unset runs serially.
#' @param options Names of further options to consult, in order, before
#'   `imply.threads`. A package building on imply can pass its own option here,
#'   so that a package-specific setting takes precedence over the general one.
#'   The same resolution is available to compiled code as
#'   `imply::resolveThreads()`, declared in `imply/RImage.h`.
#' @return `parallelBackend()` returns `"libdispatch"`, `"openmp"` or `"none"`.
#'   `canFork()` reports whether R functions can be run in parallel.
#' @name parallelism
NULL

#' @rdname parallelism
#' @export
parallelBackend <- function () parallelInfo()$backend

#' @rdname parallelism
#' @export
canFork <- function () .Platform$OS.type != "windows"

#' @rdname parallelism
#' @export
resolveThreads <- function (threads = NULL, options = character(0))
{
    resolveThreadCount(threads, as.character(options))
}

## Reassemble what the workers produced. The pieces are in call order, so this
## is a concatenation; it only has to drop to a list if the workers disagreed
## about the shape of a result, which the serial path would also have done
combineParts <- function (parts)
{
    if (length(parts) == 1L)
        return(parts[[1L]])

    failed <- vapply(parts, inherits, NA, "try-error")
    if (any(failed))
        stop("Applying the function in parallel failed: ",
             conditionMessage(attr(parts[[which(failed)[1L]]], "condition")))
    if (any(vapply(parts, is.null, NA)))
        stop("A worker process ended without returning a result; it may have crashed or run out of memory")

    flat <- !vapply(parts, function (p) p$isList, NA)
    lengths <- vapply(parts, function (p) p$elementLength, numeric(1))

    if (all(flat) && length(unique(lengths)) == 1L && !is.na(lengths[1L]))
        return(list(values = unlist(lapply(parts, `[[`, "values"), recursive = FALSE, use.names = FALSE),
                    elementLength = lengths[1L],
                    isList = FALSE))

    asLists <- lapply(parts, function (part) {
        if (part$isList)
            return(part$values)
        n <- length(part$values) / part$elementLength
        if (n == 0)
            return(list())
        unname(split(part$values, rep(seq_len(n), each = part$elementLength)))
    })

    list(values = unlist(asLists, recursive = FALSE, use.names = FALSE),
         elementLength = NA_real_,
         isList = TRUE)
}

## Run the compiled loop over the whole call space, or over chunks of it in
## forked workers
runOverMargin <- function (x, margin, wrapped, callNames, simplify, nCalls, threads, progress = NULL)
{
    ## One compiled loop serves all three representations; only the accessor
    ## it reads through differs. A packed image is widened to double during
    ## the gather, and an absent sparse location becomes a zero, so the
    ## function being applied never learns how the image was stored
    run <- if (isPackedImage(x))
        function (from, to, report, every)
            applyOverMarginPacked(x@values, x@storageType, x@dims, margin, wrapped,
                                  x@slope, x@intercept, callNames, simplify, from, to,
                                  report, every, layoutArg(x))
    else if (isSparseImage(x))
        function (from, to, report, every)
            applyOverMarginSparse(x@mask, x@values, x@dims, spatial(x), margin, wrapped,
                                  callNames, simplify, from, to, report, every, layoutArg(x))
    else
        function (from, to, report, every)
            applyOverMargin(x, margin, wrapped, callNames, simplify, from, to, report, every)

    ## Marks the process as a worker, for the sake of compiled code that is first
    ## loaded within it: see Fork.h. Nothing in a worker is parallelised further
    runInWorker <- function (range)
    {
        Sys.setenv(IMPLY_WORKER = Sys.getpid())
        run(range[1L], range[2L], NULL, 0)
    }

    ## Around a hundred updates is smooth without the callback itself becoming
    ## part of the cost
    report <- if (is.null(progress)) NULL else progress$report
    every <- if (is.null(progress)) 0 else max(1L, as.integer(nCalls %/% 100L))

    if (threads <= 1L || nCalls <= 1L || !canFork())
        return(run(0, -1, report, every))

    chunks <- rangeChunks(0, nCalls, threads)
    if (length(chunks) == 1L)
        return(run(0, -1, report, every))

    ## Without progress there is nothing to come back for, so the whole call
    ## space goes out at once
    if (is.null(report))
        return(combineParts(parallel::mclapply(chunks, runInWorker, mc.cores = length(chunks))))

    ## With progress, the work is batched so the parent regains control often
    ## enough to advance the bar. Workers report nothing: they are separate
    ## processes, and several writing to one console would interleave
    batches <- rangeChunks(0, nCalls, min(50L, max(1L, nCalls %/% threads)))
    parts <- list()

    for (batch in batches)
    {
        pieces <- rangeChunks(batch[1L], batch[2L], threads)
        parts <- c(parts, parallel::mclapply(pieces, runInWorker, mc.cores = length(pieces)))
        report(batch[2L])
    }

    combineParts(parts)
}
