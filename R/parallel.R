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
#' Work is never divided twice. Within a forked process, whether started by
#' this package or by something like [parallel::mclapply()], everything runs
#' serially whatever number of threads is asked for, and `resolveThreads()`
#' returns 1. Besides avoiding using far more cores than intended, this is a
#' matter of safety, since threads cannot reliably be used after forking.
#'
#' @section Random numbers:
#' A function that uses random numbers gives reproducible results in parallel,
#' if [set.seed()] is called first, whichever generator is in use. The results
#' are the same for any number of threads greater than one, but they differ
#' from the serial ones, because the calls no longer draw from a single
#' sequence. The state of the generator in the main R session is updated, so
#' that subsequent results will differ, but only if the function did use
#' random numbers.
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

maxBlocks <- 256L

## Run the compiled loop over the whole call space, or over chunks of it in
## forked workers. The call space is everything in the margins, or just those
## positions `selected`, given as linear indices of type double
runOverMargin <- function (x, margin, wrapped, callNames, simplify, nCalls, threads, progress = NULL,
                           selected = NULL)
{
    ## One compiled loop serves all three representations; only the accessor
    ## it reads through differs. A packed image is widened to double during
    ## the gather, and an absent sparse location becomes a zero, so the
    ## function being applied never learns how the image was stored
    run <- if (isPackedImage(x))
        function (from, to, report, every)
            applyOverMarginPacked(x@values, x@storageType, x@dims, margin, wrapped,
                                  x@slope, x@intercept, callNames, simplify, from, to,
                                  report, every, layoutArg(x), selected)
    else if (isSparseImage(x))
        function (from, to, report, every)
            applyOverMarginSparse(x@mask, x@values, x@dims, spatial(x), margin, wrapped,
                                  callNames, simplify, from, to, report, every, layoutArg(x), selected)
    else
        function (from, to, report, every)
            applyOverMargin(x, margin, wrapped, callNames, simplify, from, to, report, every, selected)

    ## Around a hundred updates is smooth without the callback itself becoming
    ## part of the cost
    report <- if (is.null(progress)) NULL else progress$report
    every <- if (is.null(progress)) 0 else max(1L, as.integer(nCalls %/% 100L))

    if (threads <= 1L || nCalls <= 1L || !canFork())
        return(run(0, -1, report, every))

    ## The calls are divided into blocks, each with its own random number stream,
    ## and the blocks between workers. There are enough blocks to share out
    ## evenly, but their number must not depend on the number of workers
    blocks <- rangeChunks(0, nCalls, maxBlocks)
    random <- randomStreams(length(blocks))
    before <- randomState()

    ## Part of the work is occasionally left over for the main process, in which
    ## case it must not be marked as a worker, for the sake of compiled code that
    ## is first loaded within one: see Fork.h. Nothing in a worker is
    ## parallelised further
    mainProcess <- Sys.getpid()
    runBlocks <- function (range)
    {
        if (Sys.getpid() != mainProcess)
            Sys.setenv(IMPLY_WORKER = Sys.getpid())
        else
            on.exit(setRandomState(before))

        parts <- list()
        randomised <- FALSE
        for (i in seq(range[1L] + 1, range[2L]))
        {
            setRandomState(random$streams[[i]])
            parts <- c(parts, list(run(blocks[[i]][1L], blocks[[i]][2L], NULL, 0)))
            randomised <- randomised || !identical(randomState(), random$streams[[i]])
        }
        list(parts = parts, randomised = randomised)
    }

    ## Without progress there is nothing to come back for, so everything goes out
    ## at once. With it, the work is batched so the parent regains control often
    ## enough to advance the bar. Workers report nothing: they are separate
    ## processes, and several writing to one console would interleave
    nBlocks <- length(blocks)
    batches <- if (is.null(report)) list(c(0, nBlocks))
               else rangeChunks(0, nBlocks, min(50L, max(1L, nBlocks %/% threads)))
    results <- list()

    for (batch in batches)
    {
        shares <- rangeChunks(batch[1L], batch[2L], threads)
        results <- c(results, parallel::mclapply(shares, runBlocks, mc.cores = length(shares), mc.set.seed = FALSE))
        if (!is.null(report))
            report(blocks[[batch[2L]]][2L])
    }

    ## A worker that failed leaves an error, or nothing at all, in place of its
    ## results, which combineParts() will report
    succeeded <- vapply(results, is.list, NA)
    if (any(vapply(results[succeeded], `[[`, NA, "randomised")))
        setRandomState(random$after)
    combineParts(do.call(c, lapply(results, function (r) if (is.list(r)) r$parts else list(r))))
}
