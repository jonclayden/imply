## Parallelism, both tiers.
##
## Everything defaults to serial (see chunkCount() in Parallel.h), so
## multi-core paths are only ever exercised here by asking for them
## explicitly, at no more than two threads, which is what CRAN permits during
## checks. The substantive requirement is that dividing the work never
## changes the answer.

## --- Backend reporting -----------------------------------------------------

info <- imply:::parallelInfo()
expect_true(info$backend %in% c("libdispatch", "openmp", "none"))
expect_identical(parallelBackend(), info$backend)
expect_identical(info$available, info$backend != "none")
expect_true(is.logical(canFork()) && length(canFork()) == 1L)

## --- Thread resolution -----------------------------------------------------

expect_equal(resolveThreads(NULL), 0L)
expect_equal(resolveThreads(4), 4L)
expect_equal(resolveThreads(1), 1L)
expect_error(resolveThreads(0), "positive integer")
expect_error(resolveThreads(-2), "positive integer")
expect_error(resolveThreads(NA), "positive integer")

## The global option is consulted when nothing is passed
old <- getOption("imply.threads")
options(imply.threads = 3L)
expect_equal(resolveThreads(NULL), 3L)
expect_equal(resolveThreads(2), 2L)          # an explicit value still wins
options(imply.threads = old)
expect_error(resolveThreads(integer(0)), "positive integer")
expect_equal(resolveThreads(2.7), 2L)        # truncated, as by as.integer()

## Further options are consulted in order, ahead of imply.threads, so that a
## client package's own setting takes precedence over the general one
old <- options(imply.threads = 3L, imply.test.first = NULL, imply.test.second = 5L)
expect_equal(resolveThreads(NULL, "imply.test.first"), 3L)
expect_equal(resolveThreads(NULL, c("imply.test.first", "imply.test.second")), 5L)
options(imply.test.first = 6L)
expect_equal(resolveThreads(NULL, c("imply.test.first", "imply.test.second")), 6L)
expect_equal(resolveThreads(2, "imply.test.first"), 2L)
options(imply.threads = NULL, imply.test.first = NULL)
expect_equal(resolveThreads(NULL, "imply.test.second"), 5L)
options(imply.test.second = NULL)
expect_equal(resolveThreads(NULL, "imply.test.second"), 0L)
options(imply.test.second = 0L)
expect_error(resolveThreads(NULL, "imply.test.second"), "positive integer")
options(old)

## --- Work division ---------------------------------------------------------

## Chunks are what the backend iterates over, which is how a requested thread
## count comes to mean something under libdispatch. It offers no width control
## of its own, so the bound has to come from there being only so many chunks
if (info$available)
{
    expect_equal(imply:::chunkPartition(1000, 1), 1)
    expect_equal(imply:::chunkPartition(1000, 2), 2)
    expect_equal(imply:::chunkPartition(1000, 8), 8)

    ## Never more chunks than there are items to divide
    expect_equal(imply:::chunkPartition(3, 8), 3)
    expect_equal(imply:::chunkPartition(1, 8), 1)

    ## Unset (0, or any non-positive value) means serial, not "as many as the
    ## backend feels like": a shared library can't tell whether it is already
    ## running inside somebody else's allocation, so claiming every core by
    ## default would be the wrong call. Multi-core use is opt-in
    expect_equal(imply:::chunkPartition(1000, 0), 1)
    expect_equal(imply:::chunkPartition(1000, -1), 1)
}
expect_equal(imply:::chunkPartition(0, 4), 0)

## The R-side division covers the call space exactly once, in order
for (nCalls in c(1L, 2L, 7L, 100L))
{
    for (nChunks in c(1L, 2L, 3L, 8L, 50L))
    {
        chunks <- imply:::rangeChunks(0, nCalls, nChunks)
        starts <- vapply(chunks, `[`, numeric(1), 1L)
        ends <- vapply(chunks, `[`, numeric(1), 2L)

        expect_equal(starts[1L], 0, info = paste(nCalls, nChunks))
        expect_equal(ends[length(ends)], nCalls, info = paste(nCalls, nChunks))
        expect_equal(starts[-1L], head(ends, -1L), info = paste(nCalls, nChunks))
        expect_true(length(chunks) <= max(1L, min(nChunks, nCalls)), info = paste(nCalls, nChunks))
    }
}

## --- Compiled kernels ------------------------------------------------------

## Each worker owns a disjoint range of the output, so the result must not
## depend on how many workers there were
set.seed(1)
x <- array(rnorm(8 * 9 * 10 * 3), c(8L, 9L, 10L, 3L))
reference <- aperm(x, c(3, 1, 4, 2))

for (threads in c(1L, 2L))
{
    expect_identical(imply:::permuteView(x, c(3, 1, 4, 2), threads = threads), reference,
                     info = paste("permuteView with", threads, "threads"))
}

## Including on the runtime-dimensionality path
expect_identical(imply:::permuteView(x, c(3, 1, 4, 2), forceDynamic = TRUE, threads = 2L), reference)

## --- R callbacks -----------------------------------------------------------

## An R function cannot run on a worker thread, so this tier forks instead.
## Results must still be identical to the serial ones, whatever the shape
set.seed(2)
y <- array(rnorm(12 * 13 * 20), c(12L, 13L, 20L))

## Bare sum() and mean() are answered by compiled reductions, which match base
## R only to within rounding error. Wrapping them prevents that, so that it is
## the general engine that is tested here
plainSum <- function (v, ...) sum(v, ...)
plainMean <- function (v, ...) mean(v, ...)

functions <- list(
    scalar    = plainMean,
    vector    = range,
    ragged    = function (v) seq_len(1L + (round(abs(sum(v))) %% 3L)),
    mixedType = function (v) if (mean(v) > 0) 1L else 2.5,
    null      = function (v) NULL,
    named     = function (v) c(low = min(v), high = max(v)),
    character = function (v) as.character(round(mean(v), 3)))

for (name in names(functions))
{
    for (margin in list(3L, c(1L, 2L)))
    {
        label <- paste(name, "margin", paste(margin, collapse = ","))
        serial <- imapply(y, margin, functions[[name]], threads = 1L)

        expect_identical(imapply(y, margin, functions[[name]], threads = 2L), serial,
                         info = paste(label, "parallel matches serial"))
        expect_identical(serial, apply(y, margin, functions[[name]]),
                         info = paste(label, "matches base::apply"))
    }
}

## simplify = FALSE, which forces the list path in every worker
expect_identical(imapply(y, 3, plainMean, threads = 2L, simplify = FALSE),
                 apply(y, 3, plainMean, simplify = FALSE))

## Extra arguments survive the trip to a worker
withNA <- y
withNA[1, 1, 1] <- NA
expect_identical(imapply(withNA, 3, plainMean, na.rm = TRUE, threads = 2L),
                 apply(withNA, 3, plainMean, na.rm = TRUE))

## The wrappers pass the thread count through
image <- denseImage(array(rnorm(6 * 7 * 8 * 5), c(6L, 7L, 8L, 5L)))
expect_identical(voxelApply(image, plainMean, threads = 2L), voxelApply(image, plainMean, threads = 1L))
expect_identical(lineApply(image, plainSum, axis = 1, threads = 2L), lineApply(image, plainSum, axis = 1, threads = 1L))
expect_identical(sliceApply(image, plainSum, axis = 3, threads = 2L), sliceApply(image, plainSum, axis = 3, threads = 1L))
expect_true(isDenseImage(voxelApply(image, plainMean, threads = 2L)))

## The option applies to the apply verbs too
old <- options(imply.threads = 2L)
expect_identical(imapply(y, 3, plainMean), apply(y, 3, plainMean))
options(old)

## --- Nesting ---------------------------------------------------------------

## A forked worker is already one share of the work, and the threading backends
## cannot be relied on after a fork (libdispatch crashes), so everything within
## one is serial, whether the thread count is inherited or explicit
if (canFork())
{
    old <- options(imply.threads = 2L)
    nested <- sliceApply(image, function (s) imreduce(s, 1, "sum")[1L])
    expect_identical(sliceApply(image, function (s) imapply(s, 1, max)[1L]),
                     sliceApply(image, function (s) imapply(s, 1, max)[1L], threads = 1L))
    explicit <- sliceApply(image, function (s) imreduce(s, 1, "sum", threads = 2L)[1L])
    options(old)

    expect_identical(nested, sliceApply(image, function (s) imreduce(s, 1, "sum")[1L]))
    expect_identical(explicit, nested)

    ## A worker does not fork again
    processes <- imapply(y, 3, function (s) length(unique(imapply(s, 1, function (v) Sys.getpid(), threads = 2L))),
                         threads = 2L)
    expect_true(all(processes == 1L))

    ## The same goes for a fork that imply did not make itself
    counts <- parallel::mclapply(1:2, function (i) c(resolveThreads(2L), imply:::chunkPartition(1000, 2)), mc.cores = 2L)
    expect_equal(counts, list(c(1, 1), c(1, 1)))
    expect_equal(resolveThreads(2L), 2L)

    ## A worker that dies is reported as such
    main <- Sys.getpid()
    expect_error(suppressWarnings(imapply(y, 3, function (v) {
        if (Sys.getpid() != main) tools::pskill(Sys.getpid(), tools::SIGKILL)
        1
    }, threads = 2L)), "worker process")
}

## --- Random numbers --------------------------------------------------------

## Whatever the generator, results follow set.seed(), and do not depend on the
## number of workers or on whether progress is reported
if (canFork())
{
    oldKind <- RNGkind()
    calls <- array(0, c(2L, 2L, 300L))
    draw <- function (v) rnorm(1)
    quiet <- function (done, total) NULL
    seeded <- function (...) { set.seed(1); as.vector(imapply(calls, 3, draw, ...)) }

    for (kind in c("Mersenne-Twister", "L'Ecuyer-CMRG", "Wichmann-Hill"))
    {
        RNGkind(kind)
        reference <- seeded(threads = 2L)
        expect_equal(anyDuplicated(reference), 0L, info = kind)
        expect_identical(seeded(threads = 2L), reference, info = kind)
        expect_identical(seeded(threads = 3L), reference, info = kind)
        expect_identical(seeded(threads = 7L), reference, info = kind)
        expect_identical(seeded(threads = 2L, progress = quiet), reference, info = kind)
        expect_identical(seeded(threads = 3L, progress = quiet), reference, info = kind)
        expect_identical(RNGkind()[1L], kind)

        ## The main generator moves on, so a second call gives something new
        set.seed(1)
        first <- as.vector(imapply(calls, 3, draw, threads = 2L))
        second <- as.vector(imapply(calls, 3, draw, threads = 2L))
        expect_identical(first, reference, info = kind)
        expect_false(any(second %in% first), info = kind)
        expect_false(any(rnorm(10) %in% c(first, second)), info = kind)

        ## ...but only if random numbers were used, as when running serially
        set.seed(1)
        before <- .Random.seed
        invisible(imapply(calls, 3, function (v) 1, threads = 2L))
        invisible(imapply(calls, 3, function (v) 1, threads = 2L, progress = quiet))
        expect_identical(.Random.seed, before, info = kind)
    }

    ## The generator need not have been used before
    rm(".Random.seed", envir = globalenv())
    expect_equal(anyDuplicated(as.vector(imapply(calls, 3, draw, threads = 2L))), 0L)

    RNGkind(oldKind[1L], oldKind[2L], oldKind[3L])

    ## With some numbers of calls, reporting progress leaves a remainder too small
    ## to share out, which must not mark the main process as a worker
    for (n in 2:20)
        invisible(imapply(calls[, , seq_len(n)], 3, function (v) 1, threads = 2L, progress = quiet))
    expect_equal(resolveThreads(2L), 2L)
}

## --- Partial ranges --------------------------------------------------------

## The compiled loop can be asked for part of the call space, which is what
## the workers are given. Concatenating the parts must reproduce the whole
whole <- imply:::applyOverMargin(y, 3L, function (v) mean(v))
first <- imply:::applyOverMargin(y, 3L, function (v) mean(v), from = 0, to = 8)
second <- imply:::applyOverMargin(y, 3L, function (v) mean(v), from = 8, to = 20)

expect_equal(length(first$values), 8L)
expect_equal(length(second$values), 12L)
expect_equal(c(first$values, second$values), whole$values)

## An empty range yields nothing rather than failing
empty <- imply:::applyOverMargin(y, 3L, function (v) mean(v), from = 5, to = 5)
expect_equal(length(empty$values), 0L)
