## Random numbers in forked workers. A worker starts with a copy of the main
## process's generator, so left alone they would all draw the same numbers.
## The parallel package's remedy is to reseed them unpredictably, so that
## set.seed() has no effect, or, for L'Ecuyer-CMRG, to use streams that start
## from the same place every time, since the main generator never moves on.
##
## Instead, each block of calls has its own L'Ecuyer-CMRG stream, whatever
## generator is in use, starting from a point drawn from the main one. How calls
## are divided into blocks does not depend on the number of workers, so neither
## do the results. The main generator is advanced only if the function turns
## out to have used random numbers, as it would have been serially

randomState <- function () get0(".Random.seed", envir = globalenv(), inherits = FALSE)

setRandomState <- function (state)
{
    if (!is.null(state))
        assign(".Random.seed", state, envir = globalenv())
    else if (!is.null(randomState()))
        rm(".Random.seed", envir = globalenv())
}

## One stream per block, and the state the main generator should be left in if
## any of them are used. Its current state is unaffected
randomStreams <- function (count)
{
    before <- randomState()
    on.exit(setRandomState(before))

    ## The state of the L'Ecuyer generator is six integers. The first element
    ## of .Random.seed encodes the kinds of generator: the last two digits are
    ## for the uniform one, 07 being L'Ecuyer, and the rest, which are for normal
    ## deviates and sampling, are kept
    start <- as.integer(1 + floor(stats::runif(6L) * (.Machine$integer.max - 1)))
    after <- randomState()
    stream <- c(after[1L] %/% 100L * 100L + 7L, start)

    streams <- vector("list", count)
    for (i in seq_len(count))
    {
        streams[[i]] <- stream
        stream <- parallel::nextRNGStream(stream)
    }
    list(streams = streams, after = after)
}
