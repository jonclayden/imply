## OffsetWalker: traversal of a subset of dimensions, reporting the memory
## offset, the linear position and the per-dimension location at each step,
## all maintained incrementally by its odometer

## These are internal probes for now, like those in test-12-iterator.R
walkerTrace <- imply:::walkerTrace
walkerLocationAfterEnd <- imply:::walkerLocationAfterEnd

## What each step should report, worked out independently in R
expected <- function (dims, strides, start = 0) {
    positions <- seq(start, prod(dims) - 1)
    locations <- arrayInd(positions + 1, dims) - 1L
    storage.mode(locations) <- "integer"
    list(offset = as.numeric(locations %*% strides), position = as.numeric(positions),
         location = locations)
}

## --- A full walk --------------------------------------------------------

## Contiguous strides: offset and position coincide, and the location is the
## usual array index
dims <- c(3L, 4L, 2L)
strides <- c(1L, 3L, 12L)
trace <- walkerTrace(dims, strides)
expect_equal(trace, expected(dims, strides))
expect_equal(trace$offset, trace$position)

## Permuted strides, as when walking a subset of a larger array's dimensions:
## the location still follows the walked dimensions, fastest first
strides <- c(8L, 1L, 4L)
expect_equal(walkerTrace(dims, strides), expected(dims, strides))

## A signed stride walks that axis backwards in memory, but the location along
## it still counts up from zero
strides <- c(-1L, 3L, 12L)
expect_equal(walkerTrace(dims, strides), expected(dims, strides))

## A single dimension
expect_equal(walkerTrace(5L, 2L), expected(5L, 2L))

## --- Starting part way through ------------------------------------------

## seek() sets the location as well as the offset, so a chunk of work can
## start anywhere and track where it is from there
dims <- c(3L, 4L, 2L)
strides <- c(1L, 3L, 12L)
for (start in c(1, 2, 3, 11, 12, 23))
    expect_equal(walkerTrace(dims, strides, start), expected(dims, strides, start),
                 info = paste("start", start))

## --- Edge cases ---------------------------------------------------------

## Once next() has reported the end, the location stays at the last position
expect_equal(walkerLocationAfterEnd(c(3L, 4L, 2L), c(1L, 3L, 12L)), c(2L, 3L, 1L))

## A zero-extent dimension means there is nothing to visit
trace <- walkerTrace(c(3L, 0L, 2L), c(1L, 3L, 0L))
expect_equal(length(trace$position), 0L)
expect_equal(dim(trace$location), c(0L, 3L))
