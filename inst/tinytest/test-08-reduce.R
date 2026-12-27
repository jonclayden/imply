## Built-in reductions, and the routing that sends imapply() to them.

set.seed(1)
a <- array(rnorm(12L * 13L * 20L), c(12L, 13L, 20L))

## --- Agreement with the base equivalents ------------------------------------

pairs <- list(
    list("sum",       base::sum),
    list("mean",      base::mean),
    list("min",       base::min),
    list("max",       base::max),
    list("prod",      base::prod),
    list("sd",        stats::sd),
    list("which.min", base::which.min),
    list("which.max", base::which.max))

for (pair in pairs)
{
    for (margin in list(3L, c(1L, 2L)))
    {
        label <- paste(pair[[1L]], "margin", paste(margin, collapse = ","))
        expect_equal(as.vector(imreduce(a, margin, pair[[1L]])),
                     as.vector(apply(a, margin, pair[[2L]])), info = label)
    }
}

## range yields two values per call, so it gains a leading dimension
expect_equal(imreduce(a, 3, "range"), apply(a, 3, range))
expect_equal(dim(imreduce(a, c(1, 2), "range")), c(2L, 12L, 13L))
expect_equal(imreduce(a, c(1, 2), "range"), apply(a, c(1, 2), range))

## var is the variance of the values, which for a sub-array of more than one
## dimension is not what stats::var() computes
expect_equal(imreduce(a, 3, "var")[1L], var(as.vector(a[, , 1L])))
expect_equal(as.vector(imreduce(a, 3, "var")), as.vector(imreduce(a, 3, "sd"))^2)

## Logical reductions
logical3d <- array(rep(c(TRUE, FALSE), length.out = 240L), c(4L, 6L, 10L))
expect_equal(imreduce(logical3d, 3, "any"), apply(logical3d, 3, any))
expect_equal(imreduce(logical3d, 3, "all"), apply(logical3d, 3, all))
expect_true(is.logical(imreduce(logical3d, 3, "any")))
expect_true(is.integer(imreduce(a, 3, "which.max")))

## Positions are one-based, and ties go to the first value as R's do
ties <- array(c(1, 0, 0, 1), c(2L, 2L))
expect_equal(imreduce(ties, 2, "which.min"), apply(ties, 2, which.min))
expect_equal(imreduce(ties, 2, "which.max"), apply(ties, 2, which.max))

## --- Missing values --------------------------------------------------------

withNA <- a
withNA[1L, 1L, 1L] <- NA
withNA[2L, 2L, 5L] <- NA

for (what in c("sum", "mean", "min", "max", "prod", "sd"))
{
    fn <- if (what == "sd") stats::sd else get(what, baseenv())
    expect_equal(as.vector(imreduce(withNA, 3, what)),
                 as.vector(apply(withNA, 3, fn)), info = paste(what, "with NA"))
    expect_equal(as.vector(imreduce(withNA, 3, what, na.rm = TRUE)),
                 as.vector(apply(withNA, 3, function (v) fn(v, na.rm = TRUE))),
                 info = paste(what, "with NA, removed"))
}

expect_equal(imreduce(withNA, 3, "range"), apply(withNA, 3, range))
expect_equal(imreduce(withNA, 3, "range", na.rm = TRUE),
             apply(withNA, 3, range, na.rm = TRUE))

## countNA has no base equivalent, and counts what the others would discard
expect_equal(sum(imreduce(withNA, 3, "countNA")), 2L)
expect_equal(imreduce(withNA, 3, "countNA")[1L], 1L)

## Integers and logicals mark a missing value with a reserved integer, which must
## be recognised as missing and not taken as a number. Every representation
## that can hold one is checked
integerNA <- matrix(c(1L, NA, 3L, 4L, 0L, 6L), 2L)
logicalNA <- matrix(c(TRUE, NA, FALSE, FALSE, TRUE, FALSE), 2L)
for (data in list(integerNA, logicalNA))
{
    for (x in list(data, denseImage(data), asSparse(data, spatial = 1L)))
    {
        expect_equal(imreduce(x, 1, "countNA"), c(0L, 1L))
        for (what in c("sum", "mean", "min", "max", "prod", "sd"))
        {
            fn <- if (what == "sd") stats::sd else get(what, baseenv())
            expect_equal(imreduce(x, 1, what), as.double(apply(data, 1, fn)),
                         info = paste(what, "with", typeof(data), "NA"))
            expect_equal(imreduce(x, 1, what, na.rm = TRUE), as.double(apply(data, 1, fn, na.rm = TRUE)),
                         info = paste(what, "with", typeof(data), "NA, removed"))
        }
    }
}
for (what in c("any", "all"))
    expect_identical(imreduce(logicalNA, 1, what), apply(logicalNA, 1, get(what, baseenv())), info = what)

## NaN and NA are distinguished as base R does, with NA taking precedence
notNumber <- rbind(c(1, NaN, 2), c(NaN, NA, 2), c(NA, NaN, 2), c(1, 0, 2))
for (what in c("min", "max", "range"))
    expect_identical(imreduce(notNumber, 1, what), apply(notNumber, 1, get(what, baseenv())),
                     info = paste(what, "with NaN"))

## For arithmetic on both together, base R's answer depends on the platform
for (what in c("sum", "mean", "prod"))
{
    expect_identical(imreduce(notNumber[c(1L, 4L), ], 1, what), apply(notNumber[c(1L, 4L), ], 1, get(what, baseenv())),
                     info = paste(what, "with NaN"))
    expect_identical(is.nan(imreduce(notNumber, 1, what)), c(TRUE, FALSE, FALSE, FALSE))
}
expect_equal(imreduce(notNumber, 1, "sd"), apply(notNumber, 1, sd))

## Positions skip missing values, as base R's do, whatever na.rm says. Where
## there is no other value there is no position either
expect_identical(imreduce(notNumber, 1, "which.min"), apply(notNumber, 1, which.min))
expect_identical(imreduce(notNumber, 1, "which.max"), apply(notNumber, 1, which.max))
expect_identical(imreduce(rbind(c(NA, NA), c(2, 1)), 1, "which.min"), c(NA, 2L))

## --- Precision ---------------------------------------------------------------

## A variance that is small beside the values must survive, which subtracting
## one large sum of squares from another would not allow. The reference is
## taken about the first value, since var() itself loses a little precision
## when the offset is very large
relative <- function (fn) function (v) fn(v - v[1L])
set.seed(3)
for (offset in c(0, 1e4, 1e8, 1e12))
{
    shifted <- matrix(offset + rnorm(2000L), 2L)
    expect_equal(imreduce(shifted, 1, "var"), apply(shifted, 1, relative(var)), tolerance = 1e-10,
                 info = paste("variance about", offset))
    expect_equal(imreduce(shifted, 1, "sd"), apply(shifted, 1, relative(sd)), tolerance = 1e-10,
                 info = paste("deviation about", offset))
}
expect_identical(imreduce(matrix(0.1, 2L, 10L), 1, "var"), c(0, 0))
expect_identical(imreduce(matrix(1:2, 2L, 1L), 1, "var"), c(NA_real_, NA_real_))

## --- Parallelism -----------------------------------------------------------

## Nothing here touches R, so this is the tier that can actually use threads.
## Dividing the work must not change the answer
for (what in c("sum", "mean", "min", "max", "sd", "which.max", "range"))
    expect_identical(imreduce(a, 3, what, threads = 2L), imreduce(a, 3, what, threads = 1L),
                     info = paste(what, "across threads"))

expect_identical(imreduce(a, c(1, 2), "sum", threads = 2L), imreduce(a, c(1, 2), "sum", threads = 1L))

## --- Other representations -------------------------------------------------

image <- denseImage(a)
packed <- asPacked(image, "float32")
sparse <- asSparse(denseImage(replace(a, abs(a) < 1, 0)))

expect_equal(imreduce(packed, 3, "sum"), imreduce(as.array(packed), 3, "sum"))
expect_equal(imreduce(packed, 3, "max"), imreduce(as.array(packed), 3, "max"))
expect_identical(imreduce(sparse, 3, "sum"), imreduce(as.array(sparse), 3, "sum"))
expect_identical(imreduce(sparse, 3, "which.max"), imreduce(as.array(sparse), 3, "which.max"))
expect_identical(imreduce(sparse, 3, "sum", threads = 2L), imreduce(sparse, 3, "sum", threads = 1L))

## --- Validation ------------------------------------------------------------

expect_error(imreduce(a, 3, "median"), "should be one of")
expect_error(imreduce(a, 4, "sum"), "out of range")
expect_error(imreduce(a, c(1, 1), "sum"), "repeated dimension")
expect_error(imreduce(a, integer(0), "sum"), "at least one dimension")

## --- Routing from imapply --------------------------------------------------

## Reductions based on comparison are bit-identical to the base answer
for (what in c("min", "max", "range", "which.min", "which.max"))
{
    fn <- get(what, baseenv())
    expect_identical(imapply(a, 3, fn), apply(a, 3, fn), info = paste(what, "routed"))
    expect_identical(imapply(a, c(1, 2), fn), apply(a, c(1, 2), fn), info = paste(what, "routed, two margins"))
}

## Arithmetic ones agree to within rounding error, because R accumulates in long
## double. On some platforms that is no wider than double, so an exact match
## for sum() on one machine does not imply the same on another
arithmetic <- list(sum = base::sum, mean = base::mean, sd = stats::sd)
for (what in names(arithmetic))
{
    fn <- arithmetic[[what]]
    for (margin in list(3L, c(1L, 2L)))
    {
        expect_identical(imapply(a, margin, fn), imreduce(a, margin, what), info = paste(what, "routed"))
        expect_equal(imapply(a, margin, fn), apply(a, margin, fn), tolerance = 1e-12, info = what)
        expect_identical(imapply(a, margin, function (v) fn(v)), apply(a, margin, fn), info = paste(what, "wrapped"))
    }
    expect_equal(imapply(withNA, 3, fn, na.rm = TRUE), apply(withNA, 3, fn, na.rm = TRUE), tolerance = 1e-12)
}

## Arguments that the kernels do not know about are still respected
expect_identical(imapply(a, 3, mean, trim = 0.1), apply(a, 3, mean, trim = 0.1))

## These are left alone: a product may overflow in double but not in long
## double, and var() of a matrix is a covariance matrix
expect_identical(imapply(a, 3, prod), apply(a, 3, prod))
expect_identical(imapply(a, 3, var), apply(a, 3, var))

## Routing respects na.rm, and declines anything else
expect_identical(imapply(withNA, 3, min, na.rm = TRUE), apply(withNA, 3, min, na.rm = TRUE))
expect_identical(imapply(withNA, 3, min), apply(withNA, 3, min))
expect_identical(imapply(a, 3, max, simplify = FALSE), apply(a, 3, max, simplify = FALSE))

## Missing and infinite values, and sub-arrays with nothing in them, are where a
## routed answer could most easily part company with base R's. The only
## differences should be the documented ones: a position that does not exist is
## NA, rather than of zero length, and there is no warning for an infinite
## extreme
outcome <- function (expr) suppressWarnings(tryCatch(expr, error = function (e) "error"))
orNA <- function (fn)
{
    function (...)
    {
        value <- fn(...)
        if (length(value) == 0L) NA_integer_ else value
    }
}
awkward <- list(
    `NA`        = rbind(c(3, NA, 1), c(2, 5, 0)),
    `NaN`       = notNumber,
    `all NA`    = rbind(c(NA_real_, NA), c(1, 2)),
    `only NA`   = matrix(NA_real_, 2L, 3L),
    `infinite`  = rbind(c(Inf, Inf), c(-Inf, -Inf), c(Inf, -Inf), c(NA, Inf)),
    `empty`     = matrix(0, 2L, 0L),
    `named`     = matrix(c(1, NA, 3, 4), 2L, dimnames = list(c("a", "b"), c("c", "d"))))
for (name in names(awkward))
{
    x <- awkward[[name]]
    for (what in c("min", "max", "range", "which.min", "which.max"))
    {
        fn <- get(what, baseenv())
        reference <- if (startsWith(what, "which")) orNA(fn) else fn
        expect_identical(outcome(imapply(x, 1, fn)), outcome(apply(x, 1, reference)), info = paste(what, name))
        for (na.rm in list(TRUE, FALSE, 1, NA))
            expect_identical(outcome(imapply(x, 1, fn, na.rm = na.rm)), outcome(apply(x, 1, reference, na.rm = na.rm)),
                             info = paste(what, name, "with na.rm =", na.rm))
    }
    for (what in names(arithmetic))
    {
        fn <- arithmetic[[what]]
        expect_equal(outcome(imapply(x, 1, fn)), outcome(apply(x, 1, fn)), info = paste(what, name))
        for (na.rm in list(TRUE, FALSE, 1, NA))
            expect_equal(outcome(imapply(x, 1, fn, na.rm = na.rm)), outcome(apply(x, 1, fn, na.rm = na.rm)),
                         info = paste(what, name, "with na.rm =", na.rm))
    }
}

expect_silent(imapply(awkward$`all NA`, 1, min, na.rm = TRUE))

## any() and all() are logical whatever they are applied to, so can be routed
## for every type but complex. A missing value matters only if it could change
## the answer. There is no warning about coercing double data to logical
truths <- unname(as.matrix(expand.grid(c(NA, 0, 1), c(NA, 0, 2), c(NA, 0, -1))))
for (what in c("any", "all"))
{
    fn <- get(what, baseenv())
    for (mode in c("double", "integer", "logical"))
    {
        x <- truths
        storage.mode(x) <- mode
        for (y in list(x, denseImage(x), asSparse(x, spatial = 1L)))
        {
            expect_identical(imply:::routableReduction(fn, y, list(), TRUE), what)
            expect_silent(result <- imapply(y, 1, fn))
            expect_identical(result, suppressWarnings(apply(x, 1, fn)), info = paste(what, mode))
            expect_identical(imapply(y, 1, fn, na.rm = TRUE), suppressWarnings(apply(x, 1, fn, na.rm = TRUE)),
                             info = paste(what, mode, "with na.rm"))
        }
    }
    expect_null(imply:::routableReduction(fn, truths + 0i, list(), TRUE))
    expect_identical(imapply(matrix(NA, 2L, 0L), 1, fn), apply(matrix(NA, 2L, 0L), 1, fn))
}

## Wrapping the function avoids routing, and so gives base R's behaviour
expect_identical(imapply(awkward$`all NA`, 1, function (v) which.min(v)), apply(awkward$`all NA`, 1, which.min))

## Integer and logical data are otherwise not routed, since imreduce works in double and
## min() preserves the type of its input
integers <- array(1:240, c(4L, 6L, 10L))
expect_identical(imapply(integers, 3, min), apply(integers, 3, min))
expect_true(is.integer(imapply(integers, 3, min)))
expect_identical(imapply(logical3d, 3, max), apply(logical3d, 3, max))
expect_identical(imapply(integers, 3, sum), apply(integers, 3, sum))

## A function that merely looks like a reduction is not routed
expect_identical(imapply(a, 3, function (v) min(v)), apply(a, 3, function (v) min(v)))
expect_identical(imapply(a, 3, function (v) min(v) + 1), apply(a, 3, function (v) min(v) + 1))

## Packed and sparse images route too, since both are read as double
expect_identical(imapply(packed, 3, max), imapply(as.array(packed), 3, max))
expect_identical(imapply(sparse, 3, max), imapply(as.array(sparse), 3, max))

## Margins can be named in either function
named <- a
dimnames(named) <- list(x = NULL, y = NULL, slice = letters[1:20])
expect_identical(imreduce(named, "slice", "max"), apply(named, "slice", max))
expect_error(imreduce(a, "slice", "max"), "named dimnames")

## --- Speed -----------------------------------------------------------------

## The point of the compiled kernel: no interpreter call per sub-array
big <- array(rnorm(60L * 60L * 200L), c(60L, 60L, 200L))
compiled <- system.time(imreduce(big, 3, "sum"))[["elapsed"]]
interpreted <- system.time(apply(big, 3, sum))[["elapsed"]]
expect_true(compiled <= interpreted + 0.05,
            info = sprintf("imreduce %.3f s against apply %.3f s", compiled, interpreted))
