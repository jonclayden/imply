## Arithmetic, comparison and summary on sparse images.
##
## The governing question for every operation is what it does to an absent
## location, whose values are all implicitly zero. If the answer is still zero
## the operation can be applied to the stored values alone and the result stays
## sparse. If it is not -- as for `x + 1`, where every absent location becomes
## one -- then the result genuinely is dense, and saying so is more honest than
## re-sparsifying at some threshold and hoping

binaryOperators <- c("+", "-", "*", "/", "^", "%%", "%/%",
                     "==", "!=", "<", ">", "<=", ">=", "&", "|")

## Functions that leave zero alone are safe to push through the stored values;
## the rest have to densify first
mathFunctions <- c("sqrt", "abs", "floor", "ceiling", "trunc", "round", "signif",
                   "sin", "tan", "sinh", "tanh", "asin", "atan", "expm1", "log1p", "sign",
                   "exp", "log", "log2", "log10", "cos", "cosh", "acos", "gamma", "lgamma")

summaryFunctions <- c("sum", "max", "min", "range", "any", "all", "prod")

zeroOf <- function (x) vector(typeof(x), 1L)

isStillAbsent <- function (value)
{
    !is.null(value) && length(value) == 1L && !is.na(value) &&
        (isFALSE(value) || isTRUE(all.equal(as.vector(value), 0)))
}

rebuild <- function (template, mask, values)
{
    tight <- tightenMask(mask, values, locationCount(template), elementCount(template))
    sparseImage(mask = tight$mask, values = tight$values, dim = template@dims, geometry = template@geometry,
                layout = template@layout)
}

denseFrom <- function (template, values)
    denseImage(array(values, template@dims), geometry = template@geometry)

## --- Binary operations -----------------------------------------------------

sparseWithOther <- function (op, x, other, sparseFirst)
{
    ## Anything but a single value has to be matched up position by position,
    ## so there is nothing to be gained by staying packed
    if (!is.atomic(other) || length(other) != 1L)
    {
        dense <- as.array(x)
        return(denseFrom(x, if (sparseFirst) op(dense, asComparable(other)) else op(asComparable(other), dense)))
    }

    ## A length-one probe answering "what does this operation make of a
    ## location that holds nothing?"
    zero <- zeroOf(x@values)
    absent <- tryCatch(if (sparseFirst) op(zero, other) else op(other, zero), error = function (e) NULL)

    if (!isStillAbsent(absent))
    {
        dense <- as.array(x)
        return(denseFrom(x, if (sparseFirst) op(dense, other) else op(other, dense)))
    }

    values <- if (sparseFirst) op(x@values, other) else op(other, x@values)
    rebuild(x, x@mask, values)
}

sparseWithSparse <- function (op, e1, e2)
{
    if (!identical(e1@dims, e2@dims))
        stop("Sparse images must have the same dimensions to be combined")
    if (!identical(spatial(e1), spatial(e2)))
        stop("Sparse images must have the same number of spatial dimensions")

    ## Stored values can only be combined location by location when both
    ## images store their locations in the same order
    absent <- tryCatch(op(zeroOf(e1@values), zeroOf(e2@values)), error = function (e) NULL)
    if (!isStillAbsent(absent) || !identical(e1@layout, e2@layout))
        return(denseFrom(e1, op(as.array(e1), as.array(e2))))

    ## A result can only be non-zero where at least one operand holds
    ## something, so the union bounds it. Where the operation turns out to
    ## annihilate -- multiplication, say -- tightening afterwards recovers the
    ## intersection without it having to be special-cased here
    combined <- maskCombine(e1@mask, e2@mask, "union")
    locations <- locationCount(e1)
    elements <- elementCount(e1)

    first <- repackValues(e1@mask, e1@values, combined, locations, elements)
    second <- repackValues(e2@mask, e2@values, combined, locations, elements)

    rebuild(e1, combined, op(first, second))
}

## Comparisons against a sparse image produce logical images, which are still
## images; this keeps the storage mode of the operand rather than the operator
asComparable <- function (x) if (isDenseImage(x)) as.array(x) else x

## A function of one image is applied to the stored values alone if it leaves
## an absent location absent, and to the materialised array otherwise
sparseMath <- function (fn, x, ...)
{
    absent <- tryCatch(fn(zeroOf(x@values), ...), error = function (e) NULL)
    if (!isStillAbsent(absent))
        return(denseFrom(x, fn(as.array(x), ...)))
    rebuild(x, x@mask, fn(x@values, ...))
}

## --- Registration ----------------------------------------------------------

## Registering by hand would mean fifteen operators across three signatures,
## plus the unary and summary functions. method<- is an ordinary function, so
## the registrations are generated instead, each handler closing over the name
## of the function it stands for
registerSparseMethods <- function ()
{
    for (name in binaryOperators)
    {
        generic <- get(name, baseenv())
        handler <- local({
            op <- generic
            function (e1, e2)
            {
                if (isSparseImage(e1) && isSparseImage(e2))
                    sparseWithSparse(op, e1, e2)
                else if (isSparseImage(e1))
                    sparseWithOther(op, e1, e2, sparseFirst = TRUE)
                else
                    sparseWithOther(op, e2, e1, sparseFirst = FALSE)
            }
        })

        S7::`method<-`(generic, list(sparseImage, sparseImage), handler)
        S7::`method<-`(generic, list(sparseImage, S7::class_numeric), handler)
        S7::`method<-`(generic, list(S7::class_numeric, sparseImage), handler)
        S7::`method<-`(generic, list(sparseImage, S7::class_logical), handler)
        S7::`method<-`(generic, list(S7::class_logical, sparseImage), handler)
        S7::`method<-`(generic, list(sparseImage, denseImage), handler)
        S7::`method<-`(generic, list(denseImage, sparseImage), handler)
    }

    for (name in mathFunctions)
    {
        generic <- get(name, baseenv())
        handler <- local({
            fn <- generic
            function (x, ...) sparseMath(fn, x, ...)
        })
        S7::`method<-`(generic, sparseImage, handler)
    }

    ## Unary plus and minus are dispatched on a missing second operand. Minus
    ## leaves zero alone and so stays sparse; `!` turns it into TRUE, and so
    ## gives a dense result
    for (name in c("+", "-"))
    {
        generic <- get(name, baseenv())
        handler <- local({
            op <- generic
            function (e1, e2) sparseMath(op, e1)
        })
        S7::`method<-`(generic, list(sparseImage, S7::class_missing), handler)
    }
    S7::`method<-`(base::`!`, sparseImage, function (e1) sparseMath(`!`, e1))

    ## Summaries can be answered from the stored values plus a single zero
    ## standing for every absent location, which is what makes them cheap
    ## here. tractor.base does the same for its Summary methods, and it is the
    ## one place its sparse handling is not undone by densification
    for (name in summaryFunctions)
    {
        generic <- get(name, baseenv())
        handler <- local({
            fn <- generic
            function (x, ..., na.rm = FALSE)
            {
                values <- x@values
                if (locationCount(x) > maskCount(x@mask, locationCount(x)))
                    values <- c(values, zeroOf(values))
                fn(values, ..., na.rm = na.rm)
            }
        })
        S7::`method<-`(generic, sparseImage, handler)
    }

    ## Absent locations count towards the mean as zeros, which are never missing,
    ## so any missing values are among those stored. Integers are widened first,
    ## as their sum could overflow. A trimmed mean needs the values in order,
    ## so it is left to the default method
    S7::`method<-`(base::mean, sparseImage,
               function (x, ..., trim = 0, na.rm = FALSE) {
                   if (!identical(as.double(trim), 0))
                       return(mean(as.array(x), trim = trim, na.rm = na.rm))
                   values <- if (is.integer(x@values)) as.double(x@values) else x@values
                   ignored <- if (na.rm) sum(is.na(values)) else 0
                   sum(values, na.rm = na.rm) / (length(x) - ignored)
               })
    S7::`method<-`(base::is.na, sparseImage,
               function (x) array(is.na(as.array(x)), x@dims))

    invisible(NULL)
}
