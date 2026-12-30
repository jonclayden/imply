## Operations that sparse and packed images have in common. Neither has an array
## underneath, so base R functions do not work on them, or in a few cases quietly
## do the wrong thing, without a method. These all need the ordinary values

## An image as the ordinary array it represents, and anything else as it is
plainValues <- function (x) if (isImage(x)) as.array(x) else x

## The result of an elementwise operation is on the same grid as its operands,
## and so is an image. Where both are images, the first one's geometry is used
denseResult <- function (op, e1, e2)
{
    template <- if (isImage(e1)) e1 else e2
    result <- op(plainValues(e1), plainValues(e2))

    ## Combining with a zero-length vector gives another
    if (!identical(dim(result), dim(template)))
        return(result)
    denseImage(result, geometry = template@geometry)
}

## The methods below are registered as S3 methods, by name, as explained above
## assignDense(). It also allows the whole Math group to be covered by one method
## per class, where S7 would need one for each of its functions, which takes
## noticeable time when the package is loaded

## Most of the group works element by element, but the cumulative functions
## depend on the order of the values, and give a vector
#' @rawNamespace S3method("Math", "imply::sparseImage", compactMath)
#' @rawNamespace S3method("Math", "imply::packedImage", compactMath)
compactMath <- function (x, ...)
{
    fn <- get(.Generic, baseenv(), mode = "function")
    if (startsWith(.Generic, "cum"))
        fn(as.vector(x))
    else if (isSparseImage(x))
        sparseMath(fn, x, ...)
    else
        denseImage(fn(as.array(x), ...), geometry = x@geometry)
}

## These tests give an array, as for a dense image
#' @rawNamespace S3method("is.na", "imply::sparseImage", compactIsNA)
#' @rawNamespace S3method("is.na", "imply::packedImage", compactIsNA)
compactIsNA <- function (x) is.na(as.array(x))

#' @rawNamespace S3method("is.nan", "imply::sparseImage", compactIsNaN)
#' @rawNamespace S3method("is.nan", "imply::packedImage", compactIsNaN)
compactIsNaN <- function (x) is.nan(as.array(x))

#' @rawNamespace S3method("is.finite", "imply::sparseImage", compactIsFinite)
#' @rawNamespace S3method("is.finite", "imply::packedImage", compactIsFinite)
compactIsFinite <- function (x) is.finite(as.array(x))

#' @rawNamespace S3method("is.infinite", "imply::sparseImage", compactIsInfinite)
#' @rawNamespace S3method("is.infinite", "imply::packedImage", compactIsInfinite)
compactIsInfinite <- function (x) is.infinite(as.array(x))

## Conversions to a vector, in the image's own order
#' @rawNamespace S3method("as.vector", "imply::sparseImage", compactAsVector)
#' @rawNamespace S3method("as.vector", "imply::packedImage", compactAsVector)
compactAsVector <- function (x, mode = "any") as.vector(as.array(x), mode)

#' @rawNamespace S3method("as.double", "imply::sparseImage", compactAsDouble)
#' @rawNamespace S3method("as.double", "imply::packedImage", compactAsDouble)
compactAsDouble <- function (x, ...) as.double(as.array(x), ...)

#' @rawNamespace S3method("as.integer", "imply::sparseImage", compactAsInteger)
#' @rawNamespace S3method("as.integer", "imply::packedImage", compactAsInteger)
compactAsInteger <- function (x, ...) as.integer(as.array(x), ...)

#' @rawNamespace S3method("as.logical", "imply::sparseImage", compactAsLogical)
#' @rawNamespace S3method("as.logical", "imply::packedImage", compactAsLogical)
compactAsLogical <- function (x, ...) as.logical(as.array(x), ...)

#' @rawNamespace S3method("as.complex", "imply::sparseImage", compactAsComplex)
#' @rawNamespace S3method("as.complex", "imply::packedImage", compactAsComplex)
compactAsComplex <- function (x, ...) as.complex(as.array(x), ...)

## Sparse and packed images together. The other combinations are registered
## along with each class
registerCompactMethods <- function ()
{
    for (name in binaryOperators)
    {
        generic <- get(name, baseenv())
        handler <- local({
            op <- generic
            function (e1, e2) denseResult(op, e1, e2)
        })
        S7::`method<-`(generic, list(sparseImage, packedImage), handler)
        S7::`method<-`(generic, list(packedImage, sparseImage), handler)
    }

    invisible(NULL)
}
