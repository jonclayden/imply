## The denseImage class: construction, validation, geometry and coercion.

## --- Construction ----------------------------------------------------------

x <- denseImage(array(as.double(1:24), c(2L, 3L, 4L)))
expect_true(isDenseImage(x))
expect_true(is.array(x))
expect_equal(dim(x), c(2L, 3L, 4L))
expect_equal(spatial(x), 3L)
expect_equal(voxelSize(x), c(1, 1, 1))
expect_equal(worldTransform(x), diag(4))

## Every storage mode that occurs in practice must survive, masks being
## logical and phase data complex. This is why the class does not inherit from
## an S7 base type, which would pin it to one mode
for (mode in c("logical", "integer", "double", "complex")) {
    a <- array(as.vector(1:24, mode = mode), c(2L, 3L, 4L))
    image <- denseImage(a)
    expect_identical(typeof(image), mode, info = mode)
    expect_true(isDenseImage(image), info = mode)
    expect_equal(dim(image), c(2L, 3L, 4L), info = mode)
}

expect_error(denseImage(array("a", c(2, 2))), "logical, integer, double or complex")

## A bare vector becomes one-dimensional rather than an error
v <- denseImage(1:10)
expect_equal(dim(v), 10L)
expect_equal(spatial(v), 1L)
expect_equal(voxelSize(v), 1)

## --- The spatial/element split ---------------------------------------------

## A four-dimensional image is three spatial dimensions with a time series at
## each location by default
series <- denseImage(array(0, c(4L, 4L, 4L, 10L)))
expect_equal(spatial(series), 3L)
expect_equal(length(voxelSize(series)), 3L)

## ...but the split can be stated explicitly, for a vector field say
field <- denseImage(array(0, c(4L, 4L, 4L, 3L)), spatial = 3L, voxelSize = c(2, 2, 2))
expect_equal(spatial(field), 3L)
slices <- denseImage(array(0, c(4L, 4L, 6L)), spatial = 2L, voxelSize = c(1, 1))
expect_equal(spatial(slices), 2L)
expect_equal(voxelSize(slices), c(1, 1))

expect_error(denseImage(array(0, c(2, 2)), spatial = 3L), "between 0 and 2")
expect_error(denseImage(array(0, c(2, 2, 2)), voxelSize = c(1, 1)), "one element per spatial dimension")

## The compiled side reads the split off the geometry's attributes, so the
## class and the raster agree without any S7 knowledge in C++
expect_equal(imply:::rasterInfo(slices)$spatial, 2L)
expect_equal(imply:::rasterInfo(slices)$elementSize, 6)
expect_equal(imply:::rasterInfo(series)$elementSize, 10)
expect_equal(imply:::rasterInfo(x)$spatial, 3L)

## --- Validation ------------------------------------------------------------

expect_error(denseImage(array(0, c(2, 2, 2)), worldTransform = diag(3)), "4x4")
expect_error(denseImage(array(0, c(2, 2, 2)), worldTransform = rbind(diag(4)[1:3, ], c(1, 1, 1, 1))), "affine")
expect_error(denseImage(array(0, c(2, 2, 2)), voxelSize = c(1, NA, 1)), "must not be missing")

sheared <- diag(4)
sheared[1:3, 1:3] <- matrix(c(1, 0, 0, 0.3, 1, 0, 0, 0, 1), 3)
expect_error(denseImage(array(0, c(2, 2, 2)), worldTransform = sheared), "shear")

## --- Geometry accessors ----------------------------------------------------

las <- rbind(c(-2, 0, 0, 90), c(0, 2, 0, -126), c(0, 0, 2, -72), c(0, 0, 0, 1))
image <- denseImage(array(0, c(10L, 10L, 10L)), voxelSize = c(2, 2, 2), worldTransform = las)
expect_equal(worldTransform(image), las)
expect_equal(voxelSize(image), c(2, 2, 2))

## Replacing the voxel size must not touch rotation or translation -- this is
## the regression case for the original bug, where pixdim<- discarded both by
## resetting the whole transform to a diagonal matrix
voxelSize(image) <- c(3, 3, 3)
expect_equal(voxelSize(image), c(3, 3, 3))
expect_equal(worldTransform(image)[1:3, 4], las[1:3, 4])
expect_equal(worldTransform(image)[1:3, 1:3], las[1:3, 1:3] / 2 * 3)
expect_true(isDenseImage(image))

worldTransform(image) <- las
expect_equal(worldTransform(image), las)
expect_equal(voxelSize(image), c(2, 2, 2))
expect_error(worldTransform(image) <- diag(3), "4x4")
expect_error(voxelSize(image) <- c(1, 1), "one element per spatial dimension")

## A geometry, or an image to take one from, supplies whatever is not given
## explicitly, and must describe the same grid as the data
copy <- denseImage(array(1, c(10L, 10L, 10L)), geometry = image)
expect_equal(worldTransform(copy), worldTransform(image))
expect_equal(voxelSize(copy), voxelSize(image))
expect_identical(geometry(copy), geometry(image))
copy <- denseImage(array(1, c(10L, 10L, 10L)), geometry = geometry(image), voxelSize = c(1, 1, 1))
expect_equal(voxelSize(copy), c(1, 1, 1))
expect_equal(worldTransform(copy)[1:3, 4], las[1:3, 4])
expect_error(denseImage(array(1, c(10L, 10L, 8L)), geometry = image), "grid of 10 x 10 x 10")

## The geometry determines the spatial split, so an image with extra trailing
## dimensions can take the geometry of one without them
series2 <- denseImage(array(1, c(10L, 10L, 10L, 5L)), geometry = image)
expect_equal(spatial(series2), 3L)
expect_equal(worldTransform(series2), worldTransform(image))

## --- S7 properties ---------------------------------------------------------

## The geometry is a property of its own, readable through @, and is stored as
## an ordinary attribute so that compiled code needs no knowledge of S7
expect_true(isImageGeometry(x@geometry))
expect_identical(x@geometry, geometry(x))
expect_equal(x@geometry@dims, c(2L, 3L, 4L))
expect_equal(x@geometry@voxelSize, c(1, 1, 1))
expect_identical(attr(x, "geometry"), x@geometry)
expect_equal(attr(attr(x, "geometry"), "dims"), c(2L, 3L, 4L))

## S7 qualifies the class name with the package, so a bare inherits() test
## fails. This is exactly why isDenseImage() exists
expect_equal(class(x)[1], "imply::denseImage")
expect_false(inherits(x, "denseImage"))
expect_true(isDenseImage(x))

## The validators run on assignment, not merely at construction: both the
## geometry's own and the image's, which checks the grid against the data
bad <- x
expect_error({bad@geometry@voxelSize <- c(1, 1)}, "one element per spatial dimension")
expect_error({bad@geometry@orientation <- diag(3)}, "4x4")
expect_error({bad@geometry@voxelSize <- c(1, NA, 1)}, "must not be missing")
expect_error({bad@geometry@voxelSize <- c(-1, 1, 1)}, "strictly positive")
expect_error({bad@geometry@orientation <- sheared}, "rigid")
expect_error({bad@geometry <- imageGeometry(c(2L, 3L, 5L))}, "does not match")
expect_error({bad@geometry <- imageGeometry(c(2L, 3L, 4L, 1L, 1L))}, "only 3")
expect_error({bad@geometry <- diag(4)}, "imageGeometry")

## ...and a valid assignment goes through, including one that changes the
## spatial split
good <- x
good@geometry@voxelSize <- c(2, 2, 2)
expect_equal(voxelSize(good), c(2, 2, 2))
expect_true(isDenseImage(good))
geometry(good) <- imageGeometry(c(2L, 3L), voxelSize = c(3, 3))
expect_equal(spatial(good), 2L)
expect_equal(imply:::rasterInfo(good)$spatial, 2L)

## --- Subsetting ------------------------------------------------------------

## S7 objects are not subsettable by default, so these methods are what make
## an image indexable at all. The result is a plain array: an arbitrary index
## has no well-defined geometry
expect_equal(x[1, 1, 1], 1)
expect_equal(dim(x[, , 1]), c(2L, 3L))
expect_false(isDenseImage(x[, , 1]))
expect_equal(x[, , 1], as.array(x)[, , 1])
expect_equal(x[x > 20], c(21, 22, 23, 24))
expect_equal(dim(x[, , 1, drop = FALSE]), c(2L, 3L, 1L))
expect_equal(as.vector(x[]), as.vector(as.array(x)))

## Replacement preserves shape, so the geometry still applies and the result
## is still an image
replaced <- x
replaced[1, 1, 1] <- 99
expect_true(isDenseImage(replaced))
expect_equal(replaced[1, 1, 1], 99)
expect_equal(voxelSize(replaced), voxelSize(x))
expect_equal(worldTransform(replaced), worldTransform(x))
expect_equal(dim(replaced), dim(x))

## --- Coercion --------------------------------------------------------------

plain <- as.array(x)
expect_false(isDenseImage(plain))
expect_null(attr(plain, "geometry"))
expect_identical(names(attributes(plain)), "dim")
expect_equal(dim(plain), dim(x))
expect_equal(as.vector(plain), as.vector(x))

## asDense() leaves an already-dense image alone but promotes a plain array
expect_identical(asDense(x), x)
expect_true(isDenseImage(asDense(array(0, c(2, 2)))))

## --- Base R behaviour is inherited -----------------------------------------

## Arithmetic and summaries work with no methods of their own, and arithmetic
## keeps the geometry
expect_equal(sum(x), sum(1:24))
expect_equal(max(x), 24)
expect_true(isDenseImage(x * 2))
expect_equal(voxelSize(x * 2), voxelSize(x))
expect_equal(as.vector(x * 2), as.vector(1:24) * 2)
expect_true(isDenseImage(sqrt(x)))

## Every operator behaves alike, whatever is on the other side: the values are
## base R's, and the result is an image with the same geometry
first <- denseImage(array(as.double(-3:4), c(2L, 2L, 2L)), voxelSize = c(2, 2, 3))
second <- denseImage(array(as.double(8:1), c(2L, 2L, 2L)))
for (name in imply:::binaryOperators)
{
    op <- get(name, baseenv())
    for (other in list(second, as.array(second), 2, 2L, TRUE))
    {
        plainOther <- if (isDenseImage(other)) as.array(other) else other
        label <- paste(name, "with", class(other)[1L], typeof(other))
        forward <- op(first, other)
        expect_true(isDenseImage(forward), info = label)
        expect_identical(as.array(forward), op(as.array(first), plainOther), info = label)
        expect_identical(geometry(forward), geometry(first), info = label)

        ## With two images the first one's geometry is used
        reverse <- op(other, first)
        expect_identical(as.array(reverse), op(plainOther, as.array(first)), info = paste(label, "reversed"))
        expect_identical(geometry(reverse), geometry(if (isDenseImage(other)) other else first),
                         info = paste(label, "reversed"))
    }
}
for (result in list(-first, +first, !first))
    expect_identical(geometry(result), geometry(first))
expect_identical(as.array(!first), !as.array(first))

complexImage <- denseImage(array(1i * 1:8, c(2L, 2L, 2L)))
expect_identical(as.array(complexImage + complexImage), as.array(complexImage) * 2)
expect_identical(as.array(first * 1i), as.array(first) * 1i)
expect_error(first + denseImage(array(1, c(2L, 2L))), "non-conformable")

## Comparisons give images that still work as subscripts, conditions and masks
expect_identical(first[first > 0], as.array(first)[as.array(first) > 0])
expect_identical(which(first > 0), which(as.array(first) > 0))
expect_equal(sum(first > 0), 4L)
expect_equal(voxelSize(asSparse(first > 0)), c(2, 2, 3))

## Plain arrays remain acceptable everywhere: no custom class is ever required
expect_equal(imply:::lineSums(as.array(x), 1), imply:::lineSums(x, 1))

## --- Printing --------------------------------------------------------------

output <- capture.output(print(x))
expect_true(any(grepl("Dense image: 2 x 3 x 4", output)))
expect_true(any(grepl("Voxel size", output)))
expect_true(any(grepl("double", output)))
expect_true(any(grepl("Values per location: 10", capture.output(print(series)))))
