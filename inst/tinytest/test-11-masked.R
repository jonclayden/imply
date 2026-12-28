## Mask-aware application, and the packed values as a matrix.

set.seed(1)
spatialDims <- c(8L, 7L, 6L)
nT <- 12L
brain <- array(runif(prod(spatialDims)) < 0.4, spatialDims)
values <- array(rnorm(prod(spatialDims) * nT), c(spatialDims, nT))
values[!brain] <- 0

image <- denseImage(values, voxelSize = c(2, 2, 2))
packed <- asSparse(image)
selected <- sum(brain)

## --- maskedMatrix ----------------------------------------------------------

## Packing is voxel-major, so the stored values already are the masked data
## matrix: one column per stored location, values at a location contiguous
m <- maskedMatrix(packed)
expect_equal(dim(m), c(nT, selected))
expect_true(is.matrix(m))

## Each column is the series at the corresponding stored location
stored <- which(as.vector(mask(packed)))
for (k in c(1L, 2L, length(stored)))
{
    location <- arrayInd(stored[k], spatialDims)
    expect_equal(as.vector(m[, k]),
                 as.vector(values[location[1L], location[2L], location[3L], ]),
                 info = paste("column", k))
}

## It costs nothing, because the values are held in this shape already
expect_identical(imply:::dataAddress(m), imply:::dataAddress(packed@values))

## A scalar image gives one row
scalar <- asSparse(denseImage(array(c(1, 0, 0, 2, 0, 3), c(3L, 2L)), spatial = 2L, voxelSize = c(1, 1)))
expect_equal(dim(maskedMatrix(scalar)), c(1L, 3L))
expect_equal(as.vector(maskedMatrix(scalar)), c(1, 2, 3))

## An empty image has no columns
empty <- asSparse(denseImage(array(0, c(4L, 4L, 4L))))
expect_equal(ncol(maskedMatrix(empty)), 0L)

expect_error(maskedMatrix(image), "Only a sparse image")

## --- Mask-aware voxelApply -------------------------------------------------

## The point of the mask: locations outside it are not visited at all. Forced
## serial (threads = 1L) because the counter is a side effect: under forked
## parallelism the increments happen in worker processes and never reach this
## one
calls <- 0L
invisible(voxelApply(image, function (v) { calls <<- calls + 1L; 0 }, mask = brain, threads = 1L))
expect_equal(calls, selected)
expect_true(calls < prod(spatialDims))

## Without a mask every location is visited, which is what makes the mask worth
## having rather than relying on the image being sparse
calls <- 0L
invisible(voxelApply(packed, function (v) { calls <<- calls + 1L; 0 }, threads = 1L))
expect_equal(calls, prod(spatialDims))

## Answers inside the mask match the unmasked ones, and outside is fill
reference <- voxelApply(image, function (v) mean(v))
masked <- voxelApply(image, function (v) mean(v), mask = brain)

expect_true(isDenseImage(masked))
expect_equal(dim(masked), spatialDims)
expect_equal(as.array(masked)[brain], as.array(reference)[brain])
expect_true(all(as.array(masked)[!brain] == 0))

## The fill value is settable, including to NA
withNA <- voxelApply(image, function (v) mean(v), mask = brain, fill = NA)
expect_true(all(is.na(as.array(withNA)[!brain])))
expect_equal(as.array(withNA)[brain], as.array(reference)[brain])
expect_equal(as.array(voxelApply(image, function (v) mean(v), mask = brain, fill = -1))[!brain][1L], -1)

## Geometry is carried through
expect_equal(voxelSize(masked), c(2, 2, 2))
expect_equal(worldTransform(masked), worldTransform(image))

## --- Results wider than one value per location -----------------------------

## A vector result gains a leading dimension, as it does unmasked, and the
## fill covers every element at an absent location
ranges <- voxelApply(image, function (v) range(v), mask = brain)
expect_equal(dim(ranges), c(2L, spatialDims))
expect_false(isDenseImage(ranges))

unmaskedRanges <- voxelApply(image, function (v) range(v))
inside <- rep(as.vector(brain), each = 2L)
expect_equal(as.vector(ranges)[inside], as.vector(unmaskedRanges)[inside])
expect_true(all(as.vector(ranges)[!inside] == 0))

## A result the same length as the input round-trips to the original values
identity <- voxelApply(image, function (v) v, mask = brain)
expect_equal(dim(identity), c(nT, spatialDims))
expect_equal(as.vector(identity)[rep(as.vector(brain), each = nT)],
             as.vector(aperm(values, c(4, 1, 2, 3)))[rep(as.vector(brain), each = nT)])

## --- Where the mask comes from ---------------------------------------------

## A sparse image's own mask, given directly
expect_equal(voxelApply(image, function (v) mean(v), mask = packed),
             voxelApply(image, function (v) mean(v), mask = brain))

## A numeric mask, where non-zero selects
expect_equal(voxelApply(image, function (v) mean(v), mask = brain * 1.0),
             voxelApply(image, function (v) mean(v), mask = brain))

## Applying a sparse image's own mask to itself uses the stored values with no
## copy, and must give the same answer as the dense route
expect_equal(as.array(voxelApply(packed, function (v) mean(v), mask = brain)),
             as.array(voxelApply(image, function (v) mean(v), mask = brain)))

## A mask that is not the image's own still works, by gathering
half <- brain & (slice.index(brain, 3) <= 3)
expect_equal(sum(voxelApply(packed, function (v) 1, mask = half)), sum(half))

## Whatever the representation, layout or number of threads, the function is given
## just what it would be without a mask, including any dimensions and names, and so
## the results within the mask are the same
local({
    dims <- c(4L, 3L, 5L, 2L, 3L)
    names <- list(NULL, NULL, NULL, c("a", "b"), c("x", "y", "z"))
    region <- array(seq_len(60) %% 7 %in% c(0, 3, 4), dims[1:3])
    plain <- array(as.double(seq_len(prod(dims))), dims, names)
    plain[rep(array(seq_len(60) %% 5 == 0, dims[1:3]), 6)] <- 0
    dense <- denseImage(plain)
    describe <- function (v) sum(v * seq_along(v)) + 1000 * length(dim(v)) + 1e5 * length(unlist(dimnames(v)))

    images <- list(plain = plain, dense = dense, sparse = asSparse(dense), own = asSparse(dense * as.vector(region)),
                   packed = asPacked(dense, "float32"), scaled = asPacked(dense, "int16"),
                   whole = asPacked(denseImage(array(seq_len(prod(dims)), dims)), "int16"))
    for (name in names(images))
    {
        x <- images[[name]]
        for (f in list(describe, sum, max, any, function (v) v[1:2]))
        {
            whole <- as.array(voxelApply(x, f))
            many <- length(dim(whole)) == 4L
            for (threads in 1:2)
            {
                masked <- as.array(voxelApply(x, f, mask = region, fill = 0, threads = threads))
                expect_equal(dim(masked), dim(whole), info = name)
                keep <- if (many) rep(as.vector(region), each = 2L) else as.vector(region)
                expect_equal(as.vector(masked)[keep], as.vector(whole)[keep], info = name)
                expect_true(all(as.vector(masked)[!keep] == 0), info = name)
            }
        }
    }
})

## A masked call needs memory for the selection, not for the whole image
local({
    dims <- c(50L, 50L, 20L, 40L)
    dense <- denseImage(array(as.double(seq_len(prod(dims))), dims))
    few <- array(seq_len(prod(dims[1:3])) %% 50 == 0, dims[1:3])
    used <- function (x)
    {
        force(x)
        gc(full = TRUE)
        before <- gc(reset = TRUE, full = TRUE)
        voxelApply(x, function (v) v[1L], mask = few, threads = 1L)
        8 * (gc()["Vcells", "max used"] - before["Vcells", "used"])
    }
    whole <- 8 * prod(dims)
    expect_true(used(dense) < whole / 4)
    expect_true(used(asPacked(dense, "float32")) < whole / 4)
    expect_true(used(asSparse(dense)) < whole / 4)
})

expect_error(voxelApply(image, mean, mask = array(TRUE, c(2L, 2L))), "one element per spatial location")
expect_error(voxelApply(image, mean, mask = array(NA, spatialDims)), "must not contain missing")
expect_error(voxelApply(image, mean, mask = "brain"), "logical array")

## --- Empty masks -----------------------------------------------------------

## The function is not called, and the result is an image of the fill value
nowhere <- array(FALSE, spatialDims)
for (x in list(image, packed, asPacked(image, "float32")))
{
    empty <- voxelApply(x, function (v) stop("Should not be called"), mask = nowhere, fill = -1)
    expect_true(isDenseImage(empty))
    expect_equal(as.array(empty), array(-1, spatialDims))
    expect_equal(worldTransform(empty), worldTransform(image))
}
expect_equal(as.array(voxelApply(image, mean, mask = nowhere)), array(0, spatialDims))
expect_true(all(is.na(as.array(voxelApply(image, mean, mask = nowhere, fill = NA)))))
expect_identical(voxelApply(as.array(image), mean, mask = nowhere), array(0, spatialDims))
expect_identical(voxelApply(image, mean, mask = nowhere, simplify = FALSE), list())
expect_silent(voxelApply(image, mean, mask = nowhere, threads = 2L, progress = TRUE))

## --- Interaction with the other arguments ----------------------------------

expect_identical(voxelApply(image, function (v) mean(v), mask = brain, threads = 2L),
                 voxelApply(image, function (v) mean(v), mask = brain, threads = 1L))

reported <- 0L
invisible(voxelApply(image, function (v) mean(v), mask = brain,
                     progress = function (done, total) reported <<- reported + 1L))
expect_true(reported > 0L)

## Extra arguments reach the function
withMissing <- values
withMissing[which(brain)[1L]] <- NA
expect_false(is.na(as.array(voxelApply(denseImage(withMissing), function (v) mean(v, na.rm = TRUE),
                                       mask = brain))[which(brain)[1L]]))

## A narrow image works too, its values widened on the way in
expect_equal(as.array(voxelApply(asPacked(image, "float32"), function (v) mean(v), mask = brain)),
             as.array(voxelApply(image, function (v) mean(v), mask = brain)),
             tolerance = 1e-6)

## --- Mask coercion ---------------------------------------------------------

## Every accepted form of mask reduces to the same logical vector
brainVector <- as.vector(brain)
expect_identical(asMaskVector(brain, spatialDims), brainVector)
expect_identical(asMaskVector(brain * 5, spatialDims), brainVector)
expect_identical(asMaskVector(denseImage(brain), spatialDims), brainVector)
expect_identical(asMaskVector(asSparse(denseImage(brain * 1)), spatialDims), brainVector)
expect_identical(asMaskVector(packed, spatialDims), brainVector)

## The spatial dimensions may be taken from an image or a geometry instead
expect_identical(asMaskVector(brain, image), brainVector)
expect_identical(asMaskVector(brain, geometry(image)), brainVector)

expect_error(asMaskVector(brain, c(8L, 7L, 5L)), "one element per spatial location")
expect_error(asMaskVector(array("a", spatialDims), spatialDims), "logical array, a numeric array, or an image")
expect_error(asMaskVector(array(NA, spatialDims), spatialDims), "missing values")

## --- The shape of a mask ---------------------------------------------------

## An array of the right length but the wrong shape would select the wrong
## locations. Extents of one make no difference, and a vector has no shape
shaped <- array(rep(c(TRUE, FALSE, TRUE), 8L), 2:4)
expect_error(asMaskVector(array(shaped, 4:2), 2:4), "Mask has dimensions 4 x 3 x 2")
expect_error(asMaskVector(denseImage(array(shaped, 4:2)), 2:4), "Mask has dimensions")
expect_error(asMaskVector(asSparse(array(shaped, 4:2)), 2:4), "Mask has dimensions")
expect_error(asMaskVector(array(shaped, c(6L, 4L)), 2:4), "Mask has dimensions")
expect_error(voxelApply(denseImage(array(0, c(2:4, 2L))), mean, mask = array(shaped, 4:2)), "Mask has dimensions")
expect_identical(asMaskVector(shaped, 2:4), as.vector(shaped))
expect_identical(asMaskVector(as.vector(shaped), 2:4), as.vector(shaped))
expect_identical(asMaskVector(array(shaped, 24L), 2:4), as.vector(shaped))
expect_identical(asMaskVector(array(shaped, c(2:4, 1L)), 2:4), as.vector(shaped))
expect_identical(asMaskVector(array(shaped, c(6L, 4L)), c(6L, 1L, 4L)), as.vector(shaped))
