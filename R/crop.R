#' Cropping images
#'
#' `crop()` cuts an image down to a rectangular block of its spatial grid,
#' given either as a range along each axis, or as the smallest block that
#' contains everything selected by a mask. Unlike indexing with `[`, which
#' returns a plain array, the result is an image of the same class as `x`, with
#' its geometry updated so that every voxel keeps its position in world space.
#' Any non-spatial dimensions are kept whole.
#'
#' The values of a packed or sparse image are copied directly from its storage,
#' without being unpacked, and so are unchanged. The storage type, scaling and
#' layout are also kept.
#'
#' @param x An image.
#' @param ... The indices to keep along each spatial axis, in any form accepted
#'   when indexing with `[`. As there, leaving one empty keeps the whole axis.
#'   The indices for each axis must be consecutive and in increasing order.
#' @param mask An alternative to giving indices: a logical or numeric array over
#'   the spatial dimensions, or an image; see [asMaskVector()]. Locations inside
#'   the block but outside the mask keep their values.
#' @return An image of the same class as `x`.
#' @examples
#' image <- denseImage(array(1:24, c(2, 3, 4)), voxelSize = c(1, 2, 3))
#' crop(image, , 2:3, 1:2)
#' crop(image, mask = image > 10 & image < 14)
#' @seealso [reorient()], [voxelApply()]
#' @export
crop <- function (x, ..., mask = NULL)
{
    if (!isImage(x))
        stop("Only an image can be cropped")

    dims <- dim(x)
    nSpatial <- spatial(x)
    spatialDims <- dims[seq_len(nSpatial)]
    if (nSpatial == 0L)
        stop("Image has no spatial dimensions to crop")

    subscripts <- captureSubscripts(...)
    if (!is.null(mask))
    {
        if (length(subscripts) > 0L)
            stop("Indices and a mask cannot both be given")
        block <- maskBounds(asMaskVector(mask, spatialDims), spatialDims)
    }
    else
    {
        if (length(subscripts) != nSpatial)
            stop("The image has ", nSpatial, " spatial dimensions, but indices were given for ", length(subscripts),
                 "; to crop to a mask, use the \"mask\" argument")
        block <- lapply(seq_len(nSpatial), function (i) blockRange(subscripts[[i]], spatialDims[i], i))
    }

    from <- vapply(block, `[`, 1, 1L)
    to <- vapply(block, `[`, 1, 2L)
    if (all(from == 1 & to == spatialDims))
        return(x)

    geometry <- cropGeometry(geometry(x), from, to)
    whole <- beyond(dims, nSpatial)
    from <- c(from, rep(1, length(whole)))
    to <- c(to, whole)

    if (isDenseImage(x))
    {
        ranges <- mapply(seq.int, from, to, SIMPLIFY = FALSE)
        return(denseImage(do.call(`[`, c(list(as.array(x)), ranges, list(drop = FALSE))), geometry = geometry))
    }

    ## The same block in terms of the stored axes, which may be in another
    ## order, and run the other way. The result has the same layout, so what it
    ## stores is just a block of what x does
    newDims <- as.integer(to - from + 1)
    rank <- abs(x@layout)
    stored <- list()
    stored$dims[rank] <- dims
    stored$extents[rank] <- newDims
    stored$from[rank] <- ifelse(x@layout < 0L, dims - to + 1, from)

    if (isPackedImage(x))
        packedImage(cropNarrow(x@values, stored$dims, stored$from, stored$extents), x@storageType, newDims,
                    slope = x@slope, intercept = x@intercept, geometry = geometry, layout = x@layout)
    else
    {
        axes <- seq_len(nSpatial)
        inBlock <- blockIndices(stored$dims[axes], stored$from[axes], stored$extents[axes])
        present <- maskToLogical(x@mask, locationCount(x))
        columns <- cumsum(present)[inBlock]
        present <- present[inBlock]
        sparseImage(maskFromLogical(present), storedMatrix(x)[, columns[present], drop = FALSE], newDims,
                    geometry = geometry, layout = x@layout)
    }
}

## The first and last of a run of consecutive indices along one axis
blockRange <- function (subscript, extent, axis)
{
    indices <- resolveSubscript(subscript, extent)
    if (length(indices) == 0L)
        stop("Cropping would leave nothing along axis ", axis)
    if (any(diff(indices) != 1))
        stop("Indices must be consecutive and in increasing order, but those for axis ", axis, " are not")
    as.double(indices[c(1L, length(indices))])
}

## The first and last index along each axis at which anything is selected
maskBounds <- function (selected, dims)
{
    offsets <- which(selected) - 1
    if (length(offsets) == 0L)
        stop("Mask selects no locations, so there is nothing to crop to")
    strides <- c(1, cumprod(as.double(dims)))
    lapply(seq_along(dims), function (i) range((offsets %/% strides[i]) %% dims[i]) + 1)
}

## Linear indices of every element in a block of an array
blockIndices <- function (dims, from, extents)
{
    stride <- 1
    indices <- 1
    for (i in seq_along(dims))
    {
        indices <- as.vector(outer(indices, (from[i] - 1 + seq_len(extents[i]) - 1) * stride, "+"))
        stride <- stride * dims[i]
    }
    indices
}

## The geometry of a block, whose origin is wherever its first voxel was
cropGeometry <- function (geometry, from, to)
{
    xform <- worldTransform(geometry)
    orientation <- geometry@orientation
    for (axis in seq_len(min(3L, length(from))))
        orientation[1:3, 4] <- orientation[1:3, 4] + xform[1:3, axis] * (from[axis] - 1)
    S7::set_props(geometry, dims = as.integer(to - from + 1), orientation = orientation)
}
