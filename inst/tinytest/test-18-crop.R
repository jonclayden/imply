## Cropping. The values should be those that indexing gives, and every voxel
## should stay where it was in world space

set.seed(18)
dims <- c(6L, 5L, 4L, 3L)
values <- array(round(rnorm(prod(dims)), 1), dims)
values[abs(values) < 1] <- 0
angle <- 0.3
xform <- rbind(c(-2 * cos(angle), 2.5 * sin(angle), 0, 90), c(2 * sin(angle), 2.5 * cos(angle), 0, -126), c(0, 0, 3, -72), c(0, 0, 0, 1))
dense <- denseImage(values, worldTransform = xform, unit = "mm")
images <- list(dense = dense, sparse = asSparse(dense), float = asPacked(dense, "float32"), int = asPacked(dense, "int16"))
## The same with their axes permuted and reversed, so that the layout matters
for (type in names(images))
    images[[paste(type, "turned")]] <- reorient(images[[type]], c(-3L, 1L, 2L))

for (type in names(images))
{
    x <- images[[type]]
    ranges <- lapply(dim(x)[1:3], function (n) 2:(n - 1L))
    ranges[[2]] <- seq_len(dim(x)[2])[-1]
    cropped <- crop(x, ranges[[1]], ranges[[2]], ranges[[3]])

    expect_identical(class(cropped), class(x), info = type)
    expect_identical(as.array(cropped), as.array(x)[ranges[[1]], ranges[[2]], ranges[[3]], ], info = type)
    expect_identical(geometry(cropped)@dims, lengths(ranges), info = type)
    expect_equal(voxelSize(cropped), voxelSize(x), info = type)
    expect_equal(spaceUnit(cropped), "mm", info = type)
    expect_identical(storageLayout(cropped), storageLayout(x), info = type)
    expect_identical(storageType(cropped), storageType(x), info = type)

    points <- rbind(c(1, 1, 1), c(2, 3, 1))
    offset <- vapply(ranges, `[`, 1L, 1L) - 1L
    expect_equal(fromVoxel(points, cropped), fromVoxel(sweep(points, 2, offset, "+"), x), info = type)

    ## The result is a full image in its own right
    expect_equal(as.array(voxelApply(cropped, function (v) sum(v))),
                 apply(as.array(cropped), 1:3, sum), info = type)
    expect_equal(as.array(reorient(cropped)), as.array(reorient(asDense(cropped))), info = type)
    expect_identical(as.array(crop(cropped, 2, , 1:2)), as.array(cropped)[2, , 1:2, , drop = FALSE], info = type)

    ## Empty subscripts, negative and logical ones
    expect_identical(crop(x, , , ), x, info = type)
    expect_identical(as.array(crop(x, -1, , seq_len(dim(x)[3]) < 3)), as.array(x)[-1, , 1:2, ], info = type)

    ## The bounding box of a mask
    region <- array(FALSE, dim(x)[1:3])
    region[2, 3, 2] <- region[3, 2, 3] <- TRUE
    expect_identical(crop(x, mask = region), crop(x, 2:3, 2:3, 2:3), info = type)
    expect_identical(crop(x, mask = asSparse(denseImage(region))), crop(x, 2:3, 2:3, 2:3), info = type)

    expect_error(crop(x, 1:2), "3 spatial dimensions, but indices were given for 1", info = type)
    expect_error(crop(x, c(1, 3), , ), "consecutive", info = type)
    expect_error(crop(x, 2:1, , ), "consecutive", info = type)
    expect_error(crop(x, , 1:20, ), "out of bounds", info = type)
    expect_error(crop(x, , , 0), "nothing along axis 3", info = type)
    expect_error(crop(x, 1, 1, 1, mask = region), "cannot both", info = type)
    expect_error(crop(x, mask = region & FALSE), "selects no locations", info = type)
}
expect_error(crop(values, 1, 1, 1), "Only an image")

## Packed values are copied, not repacked
expect_identical(images$int[2:3, 1, 1, 1], crop(images$int, 2:3, , )[, 1, 1, 1])
expect_identical(crop(images$int, 2:3, , )@slope, images$int@slope)

## A block of a sparse image that stores nothing
expect_equal(sum(crop(asSparse(denseImage(array(c(1, rep(0, 26)), c(3, 3, 3)))), 2:3, , )), 0)

## Other numbers of spatial dimensions
for (n in c(1L, 2L, 4L))
{
    image <- denseImage(array(1:120, 5:2), spatial = n)
    subscripts <- c(list(2:3), rep(list(1:2), n - 1L))
    for (x in list(image, asSparse(image), asPacked(image, "int16")))
    {
        cropped <- do.call(crop, c(list(x), subscripts))
        expect_equal(dim(cropped), c(2L, rep(2L, n - 1L), beyond <- (5:2)[-seq_len(n)]), info = paste("spatial", n))
        whole <- lapply((5:2)[-seq_len(n)], seq_len)
        expect_equal(as.array(cropped), do.call(`[`, c(list(as.array(image)), subscripts, whole, list(drop = FALSE))),
                     info = paste("spatial", n))
    }
}
