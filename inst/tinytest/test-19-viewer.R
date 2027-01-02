## The viewer's logic is tested directly, rather than through pixels: the
## sampling of planes, the colour mapping, the layout and the translation of
## positions on the canvas back into voxels. Drawing is checked only for
## running cleanly on a device that is not interactive, and leaving it as it
## was found.

set.seed(3)
image <- denseImage(array(rnorm(20 * 24 * 16), c(20, 24, 16)), voxelSize = c(2, 1, 3))
view <- imageView(image)
internal <- function (name) get(name, envir = asNamespace("imply"))
samplePlane <- internal("samplePlane")
sampleVoxels <- internal("sampleVoxels")
viewInfo <- internal("viewInfo")

## Layout: one panel per plane, with true aspect ratios, none overlapping
expect_equal(vapply(view$panels, "[[", 1L, "plane"), 1:3)
for (panel in view$panels)
{
    size <- c(panel$rect[2] - panel$rect[1], panel$rect[4] - panel$rect[3])
    expect_equal(size, panel$dims * panel$voxelSize)
}
overlaps <- function (a, b) a[1] < b[2] && b[1] < a[2] && a[3] < b[4] && b[3] < a[4]
expect_false(overlaps(view$panels[[1]]$rect, view$panels[[2]]$rect))
expect_false(overlaps(view$panels[[1]]$rect, view$panels[[3]]$rect))
expect_false(overlaps(view$panels[[2]]$rect, attr(view$panels, "info")))

## Hit testing inverts the placement of every voxel
for (panel in view$panels)
    for (i in c(1, panel$dims[1])) for (j in c(1, panel$dims[2]))
    {
        centre <- panel$toCanvas(i, j)
        state <- viewPoint(view, centre$x, centre$y)
        expect_equal(state$point[panel$axes], c(i, j))
        expect_equal(state$plane, panel$plane)
    }
expect_null(viewPoint(view, -100, -100))

## Planes of a dense image are slices of its array, and the initial point is the centre
expect_equal(view$state$point, c(10L, 12L, 8L))
sagittal <- view$panels[[1]]
expect_equal(samplePlane(view$layers[[1]]$image, TRUE, view, sagittal, 5L, list()), as.array(image)[5, , ])

## ... and a packed image gives the same values as the dense image it was made from
packed <- asPacked(denseImage(array(as.numeric(1:(10 * 12 * 8)), c(10, 12, 8))))
packedView <- imageView(packed)
dense <- asDense(packed)
for (panel in packedView$panels)
    expect_equal(samplePlane(packed, TRUE, packedView, panel, 4L, list()), samplePlane(dense, TRUE, packedView, panel, 4L, list()))

## A volume is chosen from the non-spatial dimensions, and clamped
image4 <- denseImage(array(rnorm(10 * 10 * 10 * 3), c(10, 10, 10, 3)))
view4 <- imageView(image4, volume = 2)
expect_equal(view4$state$volume, 2L)
expect_equal(view4$volumeDims, 3L)
expect_equal(imageView(image4, volume = 9)$state$volume, 3L)
expect_error(imageView(image4, volume = c(1, 1)))
expect_equal(viewInfo(view4, view4$state)$values[[1]], format(as.array(image4)[5, 5, 5, 2], digits = 5))

## A layer on another grid is resampled through world space. This one is the
## same space at half the resolution, shifted so that voxel centres coincide
## with every other voxel of the base
coarse <- denseImage(array(1:(5 * 6 * 4), c(5, 6, 4)),
                            worldTransform = diag(c(4, 2, 6, 1)) + cbind(0, 0, 0, c(0, 0, 0, 0)))
base <- geometry(image)
points <- as.matrix(expand.grid(1:20, 1:24, 1:16))
sampled <- sampleVoxels(coarse, FALSE, base, points, list())
expect_equal(dim(sampled), c(nrow(points), 1L))
world <- fromVoxel(points, base)
expected <- toVoxel(world, coarse, round = "conventional")
inside <- expected[, 1] >= 1 & expected[, 1] <= 5 & expected[, 2] >= 1 & expected[, 2] <= 6 & expected[, 3] >= 1 & expected[, 3] <= 4
expect_equal(sampled[inside, 1], as.numeric(as.array(coarse)[expected[inside, ]]))
expect_true(all(is.na(sampled[!inside, 1])))
expect_true(any(inside) && any(!inside))

## Layers with fewer spatial dimensions appear only in their own plane
single <- denseImage(matrix(5, 20, 24), voxelSize = c(2, 1))
singleValues <- sampleVoxels(single, FALSE, base, rbind(c(3, 3, 1), c(3, 3, 2)), list())
expect_equal(singleValues[, 1], c(5, NA))

## Reorientation into the display orientation does not move voxels in world space
flipped <- reorient(image, c(-1, 2, 3))
flippedView <- imageView(flipped)
expect_equal(worldAxes(flippedView$base), c(1L, 2L, 3L))
expect_equal(worldAxes(imageView(image, orientation = c(-1, 3, 2))$base), c(-1L, 3L, 2L))
expect_equal(worldAxes(imageView(flipped, orientation = NULL)$base), c(-1L, 2L, 3L))
expect_error(imageView(image, orientation = 1:2), "all three world axes")

## Axis labels follow the axes they belong to
ends <- rbind(c("x-", "y-", "z-"), c("x+", "y+", "z+"))
expect_null(imageView(image)$axisLabels)
expect_equal(unname(imageView(flipped, axisLabels = ends)$axisLabels), ends)
turned <- imageView(image, orientation = c(-1, 3, 2), axisLabels = ends)$axisLabels
expect_equal(turned["increasing", ], c("x-", "z+", "y+"))
expect_equal(turned["decreasing", ], c("x+", "z-", "y-"))
expect_error(imageView(image, axisLabels = c("a", "b")), "two rows and three columns")

## The same goes in two dimensions, so an image with its rows running downwards,
## like most bitmaps, is shown the right way up
bitmap <- matrix(1:6, 2, 3)
downwards <- denseImage(bitmap, worldTransform = rbind(c(0, 1, 0, 0), c(-1, 0, 0, 0), c(0, 0, 1, 0), c(0, 0, 0, 1)))
bitmapView <- imageView(downwards, point = c(2, 3), axisLabels = ends)
expect_equal(bitmapView$dims, c(3L, 2L, 1L))
expect_equal(as.array(bitmapView$layers[[1]]$image), t(bitmap)[, 2:1])
expect_equal(bitmapView$state$point, c(3L, 1L, 1L))
expect_equal(as.vector(bitmapView$axisLabels), c("x-", "x+", "y-", "y+"))
## The point is given in the voxels of the image as passed
placed <- imageView(flipped, point = c(3, 4, 5))
expect_equal(as.vector(fromVoxel(placed$state$point, placed$base)), as.vector(fromVoxel(c(3, 4, 5), flipped)))

## Without one, it is the world origin, unless that is just the first voxel, which
## is no reason to start in a corner, wherever the display puts it
central <- denseImage(array(0, c(10, 10, 10)), worldTransform = cbind(diag(4)[, 1:3], c(-2, -3, -4, 1)))
expect_equal(imageView(central)$state$point, c(3L, 4L, 5L))
expect_equal(imageView(denseImage(array(0, c(10, 10, 10)), worldTransform = diag(c(-1, 1, 1, 1))))$state$point, c(5L, 5L, 5L))

## An image with one slice in some direction has a single panel, showing it face
## on, with the information in a strip underneath
for (axis in 1:3)
{
    extents <- append(c(6L, 9L), 1L, axis - 1L)
    slab <- imageView(array(rnorm(54), extents))
    expect_equal(length(slab$panels), 1L)
    expect_equal(slab$panels[[1]]$plane, axis)
    expect_equal(slab$panels[[1]]$dims, c(6L, 9L))
    expect_equal(slab$state$plane, axis)
    expect_true(attr(slab$panels, "info")[4] < slab$panels[[1]]$rect[3])
    corner <- slab$panels[[1]]$toCanvas(6, 9)
    expect_equal(viewPoint(slab, corner$x, corner$y)$point, append(c(6L, 9L), 1L, axis - 1L))
}
expect_equal(length(imageView(matrix(0, 6, 9))$panels), 1L)
expect_equal(length(imageView(array(0, c(5, 1, 1)))$panels), 1L)

## More than three spatial dimensions are refused, but can be made into volumes
tooMany <- denseImage(array(rnorm(3^4), rep(3, 4)), spatial = 4)
expect_error(imageView(tooMany), "more than three spatial")
expect_error(imageView(image, tooMany), "more than three spatial")
expect_equal(imageView(asDense(tooMany, spatial = 3))$volumeDims, 3L)

## The automatic window is moved to zero only if that wouldn't cut anything off
expect_equal(layer(matrix(seq(1, 100, length.out = 100), 10))$window[1], 0)
expect_equal(layer(matrix(-seq(1, 100, length.out = 100), 10))$window[2], 0)
expect_equal(layer(matrix(seq(-50, 50, length.out = 101)))$window, c(-49, 49))
expect_equal(layer(matrix(seq(100, 110, length.out = 101)))$window, c(100.1, 109.9))

## World coordinates are given only for an image that has some
expect_null(viewInfo(view4, view4$state)$world)
expect_equal(viewInfo(view, view$state)$world, c(18, 11, 21))
expect_false(is.null(viewInfo(imageView(denseImage(matrix(0, 3, 3), unit = "mm")), list(point = c(1, 1, 1)))$world))

## Colour mapping
render <- internal("renderLayer")
slice <- matrix(c(0, 0.5, 1, NA), 2)
mapped <- render(layer(slice, min = 0, max = 1), slice, NULL, list(base = TRUE))
expect_equal(mapped[c(1, 3)], grDevices::gray(c(0, 1)))
expect_true(mapped[2] %in% grDevices::gray(c(49, 50) / 99))
expect_true(is.na(mapped[4]))
expect_true(is.na(render(layer(slice, min = 0, max = 1), slice, NULL, list(base = FALSE))[1]))
table <- render(layer(slice, scale = c("0.5" = "red", "1" = "blue")), slice, NULL, list(base = TRUE))
expect_equal(unname(table), matrix(c(NA, "red", "blue", NA), 2))
expect_equal(grDevices::col2rgb(layer(slice, scale = "red", alpha = 0.5, min = 0, max = 1)$colours[1], alpha = TRUE)[4], 128)
expect_error(layer(slice, alpha = 2))
expect_error(layer(slice, dict = c("a", "b")))

## Compositing is the usual "over" operator
blend <- internal("blendColours")
mixed <- blend(blend(NULL, matrix("#FF0000FF")), matrix("#0000FF80"))
expect_equal(as.vector(mixed), c(128 / 255, 0, 127 / 255, 1) * c(1, 1, 1, 1) + c(0, 0, 1 / 255 * 0, 0), tolerance = 0.01)
transparent <- blend(blend(NULL, matrix("#FF0000FF")), matrix(NA_character_))
expect_equal(as.vector(transparent), c(1, 0, 0, 1))

## Custom renderers get the slice, a panel and a context, and may draw
seen <- NULL
spy <- function (slice, panel, context) {
    seen <<- list(dim = dim(slice), plane = panel$plane, base = context$base)
    list(draw = function () graphics::points(0, 0))
}
pdf(NULL)
on.exit(dev.off())
drawView(imageView(image, layer(image, renderer = spy)))
expect_equal(seen$dim, c(20L, 24L))
expect_equal(seen$plane, 3L)
expect_false(seen$base)
rgbImage <- denseImage(array(sample(0:255, 6 * 6 * 6 * 3, TRUE), c(6, 6, 6, 3)))
rgbView <- imageView(layer(rgbImage, renderer = rgbRenderer(), trailing = "all"))
expect_silent(drawView(rgbView))
expect_error(drawView(imageView(layer(rgbImage, renderer = rgbRenderer()))))

## Drawing leaves the device's parameters as it found them, in every mode
before <- graphics::par(c("mar", "bg", "xpd", "usr"))
for (small in list(imageView(image), imageView(single), imageView(image4)))
    expect_silent(drawView(small))
expect_silent(drawView(bitmapView))
expect_silent(drawView(view, crosshairs = FALSE, labels = FALSE, infoPanel = NULL))
expect_silent(view(image, layer(image > 1, scale = "red"), interactive = FALSE))
expect_equal(graphics::par(c("mar", "bg", "xpd")), before[c("mar", "bg", "xpd")])
expect_error(imageView())
expect_error(imageView(denseImage(array(1:5))))

## A fixed view of a single slice shows a point only if one was asked for
recorded <- NULL
record <- function (info) recorded <<- info
flat <- matrix(rnorm(54), 6, 9)
expect_silent(view(flat, interactive = FALSE))
bare <- graphics::par("usr")
expect_silent(view(flat, point = c(2, 3), interactive = FALSE))
expect_true(diff(graphics::par("usr")[3:4]) > diff(bare[3:4]))
view(flat, point = c(2, 3), infoPanel = record, interactive = FALSE)
expect_equal(recorded$point, c(2, 3))
expect_true(recorded$compact)
view(image, infoPanel = record, interactive = FALSE)
expect_false(recorded$compact)

## Items are kept whole when they are run together
flowText <- internal("flowText")
items <- c("[1, 2]", "first: 3", "second: 4")
expect_equal(flowText(items, Inf, 1), paste(items, collapse = "    "))
expect_equal(flowText(items, 0, 1), items)

viewHint <- internal("viewHint")
expect_equal(viewHint(imageView(flat)), "Click to move. q quits.")
expect_true(grepl("slice or volume", viewHint(view4)))

## Navigation by events, with the device's waiting replaced by a script of events
loop <- internal("eventLoop")
script <- function (prompt, onMouseDown, onMouseUp, onKeybd, onMouseMove = NULL) {
    onMouseDown(0L, 0.5, 0.5)
    onMouseUp(0L, 0.5, 0.5)
    onKeybd("Up")
    onKeybd("Right")
    onKeybd("q")
}
shown <- 0L
final <- loop(view4, view4$state, function (state, crosshairs) shown <<- shown + 1L, TRUE, wait = script)
expect_equal(final$volume, 3L)
expect_true(shown >= 3L)

## A window with only one end given takes the other from the data
half <- layer(abs(slice) + 1, min = 5)
expect_equal(half$window[1], 5)
expect_true(half$window[2] >= 5)
