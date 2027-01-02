## A viewer for images of any kind. Everything is drawn on a single canvas in one
## coordinate system, with no use of layout() or par(mfrow), so a view can be
## drawn on any device and inside environments, such as shiny, that do not
## tolerate multi-panel layouts. The pieces are separate so that they can be
## reused: imageView() prepares the layers and the canvas layout, drawView()
## draws a view at a given state, and viewPoint() turns a position on the
## canvas into a new state. view() just loops over the three

## The slice shown in a panel is a plane of the base image's grid, in display
## orientation. Other layers are sampled onto it through world space, so they
## may lie on any grid
##
## Nothing here attaches a meaning to the world axes. A package with conventions
## of its own supplies the orientation and axis labels that go with them

#' Image layers
#'
#' A layer is an image together with the information needed to display it as
#' part of a view: how its values map to colours, which locations to hide, and
#' optionally a custom renderer. Layers are given to [view()] and
#' [imageView()], in the order they are to be drawn, so that the first forms
#' the lowest layer. A bare image given to those functions is treated as a
#' layer with default settings.
#'
#' The layers of a view need not share a grid. The first defines the grid
#' that is displayed, and every other layer is resampled onto it, by nearest
#' neighbour, through world space. A layer with fewer spatial dimensions than
#' the first, such as a single slice, appears only where it lies in the plane
#' shown. Zero is treated as transparent in every layer after the first, so
#' that overlays such as statistical maps do not obscure the layer below.
#'
#' @section Custom renderers:
#' The `renderer` argument allows specialised kinds of data, such as
#' multi-channel colour or direction fields, to be shown by code that lives
#' outside this package. It is a function of three arguments, called once per
#' panel each time the view is drawn:
#'
#' * `slice`, an array holding the layer's values on the panel's plane, in
#'   display orientation and resampled onto the base grid. Its first two
#'   dimensions are the horizontal and vertical (upwards) directions of the
#'   panel; locations the layer does not cover are `NA`. If the layer
#'   has further dimensions they follow, but only for the current volume
#'   unless `trailing = "all"`, in which case they are all present.
#' * `panel`, a list describing the panel: `plane`, the fixed spatial axis
#'   (one to three); `axes`, the two axes shown; `dims`, the number of voxels
#'   across and up; `voxelSize`; `rect`, the panel's `c(xmin, xmax, ymin,
#'   ymax)` on the canvas; and `toCanvas(i, j)`, which converts voxel
#'   indices in the panel to canvas coordinates of the voxel's centre, as a
#'   list with elements `x` and `y`.
#' * `context`, a list with the layer (`layer`), the current `volume` and
#'   `point`, and whether this is the `base` layer.
#'
#' It returns either a character matrix of colours with the same first two
#' dimensions as `slice` (`NA` for transparent), or a list with any of the
#' elements `raster`, such a matrix, and `draw`, a function with no arguments
#' that draws on the canvas, clipped to the panel. Rasters are composited in
#' layer order, with the usual opacity rules, and the draw functions are then
#' called in layer order on top of them. See [rgbRenderer()] for a simple
#' example.
#'
#' A layer can also supply `format`, a function turning the values at the
#' current point (a vector, one element per value shown) into a string for
#' the information panel.
#'
#' @param image An image, or an array, which is treated as one with the
#'   default geometry.
#' @param scale A character vector of colours for the scale, or a single
#'   string naming a predefined scale: `"grey"` or `"gray"`, `"heat"`,
#'   `"rainbow"`, or any palette known to [grDevices::hcl.colors()]. A fixed
#'   colour can be used by wrapping a string in a call to [I()]. If a *named*
#'   character vector is given, it is taken as a lookup table assigning
#'   colours to particular values (named by the value), for categorical images
#'   such as atlases; any value without a matching name is not shown.
#' @param min,max The window minimum and maximum, the black and white
#'   points. If both are `NULL`, the default, the 1st and 99th percentiles of
#'   the first volume are used, or the full range if those are equal. If they
#'   have the same sign and are far enough apart, the one closer to zero is
#'   replaced by zero. If only one is given, the other is the
#'   corresponding percentile. Ignored for lookup tables.
#' @param mask An optional logical image or array. Locations where it is
#'   `FALSE` are not shown. It may be an image on a different grid, which is
#'   resampled like a layer, and an array must match the image's grid.
#' @param alpha An opacity between 0 (transparent) and 1 (opaque, the
#'   default).
#' @param label A label for the layer, used in the information panel.
#'   Defaults to a deparsing of the `image` argument.
#' @param dict An optional named vector or list of labels for particular
#'   values, for categorical images. Names are the values, as strings. If
#'   given, labels are shown in the information panel in place of numbers.
#' @param renderer An optional function used in place of the built-in colour
#'   mapping; see Custom renderers.
#' @param trailing Which of the image's non-spatial dimensions are passed to
#'   a custom renderer: `"volume"`, the default, passes only the current
#'   volume, and `"all"` passes everything.
#' @param format An optional function formatting values for the information
#'   panel.
#' @return A list of class `"viewLayer"`.
#' @examples
#' image <- denseImage(array(rnorm(1000), c(10, 10, 10)))
#' layer(image, scale = "heat", min = 1, alpha = 0.5)
#' @seealso [view()]
#' @export
layer <- function (image, scale = "grey", min = NULL, max = NULL, mask = NULL, alpha = 1, label = NULL, dict = NULL, renderer = NULL, trailing = c("volume", "all"), format = NULL)
{
    if (is.null(label))
        label <- paste(deparse(substitute(image), nlines = 1L), collapse = "")
    trailing <- match.arg(trailing)
    image <- asViewImage(image)

    if (!is.null(dict) && is.null(names(dict)))
        stop("The \"dict\" argument must be a named vector or list, giving labels for particular numeric values")
    if (!is.null(renderer) && !is.function(renderer))
        stop("The renderer must be a function")
    if (!is.numeric(alpha) || length(alpha) != 1L || is.na(alpha) || alpha < 0 || alpha > 1)
        stop("The opacity must be a single number between 0 and 1")

    colours <- window <- NULL
    discrete <- is.character(scale) && !is.null(names(scale))
    if (discrete)
        colours <- scale
    else if (is.null(renderer))
    {
        colours <- colourScale(scale)
        if (is.null(min) || is.null(max))
        {
            values <- firstVolume(image)
            if (is.null(min) && is.null(max))
                window <- autoWindow(values)
            else
            {
                ## With one end given, the other is the plain percentile
                limits <- unname(stats::quantile(if (is.complex(values)) Mod(values) else values, c(0.01, 0.99), na.rm = TRUE, names = FALSE))
                window <- c(if (is.null(min)) limits[1L] else min, if (is.null(max)) limits[2L] else max)
                if (window[1L] > window[2L])
                    window[if (is.null(min)) 1L else 2L] <- window[if (is.null(min)) 2L else 1L]
            }
        }
        else
            window <- c(min, max)
        if (window[1L] > window[2L])
            stop("The window minimum must not be greater than the maximum")
    }
    if (!is.null(colours) && alpha < 1)
    {
        names <- names(colours)
        colours <- grDevices::adjustcolor(colours, alpha.f = alpha)
        names(colours) <- names
    }

    if (!is.null(mask))
    {
        mask <- asViewImage(mask, like = image)
        if (!is.logical(mask) && !is.numeric(mask))
            stop("The mask must be a logical or numeric image")
    }

    structure(list(image = image, colours = colours, window = window, mask = mask, label = label,
                   dict = dict, renderer = renderer, trailing = trailing, format = format),
              class = "viewLayer")
}

## Plain arrays become images, taking the geometry of a reference image if the
## grid matches. Anything else is left for imply to complain about
asViewImage <- function (x, like = NULL)
{
    if (isImage(x))
        return(x)
    if (!is.atomic(x) || is.null(dim(x)) && length(x) < 1L)
        stop("Layers must be images or arrays")
    if (is.null(dim(x)))
        dim(x) <- length(x)
    if (!is.null(like))
    {
        grid <- geometry(like)@dims
        if (length(dim(x)) >= length(grid) && identical(as.integer(dim(x)[seq_along(grid)]), grid))
            return(denseImage(x, geometry = geometry(like)))
        stop("An array must match the grid of the image it belongs to; use an image to give a different grid")
    }
    denseImage(x)
}

## The first volume of an image, as an array. Packed images are converted only
## as far as the values asked for
firstVolume <- function (image)
{
    dims <- dim(image)
    nSpatial <- spatial(image)
    indices <- lapply(seq_along(dims), function (i) if (i <= nSpatial) seq_len(dims[i]) else 1L)
    extractValues(image, indices)
}

## Extraction with every subscript explicit, which sidesteps the awkwardness of
## passing missing arguments around. The dimensions are kept
extractValues <- function (image, indices)
{
    result <- do.call("[", c(list(image), indices, list(drop = FALSE)))
    if (is.logical(result))
        storage.mode(result) <- "integer"
    result
}

autoWindow <- function (values)
{
    if (is.complex(values))
        values <- Mod(values)
    values <- values[is.finite(values)]
    if (length(values) == 0L)
        return(c(0, 1))
    window <- unname(stats::quantile(values, c(0.01, 0.99), names = FALSE))
    ## Zero is a natural baseline for data that are all on one side of it, but
    ## otherwise everything on one side would be saturated
    if (prod(window) > 0 && diff(window) > abs(mean(window)))
        window[which.min(abs(window))] <- 0
    if (diff(window) == 0)
        window <- range(values)
    window
}

colourScale <- function (scale)
{
    if (is.character(scale) && length(scale) == 1L && !inherits(scale, "AsIs"))
    {
        key <- tolower(scale)
        if (key %in% c("grey", "gray", "greyscale", "grayscale"))
            return(grDevices::gray(0:99 / 99))
        else if (key == "heat")
            return(grDevices::heat.colors(100))
        else if (key == "rainbow")
            return(grDevices::rainbow(100, start = 0.7, end = 0.1))
        palettes <- grDevices::hcl.pals()
        match <- palettes[match(key, tolower(palettes))]
        if (!is.na(match))
            return(grDevices::hcl.colors(100, match))
    }
    colours <- unclass(scale)
    names(colours) <- NULL
    if (anyNA(colours) || length(colours) < 1L)
        stop("The colour scale must be one or more valid colours")
    ## A single colour is a constant scale, which only needs a second entry to interpolate
    if (length(colours) == 1L)
        colours <- rep(colours, 2L)
    colours
}

#' Renderer for colour images
#'
#' An example custom renderer for [layer()], and a useful one in itself:
#' it displays an image whose trailing dimension holds red, green and blue (and
#' optionally alpha) channels.
#'
#' @param max The channel value that stands for full intensity, which is 255 for
#'   8-bit colour. If `NULL`, 255 is used for integer data and 1 otherwise.
#' @return A function suitable for the `renderer` argument of [layer()].
#' @examples
#' colours <- denseImage(array(sample(0:255, 6000, TRUE), c(10, 10, 20, 3)))
#' layer(colours, renderer = rgbRenderer(), trailing = "all")
#' @export
rgbRenderer <- function (max = NULL)
{
    function (slice, panel, context)
    {
        d <- dim(slice)
        channels <- d[length(d)]
        if (length(d) != 3L || !channels %in% 3:4)
            stop("A colour image needs a trailing dimension of three or four channels")
        top <- if (!is.null(max)) max else if (is.integer(slice) || all(slice == round(slice), na.rm = TRUE) && base::max(slice, na.rm = TRUE) > 1) 255 else 1
        values <- matrix(slice / top, ncol = channels)
        missing <- !stats::complete.cases(values)
        values[missing, ] <- 0
        values <- pmin(pmax(values, 0), 1)
        result <- if (channels == 3L) grDevices::rgb(values[, 1], values[, 2], values[, 3]) else grDevices::rgb(values[, 1], values[, 2], values[, 3], values[, 4])
        result[missing] <- NA
        dim(result) <- d[1:2]
        result
    }
}

#' Image views
#'
#' `imageView()` prepares one or more image layers for display, and
#' `drawView()` draws the view on the current graphics device, at a given
#' state. `viewPoint()` converts a position on the canvas, such as a mouse click,
#' to a new state. Together they allow a view to be embedded in other
#' interfaces, such as a shiny application, whereas [view()] wraps them
#' into a self-contained viewer.
#'
#' The whole view is drawn on one canvas, in one go, without using
#' [graphics::layout()] or other means of dividing the device. It is therefore
#' independent of the graphics device, and places no requirement on the state
#' of the device beyond being open. The canvas has its own coordinate system,
#' in the units of the first image, which `drawView()` sets as the user
#' coordinates of the plot, so that positions reported by a device or by shiny
#' can be passed straight to `viewPoint()`.
#'
#' The first image is reoriented for display, so that it appears the same way
#' round however it is stored. In two dimensions, its axes then run rightwards and
#' upwards. In three or more, the view shows the three planes through the
#' current point: the first and second panels, across the top, have the third axis
#' running upwards, and the second and first axes, respectively, running
#' rightwards; and the last, below, shows the first axis rightwards and the second
#' upwards. If there is only one slice along any axis, then just the plane of
#' that slice is shown, as for a two-dimensional image.
#'
#' No more than three spatial dimensions can be displayed. Any others can be
#' treated as non-spatial, so that they are stepped through like volumes, by
#' reducing the number that are spatial, as in `asDense(x, spatial = 3)`.
#'
#' The default orientation has each axis running along its positive world axis.
#' Packages for fields with their own conventions can set `orientation` and
#' `axisLabels` accordingly. For example, an image whose rows run downwards, like
#' most bitmaps, is shown the right way up if its geometry says so.
#'
#' The state of a view is a list with elements `point`, the voxel indices of
#' the current point in the *display* grid (the first image, as reoriented),
#' `volume`, the indices of the current volume along each non-spatial
#' dimension, and `plane`, the last panel used (one to three), which keyboard
#' navigation uses. The initial state is in `view$state`.
#'
#' @param ... One or more images or [layer()] objects, the first of which
#'   defines the grid shown.
#' @param point The voxel indices of the point to centre the view on, in
#'   the first image *as given*. The default is the world origin if it lies
#'   inside the image and the image's first voxel is not at the origin,
#'   otherwise the centre of the image.
#' @param volume Indices of the volumes to show, one for each non-spatial
#'   dimension of the layers, defaulting to the first.
#' @param orientation The world axes that the axes of the display should run
#'   along, as three signed integers in the form used by [reorient()], or `NULL`
#'   to show the first image as it is stored.
#' @param axisLabels Labels for the ends of the world axes, as a character matrix
#'   with a column for each of the three axes, and rows for the negative and
#'   positive ends. The default is not to label them.
#' @param view An `imageView` object.
#' @param state A view state, as above.
#' @param crosshairs Logical value: show crosshairs at the point?
#' @param labels Logical value: show the axis labels, if the view has any?
#' @param infoPanel A function of one argument, `info`, which draws the
#'   information panel in the area `info$rect` of the canvas (`c(xmin, xmax,
#'   ymin, ymax)`). The other elements of `info` are `point`, the voxel indices
#'   in the display grid; `world`, the world coordinates, or `NULL` if the
#'   first image has only the default geometry; `volume`; `labels`, the layer
#'   labels; `values`, the formatted values of each layer at the point; `hint`,
#'   an optional string describing how to navigate; and `compact`, which is
#'   `TRUE` if there is only one image panel, in which case the area is a shallow
#'   strip below it.
#'   [defaultInfoPanel()] is the default. `NULL` suppresses the panel.
#' @param x,y A position on the canvas, in the user coordinates that
#'   `drawView()` sets up.
#' @param hint A short usage hint to show in the information panel.
#' @return `imageView()` returns an object of class `"imageView"`.
#'   `drawView()` returns the view invisibly. `viewPoint()` returns the state
#'   updated for the position given, or `NULL` if it is not on any panel.
#' @examples
#' image <- denseImage(array(rnorm(8000), c(20, 20, 20)))
#' view <- imageView(image)
#' drawView(view)
#'
#' # Respond to a "click" at the middle of the first panel
#' rect <- view$panels[[1]]$rect
#' viewPoint(view, mean(rect[1:2]), mean(rect[3:4]))$point
#'
#' \dontrun{
#' # In a shiny server function
#' state <- reactiveVal(view$state)
#' output$plot <- renderPlot(drawView(view, state()))
#' observeEvent(input$click, {
#'     new <- viewPoint(view, input$click$x, input$click$y, state())
#'     if (!is.null(new)) state(new)
#' })
#' }
#' @seealso [view()], [layer()], [reorient()]
#' @export
imageView <- function (..., point = NULL, volume = NULL, orientation = 1:3, axisLabels = NULL)
{
    if (!is.null(orientation) && length(orientation) != 3L)
        stop("The display orientation must be given for all three world axes")
    if (!is.null(axisLabels) && (!is.character(axisLabels) || !identical(dim(axisLabels), 2:3)))
        stop("Axis labels must be a character matrix with two rows and three columns")

    layers <- list(...)
    expressions <- as.list(substitute(list(...)))[-1L]
    if (length(layers) == 0L)
        stop("At least one image must be specified")
    for (i in seq_along(layers))
    {
        if (!inherits(layers[[i]], "viewLayer"))
        {
            layers[[i]] <- layer(layers[[i]], label = paste(deparse(expressions[[i]], nlines = 1L), collapse = ""))
        }
        for (image in layers[[i]][c("image", "mask")])
        {
            if (!is.null(image) && spatial(image) > 3L)
                stop("Images with more than three spatial dimensions cannot be displayed; use asDense(x, spatial = 3) ",
                     "to treat the rest as volumes")
        }
    }

    original <- layers[[1L]]$image
    nSpatial <- spatial(original)
    if (nSpatial < 2L)
        stop("The first image must have at least two spatial dimensions")

    ## Layers are put into display orientation, which is cheap for packed
    ## and sparse images. The base image decides the orientation, but
    ## the others are moved to it too so that they are usually aligned
    if (!is.null(orientation))
    {
        for (i in seq_along(layers))
        {
            if (spatial(layers[[i]]$image) > 0L)
                layers[[i]]$image <- reorient(layers[[i]]$image, orientation)
            if (!is.null(layers[[i]]$mask) && spatial(layers[[i]]$mask) > 0L)
                layers[[i]]$mask <- reorient(layers[[i]]$mask, orientation)
        }
    }

    base <- geometry(layers[[1L]]$image)
    layers[[1L]]$aligned <- TRUE
    for (i in seq_along(layers))
    {
        layers[[i]]$aligned <- sameGeometry(layers[[i]]$image, base)
        if (!is.null(layers[[i]]$mask))
            layers[[i]]$maskAligned <- sameGeometry(layers[[i]]$mask, base)
    }

    dims <- c(base@dims[1:nSpatial], rep(1L, 3L - nSpatial))
    voxelSize <- c(base@voxelSize[1:nSpatial], rep(1, 3L - nSpatial))

    ## The number of volumes along each non-spatial dimension, over all layers
    extra <- lapply(layers, function (l) dim(l$image)[-seq_len(spatial(l$image))])
    volumeDims <- rep(1L, max(lengths(extra)))
    for (e in extra)
        volumeDims[seq_along(e)] <- pmax(volumeDims[seq_along(e)], e)
    if (is.null(volume))
        volume <- rep(1L, length(volumeDims))
    else if (length(volume) != length(volumeDims))
        stop("Volume indices must be given for each non-spatial dimension (", length(volumeDims), ")")
    volume <- as.integer(pmin(pmax(volume, 1L), volumeDims))

    ## The initial point, given in the voxels of the image as passed in
    if (is.null(point))
    {
        origin <- as.vector(toVoxel(c(0, 0, 0), base, round = "conventional"))[1:3]
        origin[is.na(origin)] <- 1
        ## The origin is only of interest if it isn't just the first voxel, which
        ## may not come first any more
        first <- as.vector(toVoxel(fromVoxel(c(1, 1, 1), original), base, round = "conventional"))[1:3]
        if (all(origin >= 1 & origin <= dims) && !isTRUE(all.equal(origin, first)))
            point <- origin
        else
            point <- round(dims / 2)
    }
    else
    {
        point <- c(point, rep(1, 3L))[1:3]
        if (!identical(worldAxes(original), worldAxes(base)))
            point <- as.vector(toVoxel(fromVoxel(point, original), base, round = "conventional"))[1:3]
    }
    point <- pmin(pmax(round(point), 1), dims)

    ## For each display axis, the labels for its decreasing and increasing ends
    ends <- NULL
    if (!is.null(axisLabels))
    {
        axes <- worldAxes(base)
        ends <- rbind(decreasing = axisLabels[cbind(ifelse(axes > 0, 1L, 2L), abs(axes))],
                      increasing = axisLabels[cbind(ifelse(axes > 0, 2L, 1L), abs(axes))])
    }

    ## World coordinates mean nothing if the image only has the default geometry
    hasWorld <- spaceUnit(original) != "unknown" ||
        !isTRUE(all.equal(worldTransform(original), diag(4), check.attributes = FALSE))

    panels <- panelLayout(dims, voxelSize)
    structure(list(layers = layers, base = base, dims = dims, voxelSize = voxelSize, nSpatial = nSpatial,
                   volumeDims = volumeDims, axisLabels = ends, hasWorld = hasWorld, panels = panels,
                   state = list(point = point, volume = volume, plane = panels[[length(panels)]]$plane)),
              class = "imageView")
}

## The layout of the canvas: panels with their positions, in the units of the
## image. The planes across the first and second axes are at the top, that across
## the third is bottom left, and the information panel bottom right. Each cell is
## as large as its widest or tallest panel, and panels are centred in their cells.
## An image with only one slice in some direction, including any with two
## dimensions, has just the panel that shows it face on, with the information in a
## strip underneath
panelLayout <- function (dims, voxelSize)
{
    fov <- dims * voxelSize
    gap <- 0.02 * max(fov)

    if (any(dims == 1L))
    {
        planes <- max(which(dims == 1L))
        size <- fov[-planes]
        strip <- 0.1 * max(size)
        rects <- list(c(0, size[1L], 0, size[2L]))
        cells <- list(info = c(0, size[1L], -gap - strip, -gap))
        total <- c(0, size[1L], -gap - strip, size[2L])
    }
    else
    {
        leftWidth <- max(fov[1:2])
        topHeight <- fov[3L]
        bottomHeight <- fov[2L]
        x0 <- c(0, leftWidth + gap)
        y0 <- c(0, bottomHeight + gap)
        total <- c(0, leftWidth + gap + fov[1L], 0, bottomHeight + gap + topHeight)
        centred <- function (column, row, width, height) {
            cellWidth <- c(leftWidth, fov[1L])[column]
            cellHeight <- c(bottomHeight, topHeight)[row]
            left <- x0[column] + (cellWidth - width) / 2
            bottom <- y0[row] + (cellHeight - height) / 2
            c(left, left + width, bottom, bottom + height)
        }
        ## Panels are listed in order of plane
        rects <- list(centred(1L, 2L, fov[2L], fov[3L]), centred(2L, 2L, fov[1L], fov[3L]), centred(1L, 1L, fov[1L], fov[2L]))
        cells <- list(info = c(x0[2L], total[2L], 0, bottomHeight))
        planes <- 1:3
    }

    panels <- lapply(seq_along(planes), function (i) {
        plane <- planes[i]
        axes <- setdiff(1:3, plane)
        rect <- rects[[i]]
        size <- voxelSize[axes]
        n <- dims[axes]
        list(plane = plane, axes = axes, dims = n, voxelSize = size, rect = rect,
             toCanvas = local({
                 rect <- rect; size <- size
                 function (i, j) list(x = rect[1L] + (i - 0.5) * size[1L], y = rect[3L] + (j - 0.5) * size[2L])
             }))
    })
    attr(panels, "info") <- cells$info
    ## A margin keeps the panels off the edge of the device
    margin <- 0.015 * max(total[2L] - total[1L], total[4L] - total[3L])
    attr(panels, "extent") <- total + c(-margin, margin, -margin, margin)
    ## The strip takes up space only if it is wanted
    attr(panels, "bare") <- (if (length(panels) == 1L) rects[[1L]] else total) + c(-margin, margin, -margin, margin)
    panels
}

#' @rdname imageView
#' @export
drawView <- function (view, state = view$state, crosshairs = TRUE, labels = TRUE, infoPanel = defaultInfoPanel, hint = NULL)
{
    extent <- attr(view$panels, if (is.null(infoPanel)) "bare" else "extent")
    oldPars <- graphics::par(mar = c(0, 0, 0, 0), oma = c(0, 0, 0, 0), bg = "black", xpd = FALSE)
    on.exit(graphics::par(oldPars))

    graphics::plot.new()
    graphics::plot.window(xlim = extent[1:2], ylim = extent[3:4], xaxs = "i", yaxs = "i", asp = 1)
    state <- clampState(view, state)
    labels <- labels && !is.null(view$axisLabels)

    for (panel in view$panels)
        drawPanel(view, panel, state, crosshairs, labels)

    if (!is.null(infoPanel))
    {
        info <- viewInfo(view, state)
        info$rect <- attr(view$panels, "info")
        info$hint <- hint
        info$compact <- length(view$panels) == 1L
        infoPanel(info)
    }
    invisible(view)
}

clampState <- function (view, state)
{
    state$point <- as.integer(pmin(pmax(round(state$point), 1), view$dims))
    state$volume <- as.integer(pmin(pmax(round(state$volume), 1), view$volumeDims))
    if (is.null(state$plane))
        state$plane <- 3L
    state
}

## Indices into the trailing dimensions of a layer image for a volume, one
## vector per dimension: the current volume, or everything
trailingIndices <- function (layer, volume, all = FALSE)
{
    dims <- dim(layer$image)[-seq_len(spatial(layer$image))]
    lapply(seq_along(dims), function (i) if (all) seq_len(dims[i]) else min(volume[i], dims[i]))
}

## Values of an image on one panel's plane, as an array with the two
## in-plane dimensions first and then any trailing ones. Locations outside the
## image are NA
samplePlane <- function (image, aligned, view, panel, index, trailing)
{
    spatialDims <- view$dims
    if (aligned)
    {
        indices <- lapply(1:3, function (a) if (a == panel$plane) index else seq_len(spatialDims[a]))
        indices <- indices[seq_len(spatial(image))]
        values <- extractValues(image, c(indices, trailing))
        dim(values) <- c(panel$dims, if (length(trailing) > 0L) lengths(trailing))
        return(values)
    }

    grid <- as.matrix(expand.grid(seq_len(panel$dims[1L]), seq_len(panel$dims[2L])))
    points <- matrix(index, nrow(grid), 3L)
    points[, panel$axes] <- grid
    values <- sampleVoxels(image, FALSE, view$base, points, trailing)
    dim(values) <- c(panel$dims, if (length(trailing) > 0L) lengths(trailing))
    values
}

## Values at a set of voxels of the base grid, one row per point and one
## column per combination of trailing indices. Points are matched to the
## nearest voxel of the image, and those that miss it give NA
sampleVoxels <- function (image, aligned, base, points, trailing)
{
    nSpatial <- spatial(image)
    spatialDims <- geometry(image)@dims
    nTrailing <- prod(lengths(trailing))
    if (aligned)
        voxels <- points[, seq_len(nSpatial), drop = FALSE]
    else
    {
        voxels <- toVoxel(fromVoxel(points, base), image, round = "conventional")
        ## A grid with fewer than three dimensions fills a plane, so the third coordinate
        ## must lie within it. Locations beyond the end of the grid are missing
        outside <- rep(FALSE, nrow(voxels))
        if (nSpatial < 3L)
            outside <- abs(voxels[, 3L] - 1) > 0.5
        voxels <- voxels[, seq_len(nSpatial), drop = FALSE]
    }
    outside <- if (aligned) rep(FALSE, nrow(voxels)) else outside
    for (a in seq_len(nSpatial))
        outside <- outside | is.na(voxels[, a]) | voxels[, a] < 1 | voxels[, a] > spatialDims[a]

    result <- matrix(NA_real_, nrow(points), nTrailing)
    if (all(outside))
        return(result)

    ## The smallest block holding every location needed is extracted, then indexed by gather
    lower <- apply(voxels[!outside, , drop = FALSE], 2L, min)
    upper <- apply(voxels[!outside, , drop = FALSE], 2L, max)
    block <- extractValues(image, c(lapply(seq_len(nSpatial), function (a) lower[a]:upper[a]), trailing))
    blockDims <- upper - lower + 1
    strides <- c(1, cumprod(blockDims))[seq_len(nSpatial)]
    linear <- as.vector((sweep(voxels[!outside, , drop = FALSE], 2L, lower, "-")) %*% strides) + 1
    dim(block) <- c(prod(blockDims), nTrailing)
    gathered <- block[linear, , drop = FALSE]
    if (is.complex(gathered))
        result <- matrix(NA_complex_, nrow(points), nTrailing)
    result[!outside, ] <- gathered
    result
}

## Colours for one layer's slice, as a character matrix with NA for transparent
renderLayer <- function (layer, slice, panel, context)
{
    if (!is.null(layer$renderer))
        return(layer$renderer(slice, panel, context))

    d <- dim(slice)[1:2]
    values <- if (is.complex(slice)) Mod(slice) else slice
    storage.mode(values) <- "double"
    dim(values) <- NULL

    if (!is.null(names(layer$colours)))
    {
        matched <- match(as.character(values), names(layer$colours))
        result <- unname(layer$colours)[matched]
    }
    else
    {
        colours <- layer$colours
        window <- layer$window
        scaled <- if (window[2L] > window[1L]) (values - window[1L]) / (window[2L] - window[1L]) else as.numeric(values > window[1L])
        index <- pmin(pmax(round(scaled * (length(colours) - 1L)) + 1L, 1L), length(colours))
        result <- colours[index]
        result[!is.finite(values)] <- NA
        if (!context$base)
            result[which(values == 0)] <- NA
    }
    dim(result) <- d
    result
}

## Composites colour layers, as numeric RGBA, in order. The first layer is
## over a transparent background
blendColours <- function (accumulated, colours)
{
    new <- colourArray(colours)
    if (is.null(accumulated))
        return(new)
    a1 <- new[, , 4L]
    a0 <- accumulated[, , 4L]
    a <- a1 + a0 * (1 - a1)
    result <- accumulated
    safe <- ifelse(a > 0, a, 1)
    for (c in 1:3)
        result[, , c] <- (new[, , c] * a1 + accumulated[, , c] * a0 * (1 - a1)) / safe
    result[, , 4L] <- a
    result
}

colourArray <- function (colours)
{
    d <- dim(colours)
    result <- array(0, c(d, 4L))
    present <- !is.na(colours)
    if (any(present))
    {
        rgba <- grDevices::col2rgb(colours[present], alpha = TRUE) / 255
        for (c in 1:4)
        {
            plane <- matrix(0, d[1L], d[2L])
            plane[present] <- rgba[c, ]
            result[, , c] <- plane
        }
    }
    result
}

drawPanel <- function (view, panel, state, crosshairs, labels)
{
    index <- state$point[panel$plane]
    composite <- NULL
    drawers <- list()
    for (k in seq_along(view$layers))
    {
        layer <- view$layers[[k]]
        trailing <- trailingIndices(layer, state$volume, all = identical(layer$trailing, "all"))
        slice <- samplePlane(layer$image, layer$aligned, view, panel, index, trailing)
        context <- list(layer = layer, volume = state$volume, point = state$point, base = k == 1L)

        if (is.null(layer$renderer) && length(dim(slice)) > 2L)
            dim(slice) <- dim(slice)[1:2]
        output <- renderLayer(layer, slice, panel, context)
        if (is.list(output))
        {
            raster <- output$raster
            drawer <- output$draw
        }
        else
        {
            raster <- output
            drawer <- NULL
        }

        if (!is.null(raster))
        {
            if (!is.null(layer$mask))
            {
                maskTrailing <- trailingIndices(list(image = layer$mask), state$volume)
                mask <- samplePlane(layer$mask, layer$maskAligned, view, panel, index, maskTrailing)
                dim(mask) <- dim(mask)[1:2]
                raster[is.na(mask) | mask == 0] <- NA
            }
            composite <- blendColours(composite, raster)
        }
        if (!is.null(drawer))
            drawers <- c(drawers, drawer)
    }

    rect <- panel$rect
    if (!is.null(composite))
    {
        ## A raster has its first row at the top, so the vertical axis is reversed and the image transposed
        nx <- dim(composite)[1L]
        ny <- dim(composite)[2L]
        flipped <- array(0, c(ny, nx, 4L))
        for (c in 1:4)
            flipped[, , c] <- t(composite[, , c])[ny:1, , drop = FALSE]
        graphics::rasterImage(grDevices::as.raster(flipped), rect[1L], rect[3L], rect[2L], rect[4L], interpolate = FALSE)
    }

    if (length(drawers) > 0L)
    {
        graphics::clip(rect[1L], rect[2L], rect[3L], rect[4L])
        on.exit(graphics::clip(graphics::par("usr")[1L], graphics::par("usr")[2L], graphics::par("usr")[3L], graphics::par("usr")[4L]))
        for (drawer in drawers)
            drawer()
    }

    if (crosshairs)
    {
        centre <- panel$toCanvas(state$point[panel$axes[1L]], state$point[panel$axes[2L]])
        graphics::segments(centre$x, rect[3L], centre$x, rect[4L], col = "red")
        graphics::segments(rect[1L], centre$y, rect[2L], centre$y, col = "red")
    }

    if (labels)
    {
        width <- rect[2L] - rect[1L]
        height <- rect[4L] - rect[3L]
        ends <- view$axisLabels[, panel$axes, drop = FALSE]
        graphics::text(c(rect[1L] + 0.08 * width, rect[2L] - 0.08 * width, rect[1L] + 0.5 * width, rect[1L] + 0.5 * width),
                       c(rect[3L] + 0.5 * height, rect[3L] + 0.5 * height, rect[3L] + 0.08 * height, rect[4L] - 0.08 * height),
                       c(ends[1L, 1L], ends[2L, 1L], ends[1L, 2L], ends[2L, 2L]), col = "white")
    }
}

## What the information panel needs to know: the world position, and the
## formatted value of each layer at the current point
viewInfo <- function (view, state)
{
    point <- c(state$point, rep(1, 3L))[1:3]
    values <- lapply(view$layers, function (layer) {
        trailing <- trailingIndices(layer, state$volume, all = identical(layer$trailing, "all"))
        value <- tryCatch(sampleVoxels(layer$image, layer$aligned, view$base, matrix(point, nrow = 1L), trailing)[1L, ], error = function (e) NA_real_)
        formatValues(layer, value)
    })
    list(point = point[seq_len(view$nSpatial)], world = if (view$hasWorld) as.vector(fromVoxel(point, view$base)), volume = state$volume,
         labels = vapply(view$layers, "[[", "", "label"), values = values)
}

formatValues <- function (layer, value)
{
    if (!is.null(layer$format))
        return(as.character(layer$format(value)))
    if (all(is.na(value)))
        return("-")
    if (!is.null(layer$dict))
    {
        text <- unname(layer$dict[as.character(value)])
        found <- !is.na(text)
        text <- ifelse(found, paste0(text, " (", value, ")"), as.character(value))
        return(text)
    }
    if (is.complex(value))
        return(format(value, digits = 5L))
    if (length(value) > 6L)
        return(paste0(paste(format(value[1:6], digits = 5L), collapse = ", "), ", ..."))
    paste(format(value, digits = 5L, trim = TRUE), collapse = ", ")
}

#' The default information panel
#'
#' Draws the layer labels and their values at the current point, the voxel
#' and (where meaningful) world positions, and a usage hint, as text on the
#' canvas. These are run together if there is only one image panel. It is the
#' default for the `infoPanel` argument of [drawView()], and an example for a
#' replacement.
#'
#' @param info A list describing the point and the panel's area; see
#'   [imageView()].
#' @return Called for its side-effect.
#' @export
defaultInfoPanel <- function (info)
{
    rect <- info$rect
    width <- rect[2L] - rect[1L]
    height <- rect[4L] - rect[3L]

    position <- paste0("[", paste(info$point, collapse = ", "), "]")
    if (length(info$volume) > 0L)
        position <- paste0(position, " (volume ", paste(info$volume, collapse = ", "), ")")
    world <- if (!is.null(info$world)) paste0("world: ", paste(format(round(info$world, 2L), trim = TRUE), collapse = ", "))
    values <- if (length(info$labels) > 0L) paste0(info$labels, ": ", vapply(info$values, paste, "", collapse = " "))
    cex <- 0.9
    lines <- if (isTRUE(info$compact)) flowText(c(position, values, world, info$hint), 0.94 * width, cex)
             else c(position, world, values, if (!is.null(info$hint)) c("", strwrap(info$hint, 36L)))

    ## Text is sized to fit the area, in both directions
    fit <- min(0.94 * width / max(graphics::strwidth(lines, cex = 1)), height / (length(lines) * 1.6 * graphics::strheight("M", cex = 1)))
    cex <- min(cex, fit)
    graphics::text(rect[1L] + 0.03 * width, rect[4L] - 0.02 * height, paste(lines, collapse = "\n"), adj = c(0, 1), col = "white", cex = cex)
    invisible(NULL)
}

## Puts as many items as will fit on each line, without breaking any of them
flowText <- function (items, width, cex)
{
    lines <- items[1L]
    for (item in items[-1L])
    {
        extended <- paste(lines[length(lines)], item, sep = "    ")
        if (graphics::strwidth(extended, cex = cex) <= width)
            lines[length(lines)] <- extended
        else
            lines <- c(lines, item)
    }
    lines
}

#' @rdname imageView
#' @export
viewPoint <- function (view, x, y, state = view$state)
{
    for (panel in view$panels)
    {
        rect <- panel$rect
        if (x >= rect[1L] && x <= rect[2L] && y >= rect[3L] && y <= rect[4L])
        {
            index <- floor(c(x - rect[1L], y - rect[3L]) / panel$voxelSize) + 1
            state$point[panel$axes] <- as.integer(pmin(pmax(index, 1), panel$dims))
            state$plane <- panel$plane
            return(clampState(view, state))
        }
    }
    NULL
}

#' @export
print.imageView <- function (x, ...)
{
    cat("Image view of ", length(x$layers), " layer", if (length(x$layers) == 1L) "" else "s", " on a ", paste(x$dims[seq_len(x$nSpatial)], collapse = " x "), " grid\n", sep = "")
    invisible(x)
}
