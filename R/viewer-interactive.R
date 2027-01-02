#' A basic image viewer
#'
#' Displays one or more images, with optional interactive navigation. This is
#' a convenience wrapper around [imageView()], [drawView()] and [viewPoint()],
#' which can be used directly to embed a view in another interface, such as a
#' shiny application. See [layer()] for the options that control how each
#' image is displayed, and [imageView()] for the view itself.
#'
#' If the graphics device supports mouse and keyboard events (which can be
#' checked with `dev.capabilities("events")`), navigation is by clicking and
#' dragging in any panel, by the up and down arrow keys or Page Up and Page
#' Down to move through slices in the panel last used, by the left and right
#' arrow keys to change volume, and by `c` to toggle crosshairs. `q`, `Esc`
#' or Ctrl-C leaves the viewer. Otherwise, [graphics::locator()] is used, which
#' allows clicking only; a right click or Esc ends it. Since R cannot accept
#' further commands while waiting for events, the viewer must be exited before
#' the console is usable again.
#'
#' @param ... One or more images or [layer()] objects, to be shown in the order
#'   given, so that the first forms the lowest layer.
#' @param point,volume,orientation,axisLabels See [imageView()].
#' @param interactive Logical value. If `TRUE`, the default for an interactive
#'   session, the user can navigate around the image; otherwise the view is
#'   fixed.
#' @param crosshairs,infoPanel See [drawView()]. By default, both are omitted if
#'   the view is fixed, there is only one image panel, and no `point` was given,
#'   as they would then describe an arbitrary location.
#' @param labels See [drawView()].
#' @return `NULL`, invisibly, or when interactive, the final state of the
#'   view.
#' @examples
#' image <- denseImage(array(rnorm(8000), c(20, 20, 20)))
#' view(image, interactive = FALSE)
#' view(image, layer(image > 1, scale = "red"), interactive = FALSE)
#' @seealso [layer()], [imageView()]
#' @export
view <- function (..., point = NULL, volume = NULL, orientation = 1:3, axisLabels = NULL, interactive = base::interactive(), crosshairs = NULL, labels = TRUE, infoPanel = defaultInfoPanel)
{
    ## Expressions are captured here, so that unwrapped images are labelled by what was typed
    layers <- list(...)
    expressions <- vapply(as.list(substitute(list(...)))[-1L], function (e) paste(deparse(e, nlines = 1L), collapse = ""), "")
    for (i in seq_along(layers))
    {
        if (!inherits(layers[[i]], "viewLayer"))
            layers[[i]] <- layer(layers[[i]], label = expressions[i])
    }
    view <- do.call(imageView, c(layers, list(point = point, volume = volume, orientation = orientation,
                                             axisLabels = axisLabels)))
    state <- view$state

    ## With no device open, the default is opened, as plotting would do, so that
    ## its capabilities can be checked
    if (interactive && grDevices::dev.cur() == 1L)
        grDevices::dev.new()
    if (interactive && !grDevices::dev.interactive())
    {
        warning("The current graphics device is not interactive, so the view is static")
        interactive <- FALSE
    }

    pointMatters <- interactive || !is.null(point) || length(view$panels) > 1L
    if (is.null(crosshairs))
        crosshairs <- pointMatters
    if (missing(infoPanel) && !pointMatters)
        infoPanel <- NULL

    draw <- function (state, showCrosshairs = crosshairs) {
        grDevices::dev.hold()
        on.exit(grDevices::dev.flush())
        drawView(view, state, crosshairs = showCrosshairs, labels = labels, infoPanel = infoPanel, hint = if (interactive) viewHint(view) else NULL)
    }

    if (!interactive)
    {
        draw(state)
        return(invisible(NULL))
    }

    events <- grDevices::dev.capabilities("events")$events
    if (all(c("MouseDown", "Keybd") %in% events))
        state <- eventLoop(view, state, draw, crosshairs)
    else
        state <- locatorLoop(view, state, draw)
    invisible(state)
}

## Mentions only what there is to change
viewHint <- function (view)
{
    changes <- c(if (length(view$panels) > 1L) "slice", if (any(view$volumeDims > 1L)) "volume")
    paste0("Click to move. ", if (length(changes) > 0L) paste0("Arrow keys change ", paste(changes, collapse = " or "), ", "),
           "q quits.")
}

## Click-and-drag navigation using the device's own events. Handlers return
## NULL to continue, which getGraphicsEvent() takes to mean keep waiting
eventLoop <- function (view, state, draw, crosshairs, wait = grDevices::getGraphicsEvent)
{
    dragging <- FALSE
    done <- FALSE
    redraw <- function () draw(state, crosshairs)
    redraw()

    ## Positions arrive in normalised device coordinates, as fractions of the whole device
    move <- function (x, y) {
        new <- viewPoint(view, graphics::grconvertX(x, "ndc", "user"), graphics::grconvertY(y, "ndc", "user"), state)
        if (!is.null(new) && !identical(new, state))
        {
            state <<- new
            redraw()
        }
    }

    step <- function (change) {
        plane <- state$plane
        if (view$dims[plane] == 1L)
            return(invisible(NULL))
        state$point[plane] <<- as.integer(min(max(state$point[plane] + change, 1L), view$dims[plane]))
        redraw()
    }
    volume <- function (change) {
        if (length(state$volume) > 0L)
        {
            state$volume[1L] <<- as.integer(min(max(state$volume[1L] + change, 1L), view$volumeDims[1L]))
            redraw()
        }
    }

    onMouseDown <- function (buttons, x, y) {
        if (buttons != 0L)
            return(NULL)
        dragging <<- TRUE
        move(x, y)
        NULL
    }
    onMouseMove <- function (buttons, x, y) {
        if (dragging)
            move(x, y)
        NULL
    }
    onMouseUp <- function (buttons, x, y) {
        dragging <<- FALSE
        NULL
    }
    onKeybd <- function (key) {
        if (key %in% c("q", "Q", "ESC", "ctrl-C"))
            return(TRUE)
        switch(key,
               "Up" = step(1L), "Page Up" = step(1L),
               "Down" = step(-1L), "Page Down" = step(-1L),
               "Right" = volume(1L), "Left" = volume(-1L),
               "c" = { crosshairs <<- !crosshairs; redraw() })
        NULL
    }

    ## Mouse movement events are not offered by every device that has clicks
    if ("MouseMove" %in% grDevices::dev.capabilities("events")$events)
        wait("", onMouseDown = onMouseDown, onMouseMove = onMouseMove, onMouseUp = onMouseUp, onKeybd = onKeybd)
    else
        wait("", onMouseDown = onMouseDown, onMouseUp = onMouseUp, onKeybd = onKeybd)
    state
}

## Click-only navigation, for devices with no event support
locatorLoop <- function (view, state, draw)
{
    options <- options(locatorBell = FALSE)
    on.exit(options(options))
    repeat
    {
        draw(state)
        position <- tryCatch(graphics::locator(1L), error = function (e) NULL)
        if (is.null(position))
            break
        new <- viewPoint(view, position$x, position$y, state)
        if (!is.null(new))
            state <- new
    }
    state
}
