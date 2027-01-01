#' Bars on the cells of a map, seen at an angle
#'
#' Draws a landscape: every cell of a square grid is a bar, whose height and
#' colour show two values. Made for maps such as a UMAP, where a flat plot
#' hides how much is behind a point.
#'
#' @details
#' The bars are drawn from back to front as plain polygons (a top and two
#' sides), so the result is a ggplot that scales like any other. Cells without
#' a row stay empty. Bars can hide lower ones behind them.
#'
#' @param data Data frame with one row per cell and the columns \code{x},
#'     \code{y} (whole numbers, position in the grid), \code{height} (0 or
#'     more) and \code{fill} (the colour of the bar, such as \code{"#006384"}).
#' @param rise Numeric: height of the tallest bar, as a part of the width of
#'     the grid.
#' @param tilt Numeric, 0 to 1: how steeply the map is seen; 1 is from above.
#' @param ticks Numeric vector: values of \code{height} marked on the scale at
#'     the left.
#' @param title Character: title of that scale.
#' @param labels Data frame with the columns \code{x}, \code{y} and
#'     \code{label}: names of areas, written above the highest bar near the
#'     position and joined to it by a line, or \code{NULL}.
#'
#' @return A ggplot object.
#'
#' @examples
#' cells <- expand.grid(x = 1:10, y = 1:10)
#' cells$height <- cells$x
#' cells$fill <- "#006384"
#' plot_landscape(cells, ticks = c(0, 5, 10), title = "Value")
#'
#' @importFrom ggplot2 ggplot aes geom_polygon geom_segment geom_text annotate
#' @importFrom ggplot2 scale_fill_identity coord_equal theme_void theme margin
#' @importFrom grDevices col2rgb rgb
#' @export
plot_landscape <- function(data,
                           rise = 0.25,
                           tilt = 0.5,
                           ticks = NULL,
                           title = NULL,
                           labels = NULL) {

    # NSE workaround
    across <- up <- id <- fill <- label <- NULL

    needed <- c("x", "y", "height", "fill")
    if (!all(needed %in% names(data))) {
        rlang::abort(paste("Columns needed:", toString(needed)))
    }
    if (anyNA(data$height) || any(data$height < 0)) {
        rlang::abort("The heights must be 0 or more")
    }

    span <- max(diff(range(data$x)), diff(range(data$y))) + 1
    scale <- rise * span / max(data$height, 1e-9)
    turn <- sqrt(0.5)
    half <- 0.46
    project <- function(x, y, z) {
        data.frame(across = (x - y) * turn, up = (x + y) * turn * tilt + z)
    }

    # far cells first, so that near bars cover them
    data <- data[order(-(data$x + data$y), data$x), ]
    n <- nrow(data)
    top <- data$height * scale
    flat <- rep(0, n)
    shade <- function(colour, by) {
        grDevices::rgb(t(grDevices::col2rgb(colour) * by), maxColorValue = 255)
    }
    # corners of the three visible faces: top, left side, right side
    face <- function(dx, dy, z, order, colour) {
        corners <- lapply(seq_along(dx), function(i) {
            cbind(
                project(data$x + dx[i] * half, data$y + dy[i] * half, z[[i]]),
                id = seq_len(n) * 3L + order, corner = i, fill = colour
            )
        })
        do.call(rbind, corners)
    }
    faces <- rbind(
        face(c(-1, -1, -1, -1), c(-1, 1, 1, -1), list(flat, flat, top, top),
             0L, shade(data$fill, 0.72)),
        face(c(-1, 1, 1, -1), c(-1, -1, -1, -1), list(flat, flat, top, top),
             1L, shade(data$fill, 0.86)),
        face(c(-1, 1, 1, -1), c(-1, -1, 1, 1), list(top, top, top, top),
             2L, data$fill)
    )
    # sides of a flat cell have no area
    faces <- faces[!(faces$id %% 3L != 2L & rep(top == 0, 12L)), ]
    faces <- faces[order(faces$id, faces$corner), ]

    plot <- ggplot2::ggplot(faces, ggplot2::aes(x = across, y = up)) +
        ggplot2::geom_polygon(ggplot2::aes(group = id, fill = fill)) +
        ggplot2::scale_fill_identity() +
        ggplot2::coord_equal(clip = "off") +
        ggplot2::theme_void() +
        ggplot2::theme(plot.margin = ggplot2::margin(2, 2, 2, 2, "mm"))

    if (!is.null(ticks)) {
        text_mm <- font_sizes()$body / ggplot2::.pt
        at <- min(faces$across) + 0.02 * span
        base <- mean(range(data$x + data$y)) * turn * tilt + 0.12 * span
        marks <- data.frame(up = base + ticks * scale, label = ticks)
        plot <- plot +
            ggplot2::annotate(
                "segment", x = at, xend = at, y = base,
                yend = base + max(ticks) * scale, linewidth = 0.3
            ) +
            ggplot2::geom_segment(
                data = marks, ggplot2::aes(
                    x = at - 0.008 * span, xend = at, y = up, yend = up
                ), linewidth = 0.3
            ) +
            ggplot2::geom_text(
                data = marks, ggplot2::aes(
                    x = at - 0.015 * span, y = up, label = label
                ), hjust = 1, size = text_mm
            ) +
            ggplot2::annotate(
                "text", x = at - 0.02 * span, y = base + max(ticks) * scale,
                label = title, hjust = 0, vjust = -0.6, size = text_mm,
                lineheight = 0.9
            )
    }

    if (!is.null(labels)) {
        labels$height <- vapply(seq_len(nrow(labels)), function(i) {
            near <- abs(data$x - labels$x[i]) <= 1 &
                abs(data$y - labels$y[i]) <= 1
            max(c(0, data$height[near]))
        }, 0)
        spots <- project(labels$x, labels$y, labels$height * scale)
        spots$label <- labels$label
        plot <- plot +
            ggrepel::geom_text_repel(
                data = spots, ggplot2::aes(label = label),
                size = font_sizes()$body / ggplot2::.pt, seed = 1,
                nudge_y = 0.12 * span, direction = "both", force = 3,
                min.segment.length = 0, segment.size = 0.25,
                bg.color = "white", bg.r = 0.15, max.overlaps = Inf,
                lineheight = 0.9
            )
    }

    plot
}
