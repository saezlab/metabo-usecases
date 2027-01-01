#' Labels of the benchmark datasets, in plot order
#'
#' Used by the figures \code{dataset-coverage} and \code{dataset-knowledge}.
#' The order is the coverage by OmniPath Metabo, highest first.
#'
#' @return Named character vector: dataset id to label.
#'
#' @examples
#' benchmark_datasets()
#'
#' @export
benchmark_datasets <- function() {
    c(
        massbankhuman = "MassBank Human",
        bloodexposome = "Blood Exposome",
        massspecgym   = "MassSpecGym",
        lotus         = "LOTUS",
        msnlib        = "MSnLib",
        gnpssynthesis = "GNPS Synthesis (control)",
        op            = "All of OmniPath Metabo"
    )
}


#' Labels of the datasets of the extended figures, in plot order
#'
#' Used by the figures \code{dataset-coverage-extended},
#' \code{dataset-knowledge-extended} and \code{chemical-space}. The order is
#' the coverage by OmniPath Metabo, highest first.
#'
#' @param config Path of the settings of the extended benchmark. Its entry
#'     \code{figure_datasets} lists the datasets.
#'
#' @return Named character vector: dataset id to label.
#'
#' @examples
#' \dontrun{
#' benchmark_datasets_extended()
#' }
#'
#' @export
benchmark_datasets_extended <- function(
        config = "analyses/bio-benchmark-extended/config/config.yml") {
    datasets <- read_yaml(config)$figure_datasets
    c(
        vapply(datasets, function(x) x$title, ""),
        op = "All of OmniPath Metabo"
    )
}


#' Stacked bars of shares, one bar per row
#'
#' @param data Data frame with the columns \code{row} (factor, first level
#'     on top), \code{part} (factor, first level at the left), \code{share}
#'     (0 to 1) and \code{note} (text right of the bar).
#' @param colours Named character vector: one colour per level of \code{part}.
#' @param x_title,note_title Character: axis title, heading of the notes.
#' @param legend_rows Integer: rows of the legend.
#' @param width_mm Numeric: width at which the plot is printed.
#'
#' @return A ggplot object.
#'
#' @importFrom ggplot2 ggplot aes geom_col geom_text annotate labs theme
#' @importFrom ggplot2 scale_x_continuous scale_y_discrete scale_fill_manual
#' @importFrom ggplot2 coord_cartesian guides guide_legend element_blank margin
#' @importFrom dplyr distinct
#' @export
plot_share_bars <- function(data,
                            colours,
                            x_title,
                            note_title,
                            legend_rows = 2L,
                            width_mm = 89) {

    # NSE workaround
    row <- part <- share <- note <- NULL

    text_mm <- font_sizes()$body / ggplot2::.pt
    notes <- dplyr::distinct(data, row, note)

    ggplot2::ggplot(data, ggplot2::aes(x = share, y = row)) +
        ggplot2::geom_col(
            ggplot2::aes(fill = part),
            position = ggplot2::position_stack(reverse = TRUE),
            width = 0.7
        ) +
        ggplot2::geom_text(
            data = notes,
            ggplot2::aes(x = 1.03, label = note),
            hjust = 0, size = text_mm
        ) +
        ggplot2::annotate(
            "text", x = 1.03, y = nlevels(droplevels(data$row)) + 0.75,
            label = note_title, hjust = 0, size = text_mm, fontface = "bold"
        ) +
        ggplot2::scale_x_continuous(
            labels = scales::percent, breaks = seq(0, 1, 0.25), expand = c(0, 0)
        ) +
        ggplot2::scale_y_discrete(limits = rev(levels(droplevels(data$row)))) +
        ggplot2::scale_fill_manual(values = colours, name = NULL) +
        ggplot2::coord_cartesian(xlim = c(0, 1), clip = "off") +
        ggplot2::guides(fill = ggplot2::guide_legend(nrow = legend_rows)) +
        ggplot2::labs(x = x_title, y = NULL) +
        theme_bw_metabo(width_mm = width_mm) +
        ggplot2::theme(
            legend.position = "bottom",
            legend.location = "plot",
            panel.grid.major.y = ggplot2::element_blank(),
            # room for the notes and their heading
            plot.margin = ggplot2::margin(6, 17, 2, 2, "mm")
        )
}


#' Heatmap of shares with the percentage in each cell
#'
#' White to teal, always from 0 to 100\%, so that heatmaps can be compared.
#'
#' @param data Data frame with the columns \code{column}, \code{row} (factors,
#'     first level left and on top) and \code{share} (0 to 1). A missing share
#'     leaves the cell empty.
#' @param legend_title Character.
#' @param width_mm Numeric: width at which the plot is printed.
#'
#' @return A ggplot object.
#'
#' @importFrom ggplot2 ggplot aes geom_tile geom_text scale_fill_gradient
#' @importFrom ggplot2 scale_colour_manual scale_x_discrete guide_colourbar
#' @export
plot_share_heatmap <- function(data, legend_title, width_mm = 89) {

    # NSE workaround
    column <- row <- share <- NULL

    data <- data[!is.na(data$share), ]

    ggplot2::ggplot(data, ggplot2::aes(x = column, y = row, fill = share)) +
        ggplot2::geom_tile(colour = "white", linewidth = 0.4) +
        ggplot2::geom_text(
            ggplot2::aes(
                label = ifelse(
                    share > 0 & share < 0.01, "<1",
                    as.character(round(100 * share))
                ),
                colour = share > 0.6
            ),
            size = font_sizes()$body / ggplot2::.pt, show.legend = FALSE
        ) +
        ggplot2::scale_fill_gradient(
            low = "white", high = palette_lead()[["teal"]],
            limits = c(0, 1), labels = scales::percent, name = legend_title,
            guide = ggplot2::guide_colourbar(
                barwidth = grid::unit(40, "mm"), barheight = grid::unit(2.4, "mm"),
                title.position = "top", title.hjust = 0.5,
                frame.colour = "grey60", frame.linewidth = 0.2
            )
        ) +
        ggplot2::scale_colour_manual(
            values = c(`FALSE` = "black", `TRUE` = "white")
        ) +
        ggplot2::scale_x_discrete(
            position = "top", expand = c(0, 0),
            labels = function(x) stringr::str_wrap(x, 11)
        ) +
        ggplot2::scale_y_discrete(
            limits = rev(levels(droplevels(data$row))), expand = c(0, 0)
        ) +
        ggplot2::labs(x = NULL, y = NULL) +
        theme_bw_metabo(width_mm = width_mm) +
        ggplot2::theme(
            legend.position = "bottom",
            panel.grid.major = ggplot2::element_blank()
        )
}


#' Dot matrix of an UpSet plot
#'
#' The lower part of an UpSet plot (Lex et al. 2014): one column per
#' combination, one row per set, a dark dot where the set takes part. Put the
#' bars of the combinations above it with patchwork; the columns have the same
#' positions as a discrete axis with one level per combination.
#'
#' @param combinations Character vector: the combinations in plot order, set
#'     names separated by \code{+}. A combination without any set (such as
#'     \code{"none"}) becomes an empty column.
#' @param sets Named character vector: set name to label, first one on top.
#' @param width_mm Numeric: width at which the plot is printed.
#'
#' @return A ggplot object.
#'
#' @importFrom ggplot2 ggplot aes geom_tile geom_line geom_point
#' @export
plot_set_matrix <- function(combinations, sets, width_mm = 180) {

    # NSE workaround
    column <- set <- member <- NULL

    parts <- strsplit(combinations, "+", fixed = TRUE)
    unknown <- setdiff(unlist(parts), c(names(sets), "none"))
    if (length(unknown) > 0L) {
        rlang::abort(paste("Sets without a label:", toString(unknown)))
    }

    cells <- expand.grid(
        column = seq_along(combinations), set = names(sets),
        stringsAsFactors = FALSE
    )
    cells$member <- mapply(
        function(column, set) set %in% parts[[column]], cells$column, cells$set
    )
    cells$row <- match(cells$set, rev(names(sets)))
    stripes <- data.frame(row = seq_along(sets))
    stripes <- stripes[stripes$row %% 2 == 1, , drop = FALSE]

    ggplot2::ggplot(cells, ggplot2::aes(x = column, y = row)) +
        ggplot2::geom_tile(
            data = stripes, ggplot2::aes(x = (length(combinations) + 1) / 2),
            width = length(combinations), height = 1, fill = "grey95"
        ) +
        ggplot2::geom_point(colour = "grey82", size = 1.3) +
        ggplot2::geom_line(
            data = cells[cells$member, ], ggplot2::aes(group = column),
            linewidth = 0.5
        ) +
        ggplot2::geom_point(data = cells[cells$member, ], size = 1.5) +
        ggplot2::scale_x_continuous(
            limits = c(0.5, length(combinations) + 0.5), expand = c(0, 0)
        ) +
        ggplot2::scale_y_continuous(
            breaks = seq_along(sets), labels = rev(unname(sets)),
            limits = c(0.5, length(sets) + 0.5), expand = c(0, 0)
        ) +
        ggplot2::labs(x = NULL, y = NULL) +
        theme_bw_metabo(width_mm = width_mm) +
        ggplot2::theme(
            axis.text.x = ggplot2::element_blank(),
            axis.ticks = ggplot2::element_blank(),
            panel.grid.major = ggplot2::element_blank()
        )
}


# Cairo embeds the fonts in a PDF; the plain device leaves them out, and
# viewers without Helvetica then drop bold and italic. Where Helvetica is not
# installed (beauty), cairo would take a wider font instead, so the plain
# device is used there. Build the final files on a computer with Helvetica.
has_helvetica <- function() {
    capabilities("cairo") &&
        requireNamespace("systemfonts", quietly = TRUE) &&
        "Helvetica" %in% systemfonts::system_fonts()$family
}


#' Save a plot in every format, with the values it shows
#'
#' Writes \code{out/<name>.pdf}, \code{.png} and, where \code{svglite} is
#' installed, \code{.svg}, and \code{source_data/<name>.csv}. Stops if the
#' text of the theme is below the sizes of \code{\link{font_sizes}}.
#'
#' @param plot A ggplot or patchwork object.
#' @param name Character: file name without extension.
#' @param figure_dir Character: folder of the figure.
#' @param width_mm,height_mm Numeric: printed size.
#' @param data Data frame for the source data, or \code{NULL} for a
#'     composite, whose panels have their own.
#'
#' @return Invisibly the path of the PDF.
#'
#' @importFrom ggplot2 ggsave
#' @importFrom readr write_csv
#' @importFrom fs dir_create
#' @importFrom rlang abort
#' @export
save_figure_panel <- function(plot,
                              name,
                              figure_dir,
                              width_mm,
                              height_mm,
                              data = NULL) {

    out_dir <- file.path(figure_dir, "out")
    fs::dir_create(out_dir)

    # The panels of a composite are checked when they are saved themselves.
    is_composite <- inherits(plot, "patchwork")
    if (!is_composite && !readability_check(plot, width_mm)$pass) {
        rlang::abort(sprintf("Text of %s is below the minimum size", name))
    }

    formats <- c(
        "pdf", "png",
        if (requireNamespace("svglite", quietly = TRUE)) "svg"
    )
    for (ext in formats) {
        ggplot2::ggsave(
            file.path(out_dir, paste0(name, ".", ext)), plot,
            width = width_mm, height = height_mm, units = "mm",
            dpi = 300, bg = "white",
            device = if (ext == "pdf" && has_helvetica()) grDevices::cairo_pdf
        )
    }

    if (!is.null(data)) {
        source_dir <- file.path(figure_dir, "source_data")
        fs::dir_create(source_dir)
        readr::write_csv(data, file.path(source_dir, paste0(name, ".csv")))
    }

    invisible(file.path(out_dir, paste0(name, ".pdf")))
}


#' Write the provenance of a figure drawn from derived tables
#'
#' \code{\link{write_sidecar}} describes Postgres deployments. A figure that
#' reads only \code{data/derived/} records the release of the analysis and a
#' checksum of each table instead.
#'
#' @param figure_id Character: name of the figure.
#' @param figure_dir Character: folder of the figure.
#' @param inputs Character vector: paths of the tables.
#' @param release_file Character: JSON with the identity of the release.
#'
#' @return Invisibly the path of the JSON file in \code{out/}.
#'
#' @importFrom jsonlite read_json write_json
#' @export
write_derived_provenance <- function(figure_id,
                                     figure_dir,
                                     inputs,
                                     release_file) {

    path <- file.path(
        figure_dir, "out", paste0(figure_id, ".pdf.provenance.json")
    )
    jsonlite::write_json(
        list(
            artifact_id = figure_id,
            produced_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
            script_path = file.path(figure_dir, "build.R"),
            script_commit = git_commit_of(file.path(figure_dir, "build.R")),
            release = jsonlite::read_json(release_file),
            inputs = lapply(inputs, function(input) {
                list(path = input, md5 = unname(tools::md5sum(input)))
            })
        ),
        path, auto_unbox = TRUE, pretty = TRUE, null = "null"
    )

    invisible(path)
}
