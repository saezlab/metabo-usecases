# figures/chemical-space/build.R
#
# Where in chemical space is OmniPath Metabo (OP), and where are the compounds
# of the published datasets that it lacks? After figures 5 and 6 of the DreaMS
# paper (doi:10.1038/s41587-025-02663-3). Draws only: every number comes from
# data/derived/bio-benchmark-extended/ (map_chemical_space.py).
#
# Main figure, each panel also saved on its own:
#   tree                 tree map (TMAP) of all compounds, with the names of its areas
#   landscape-datasets   the UMAP with the mean number of datasets as height
#   umap-superclass      the UMAP by the most frequent chemical superclass
#   umap-origin          the UMAP by organisms, from LOTUS
# First supplementary figure:
#   tree-datasets        the tree, one map per dataset
# Second supplementary figure:
#   umap                 share that OP has, with the names of the areas
#   umap-source          the UMAP by the kind of source in OP
#   landscape-resources  the UMAP with the mean number of OP resources as height
#
# Style: docs/FIGURE_STYLE.md. Exceptions: the maps have no axes, because the
# directions of a TMAP or UMAP have no meaning.

suppressPackageStartupMessages({
    library(metabo.figures)
    library(dplyr)
    library(tidyr)
    library(ggplot2)
})

figure_dir <- "figures/chemical-space"
derived_dir <- "data/derived/bio-benchmark-extended"
read_derived <- function(name) {
    readr::read_tsv(file.path(derived_dir, paste0("space_", name)), show_col_types = FALSE)
}
save_panel <- function(plot, name, data, width_mm, height_mm) {
    save_figure_panel(plot, name, figure_dir, width_mm, height_mm, data)
}
datasets <- benchmark_datasets_extended()
lead <- palette_lead()
text_mm <- font_sizes()$body / .pt
with_commas <- scales::label_comma()

sizes <- read_derived("compounds.tsv")
on_map <- setNames(sizes$on_map, sizes$place)[c("op_only", "both", "datasets_only")]
empty_map <- theme_bw_metabo(width_mm = 89) +
    theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank(), panel.grid = element_blank(),
          panel.grid.major = element_blank(), legend.position = "bottom", legend.location = "plot")

# ---- Colours of all maps -------------------------------------------------
#
# Every map shows cells. Colour: the part of the cell's compounds from the
# datasets that OP has; grey where no dataset has a compound. So OP's 2.4
# million cannot cover the rest, and a cell where OP has half of the compounds
# does not look like one where it has none.

shares <- grDevices::colorRampPalette(c(lead[["coral"]], lead[["amber"]], lead[["teal"]]))(101)
share_fill <- function(found, missing) {
    ifelse(found + missing > 0, shares[round(100 * found / pmax(found + missing, 1)) + 1], lead[["unknown"]])
}
# The colour scale, drawn as a plot of its own under the maps.
scale_bar <- function(grey = "Only in OmniPath Metabo", text = "of the dataset compounds are in OmniPath Metabo", left = -110, right = 260) {
    ggplot(data.frame(x = 0:100), aes(x = x, y = 1)) +
        geom_raster(aes(fill = shares[x + 1])) + scale_fill_identity() +
        annotate("rect", xmin = -32, xmax = -24, ymin = 0.5, ymax = 1.5, fill = lead[["unknown"]]) +
        annotate("text", x = -35, y = 1, label = grey, hjust = 1, size = text_mm, lineheight = 0.9) +
        annotate("text", x = c(0, 50, 100), y = 0, label = c("0%", "50%", "100%"), size = text_mm) +
        annotate("text", x = 105, y = 1, label = text, hjust = 0, size = text_mm, lineheight = 0.9) +
        coord_cartesian(xlim = c(left, right), ylim = c(-0.5, 1.6), clip = "off") + theme_void()
}

# ---- Names of the areas ---------------------------------------------------
#
# Made in the analysis: an area is named after the chemical class, or the kind
# of source, that is the most frequent in it. Shown are classes that make up at
# least 40% of the classified compounds of their area. Areas at the frame are
# left out: the outermost compounds of the UMAP are drawn there.

all_labels <- read_derived("labels.tsv")
area_labels <- function(which, number) {
    labels <- filter(all_labels, map == which)
    bind_rows(
        filter(labels, layer == "source") |> mutate(label = ifelse(label == "Lipid databases", "LIPID DATABASES", "BIOACTIVITY DATABASES")),
        filter(labels, layer == "class", share_of_named >= 0.4, of_this_kind >= 200, pmax(x, y) < 0.98, pmin(x, y) > 0.02) |> slice_max(of_this_kind, n = number) |>
            mutate(label = sub("Fatty Acyls", "Fatty acyls", sub(" and (steroid )?derivatives", "", label)))
    ) |> mutate(big = layer == "source")
}
name_areas <- function(labels, width) {
    ggrepel::geom_text_repel(
        data = labels, aes(x = x * width, y = y * width, label = label, fontface = ifelse(big, "bold", "plain")), inherit.aes = FALSE,
        size = text_mm, seed = 3, min.segment.length = 0.2, segment.size = 0.25, box.padding = 0.5, force = 8, max.time = 3, max.iter = 1e5,
        bg.color = "white", bg.r = 0.2, max.overlaps = Inf)
}

# ---- Maps of the compounds -----------------------------------------------

coarser <- function(cells, by) {
    cells |> mutate(x = x %/% by, y = y %/% by) |> summarise(across(everything(), sum), .by = c(x, y))
}
flat_map <- function(cells, labels, width) {
    map <- ggplot(mutate(cells, fill = share_fill(both, datasets_only)), aes(x = x, y = y, fill = fill)) +
        geom_raster() + scale_fill_identity() + name_areas(labels, width) + coord_equal(expand = FALSE) + empty_map +
        theme(plot.margin = margin(5, 2, 1, 4, "mm"))
    bar <- scale_bar("Only in\nOmniPath", "of the dataset\ncompounds in OmniPath", -75, 205)
    patchwork::wrap_plots(map, bar, ncol = 1, heights = c(1, 0.1))
}
tree_cells <- read_derived("tree_1400.tsv.gz")
umap_cells <- read_derived("umap_700.tsv.gz")
# UMAP gives no place to the few compounds without a neighbour.
without_place <- jsonlite::read_json(file.path(derived_dir, "space_parameters.json"))$compounds_without_a_place$umap
stopifnot(sum(tree_cells$compounds) == sum(on_map), sum(umap_cells$compounds) == sum(on_map) - without_place)
# The source data of the maps are the tables of the analysis, too large to copy.
tree_map <- ggplot(mutate(coarser(tree_cells, 2), fill = share_fill(both, datasets_only)), aes(x = x, y = y, fill = fill)) +
    geom_raster() + scale_fill_identity() + name_areas(area_labels("tree", 8), 700) + coord_equal(expand = FALSE) + empty_map +
    theme(plot.margin = margin(5, 1, 1, 4, "mm"))
# The legend explains the colours in words. Units: mm.
legend_text <- function(x, y, label, face = "plain") {
    annotate("text", x = x, y = y, label = label, hjust = 0, vjust = 1, size = text_mm, lineheight = 1, fontface = face)
}
tree_legend <- ggplot() +
    legend_text(0, 86, "Each point is a small group of similar compounds") +
    legend_text(0, 78, "Colour: how many of the compounds from the\npublished datasets OmniPath Metabo has", "bold") +
    geom_tile(data = data.frame(y = seq(41.2, 67.8, length.out = 101), fill = shares), aes(x = 3, y = y, fill = fill), width = 6, height = 0.3) +
    scale_fill_identity() +
    legend_text(9, 68, "100%: all of them are in OmniPath Metabo") + legend_text(9, 56, "50%: half of them") +
    legend_text(9, 44, "0%: none, a gap in OmniPath Metabo") +
    annotate("rect", xmin = 0, xmax = 6, ymin = 31, ymax = 36, fill = lead[["unknown"]]) +
    legend_text(9, 35, "Only in OmniPath Metabo: no dataset has a compound here") +
    annotate("rect", xmin = 0, xmax = 6, ymin = 23, ymax = 28, fill = "white", colour = "black", linewidth = 0.25) +
    legend_text(9, 27, "No compounds") +
    legend_text(0, 17, "Names", "bold") +
    legend_text(0, 13, "Steroids: main chemical class of the area\nCAPITALS: main kind of database") +
    legend_text(0, 4, "Line at the top: small groups not linked to the main tree") +
    coord_cartesian(xlim = c(0, 80), ylim = c(0, 88), expand = FALSE, clip = "off") + theme_void() + theme(plot.margin = margin(5, 1, 1, 4, "mm"))
tree_panel <- patchwork::wrap_plots(tree_map, tree_legend, nrow = 1, widths = c(92, 84))
save_panel(tree_panel, "tree", NULL, 180, 96)
umap_panel <- flat_map(umap_cells, area_labels("umap", 13), 700)
save_panel(umap_panel, "umap", NULL, 89, 98)

# ---- The tree, one map per dataset ---------------------------------------

shown <- datasets[names(datasets) != "op"]
# coarser, because these maps are smaller
small_cells <- coarser(tree_cells, 3)
dataset_cells <- lapply(names(shown), \(name) {
    small_cells |> transmute(x, y, dataset = shown[[name]], n = .data[[name]], missing = .data[[paste0(name, "_missing")]]) |> filter(n > 0)
}) |> bind_rows() |>
    mutate(dataset = factor(dataset, shown), fill = share_fill(n - missing, missing))
maps_per_line <- 3
datasets_map <- ggplot(dataset_cells, aes(x = x, y = y)) +
    geom_raster(data = select(small_cells, x, y), fill = "grey90") +
    geom_raster(aes(fill = fill)) + scale_fill_identity() +
    facet_wrap(~dataset, ncol = maps_per_line) + coord_equal(expand = FALSE) + empty_map + theme(strip.text = element_text(face = "plain"))
datasets_legend <- ggplot() +
    legend_text(0, 21, "Colour: how many of the compounds of the dataset OmniPath Metabo has", "bold") +
    geom_tile(data = data.frame(x = seq(0.4, 79.6, length.out = 101), fill = shares), aes(x = x, y = 13.5, fill = fill), width = 0.85, height = 5) +
    scale_fill_identity() +
    annotate("text", x = c(0, 40, 80), y = 10, label = c("0%: none, a gap\nin OmniPath Metabo", "50%: half\nof them", "100%: all of them are\nin OmniPath Metabo"),
             hjust = c(0, 0.5, 1), vjust = 1, size = text_mm, lineheight = 1) +
    annotate("rect", xmin = 92, xmax = 98, ymin = 11, ymax = 16, fill = "grey90") +
    legend_text(101, 16, "No compound of this dataset here, only\nof OmniPath Metabo or other datasets") +
    annotate("rect", xmin = 92, xmax = 98, ymin = 2, ymax = 7, fill = "white", colour = "black", linewidth = 0.25) +
    legend_text(101, 6, "No compounds") +
    coord_cartesian(xlim = c(0, 172), ylim = c(0, 22), expand = FALSE, clip = "off") + theme_void() + theme(plot.margin = margin(3, 4, 2, 4, "mm"))
maps_height <- 65 * ceiling(length(shown) / maps_per_line)
datasets_panel <- patchwork::wrap_plots(datasets_map, datasets_legend, ncol = 1, heights = c(maps_height, 24))
save_panel(datasets_panel, "tree-datasets", NULL, 180, maps_height + 30)

# ---- The UMAP by what the compounds are ----------------------------------
#
# Every cell has the colour of the most frequent value among its compounds
# that have one; cells without are light grey.

descriptors <- read_derived("umap_descriptors.tsv.gz")
backdrop <- coarser(umap_cells, 2) |> select(x, y)
descriptor_map <- function(what, colours, title, legend_rows) {
    cells <- filter(descriptors, descriptor == what) |>
        mutate(value = factor(ifelse(value %in% names(colours), value, "Other superclass"), names(colours)))
    ggplot(cells, aes(x = x, y = y)) + geom_raster(data = backdrop, fill = "grey90") + geom_raster(aes(fill = value)) +
        scale_fill_manual(values = colours, name = NULL, drop = FALSE) + coord_equal(expand = FALSE) +
        guides(fill = guide_legend(nrow = legend_rows, byrow = TRUE)) + labs(title = title) + empty_map +
        theme(plot.margin = margin(5, 2, 1, 4, "mm"))
}
superclass_colours <- c("Lipids and lipid-like molecules" = lead[["teal"]], "Organoheterocyclic compounds" = lead[["magenta"]],
                        "Benzenoids" = lead[["amber"]], "Organic acids and derivatives" = lead[["lime"]],
                        "Phenylpropanoids and polyketides" = lead[["coral"]], "Organic oxygen compounds" = lead[["green"]],
                        "Alkaloids and derivatives" = lead[["sky"]], "Other superclass" = lead[["pink"]])
source_colours <- c("Lipid databases" = lead[["teal"]], "Bioactivity databases" = lead[["amber"]], "Other sources" = lead[["magenta"]])
origin_colours <- c("Plants and algae" = lead[["green"]], "Fungi" = lead[["amber"]], "Bacteria" = lead[["teal"]], "Animals" = lead[["coral"]])
superclass_map <- descriptor_map("superclass", superclass_colours, "Chemical superclass", 4)
save_panel(superclass_map, "umap-superclass", NULL, 89, 108)
source_map <- descriptor_map("source", source_colours, "Source in OmniPath Metabo", 1)
save_panel(source_map, "umap-source", NULL, 89, 98)
origin_map <- descriptor_map("origin", origin_colours, "Organisms (LOTUS)", 4)
save_panel(origin_map, "umap-origin", NULL, 89, 108)

# ---- Landscapes ----------------------------------------------------------
#
# Height: mean over all compounds of a cell, as in the number of datasets that
# contain a compound; those only in OP count as 0.

bars <- read_derived("umap_110.tsv.gz") |>
    mutate(from_datasets = both + datasets_only, share_in_op = ifelse(from_datasets > 0, both / from_datasets, NA),
           fill = share_fill(both, datasets_only),
           mean_datasets = sum_datasets / compounds, mean_resources = sum_resources / compounds)
landscape <- function(column, ticks, title, rise) {
    plot <- bars |> transmute(x, y, height = .data[[column]], fill) |>
        (\(d) { stopifnot(max(d$height) <= max(ticks)); d })() |>
        plot_landscape(rise = rise, ticks = ticks, title = title, labels = transmute(area_labels("umap", 9), x = floor(x * 110), y = floor(y * 110), label))
    patchwork::wrap_plots(plot, scale_bar(), ncol = 1, heights = c(1, 0.07))
}
bar_source <- transmute(bars, x, y, compounds, only_in_omnipath = op_only, in_both = both, only_in_datasets = datasets_only,
                        share_of_dataset_compounds_in_omnipath = share_in_op, mean_datasets, mean_resources)
datasets_landscape <- landscape("mean_datasets", 0:3, "Datasets per compound\n(mean of the cell)", 0.32)
save_panel(datasets_landscape, "landscape-datasets", select(bar_source, -mean_resources), 180, 110)
resources_landscape <- landscape("mean_resources", c(0, 2, 4, 6), "OmniPath resources per\ncompound (mean of the cell)", 0.25)
save_panel(resources_landscape, "landscape-resources", select(bar_source, -mean_datasets), 180, 110)

# ---- Composites ----------------------------------------------------------

wrap <- function(plot) patchwork::wrap_elements(full = plot)
tagged <- function(composite) {
    composite + patchwork::plot_annotation(tag_levels = "A") & theme(plot.tag = theme_bw_metabo(width_mm = 180)$plot.tag)
}
main <- patchwork::wrap_plots(
    A = wrap(tree_panel), B = wrap(datasets_landscape), C = wrap(superclass_map), D = wrap(origin_map),
    design = "AA\nBB\nCD", heights = c(92, 90, 94)
)
main_pdf <- save_figure_panel(tagged(main), "chemical-space", figure_dir, 180, 276)
datasets_pdf <- save_figure_panel(datasets_panel, "chemical-space-supplement-datasets", figure_dir, 180, maps_height + 30)
views <- patchwork::wrap_plots(
    A = wrap(umap_panel), B = wrap(source_map), C = wrap(resources_landscape), design = "AB\nCC", heights = c(98, 104)
)
views_pdf <- save_figure_panel(tagged(views), "chemical-space-supplement-views", figure_dir, 180, 202)

# The captioned PDFs need xelatex and the LaTeX class "standalone" (shell.nix).
if (nzchar(Sys.which("kpsewhich")) && length(suppressWarnings(system2("kpsewhich", "standalone.cls", stdout = TRUE)))) {
    compose_caption("chemical-space-supplement-datasets", datasets_pdf, file.path(figure_dir, "caption-supplement-datasets.tex"), file.path(figure_dir, "out"), panel_count = 1L)
    compose_caption("chemical-space-supplement-views", views_pdf, file.path(figure_dir, "caption-supplement-views.tex"), file.path(figure_dir, "out"), panel_count = 3L)
    compose_caption("chemical-space", main_pdf, file.path(figure_dir, "caption.tex"), file.path(figure_dir, "out"), panel_count = 4L)
} else {
    message("Captioned PDFs skipped: LaTeX class standalone not found")
}
inputs <- file.path(derived_dir, paste0("space_", c("compounds.tsv", "tree_1400.tsv.gz", "umap_700.tsv.gz", "umap_110.tsv.gz",
                                                   "labels.tsv",
                                                   "umap_descriptors.tsv.gz")))
write_derived_provenance("chemical-space", figure_dir, inputs, file.path(derived_dir, "release_identity.json"))
