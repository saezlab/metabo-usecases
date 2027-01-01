# figures/dataset-coverage-extended/build.R
#
# What of the published datasets does OmniPath Metabo hold? The figure
# dataset-coverage for the datasets listed as figure_datasets in the config.yml of
# the analysis. Draws only: every number comes from
# data/derived/bio-benchmark-extended/ (analyses/bio-benchmark-extended/).
#
# Main figure, each panel also saved on its own:
#   coverage           coverage per dataset, by level of the match (step 01)
#   origin             coverage by the organisms that a dataset names (step 04)
#   species            the spread over all LOTUS species (step 09 of the first benchmark)
#   overlap            UpSet plot: compounds shared by the datasets (step 04)
# Supplementary figure:
#   overlap-number     coverage by the number of datasets that share a compound (step 04)
#
# Style: docs/FIGURE_STYLE.md. What is named or shown: selection.yaml.

suppressPackageStartupMessages({
    library(metabo.figures)
    library(dplyr)
    library(tidyr)
    library(ggplot2)
})

figure_dir <- "figures/dataset-coverage-extended"
derived_dir <- "data/derived/bio-benchmark-extended"
read_derived <- function(name) {
    readr::read_tsv(file.path(derived_dir, paste0(name, ".tsv")), show_col_types = FALSE)
}
save_panel <- function(plot, name, data, width_mm, height_mm) {
    save_figure_panel(plot, name, figure_dir, width_mm, height_mm, data)
}

selection <- yaml::read_yaml(file.path(figure_dir, "selection.yaml"))
datasets <- benchmark_datasets_extended()
lead <- palette_lead()
text_mm <- font_sizes()$body / .pt
with_commas <- scales::label_comma()
dataset_factor <- function(id) factor(datasets[id], levels = datasets)
# Heights follow the number of datasets.
n_sets <- length(datasets) - 1L

# ---- Coverage per dataset ------------------------------------------------
#
# Unit: first InChIKey block. The datasets are chosen in the analysis
# (figure_datasets in its config.yml).

match_colours <- c(
    "Same stereochemistry" = lead[["teal"]],
    "Skeleton only: dataset gives no stereochemistry" = lead[["sky"]],
    "Skeleton only: OmniPath Metabo has no stereochemistry" = lead[["lime"]],
    "Skeleton only: stereochemistry differs" = lead[["amber"]],
    "Not in OmniPath Metabo" = lead[["unknown"]]
)
match_parts <- c("Exact" = 1, "Same stereochemistry" = 1, "Skeleton: dataset is flat" = 2, "Skeleton: OP is flat" = 3,
                 "Skeleton: other stereochemistry" = 4, "Skeleton: isotopes differ" = 4, "Not in OP" = 5)
coverage_data <- read_derived("match_levels") |>
    filter(unit == "first block", dataset %in% names(datasets)) |>
    mutate(part = names(match_colours)[match_parts[outcome]]) |>
    summarise(compounds = sum(n), .by = c(dataset, part, total)) |>
    mutate(share = compounds / total,
           in_op = 1 - sum(share[part == "Not in OmniPath Metabo"]), .by = dataset) |>
    mutate(row = dataset_factor(dataset), part = factor(part, names(match_colours)),
           note = paste0(scales::percent(in_op, 1), " of ", with_commas(total)))
stopifnot(!anyNA(coverage_data$part), setequal(coverage_data$dataset, setdiff(names(datasets), "op")))

coverage_panel <- plot_share_bars(
    coverage_data, match_colours, x_title = "Compounds of the dataset",
    note_title = "In OmniPath", legend_rows = 5L
)
coverage_height <- 30 + 6 * n_sets
save_panel(coverage_panel, "coverage",
           coverage_data |> arrange(row, part) |>
               select(dataset = row, match = part, compounds, total, share, share_in_omnipath = in_op),
           width_mm = 90, height_mm = coverage_height)

# ---- Coverage by origin --------------------------------------------------
#
# Only the organisms that the dataset itself names. A compound counts in every
# group for which the dataset reports it. Groups of fewer than 20 compounds are
# not shown.

origin_levels <- c("Human", "Other animals", "Marine organisms", "Plants and algae", "Fungi", "Bacteria", "Other or unspecified", "Not given")
origin_titles <- c("Other or unspecified" = "Other or\nunspecified", "Not given" = "Not given in\nthe dataset")
found_colours <- c("In OmniPath Metabo" = lead[["teal"]], "Not in OmniPath Metabo" = lead[["unknown"]])
origin_data <- read_derived("origin_coverage") |>
    filter(compounds >= selection$smallest) |>
    mutate(origin = factor(origin, origin_levels, coalesce(origin_titles[origin_levels], origin_levels)),
           row = droplevels(dataset_factor(dataset)), share_missing = 1 - share_in_op,
           note = paste0(scales::percent(share_in_op, 1), " of ", with_commas(compounds)))
stopifnot(!anyNA(origin_data$origin))
origin_panel <- origin_data |>
    pivot_longer(c(share_in_op, share_missing), names_to = "part", values_to = "share") |>
    mutate(part = factor(ifelse(part == "share_in_op", names(found_colours)[1], names(found_colours)[2]), names(found_colours))) |>
    ggplot(aes(x = share, y = row)) +
    geom_col(aes(fill = part), position = position_stack(reverse = TRUE), width = 0.7) +
    geom_text(data = origin_data, aes(x = 1.03, label = note), hjust = 0, size = text_mm) +
    facet_grid(origin ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_y_discrete(limits = \(x) rev(x)) +
    scale_x_continuous(labels = scales::percent, expand = c(0, 0)) +
    scale_fill_manual(values = found_colours, name = NULL) +
    coord_cartesian(xlim = c(0, 1), clip = "off") +
    labs(x = "Compounds reported from the organisms", y = NULL) +
    theme_bw_metabo(width_mm = 89) +
    theme(legend.position = "bottom", legend.location = "plot", panel.grid.major.y = element_blank(),
          strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1),
          strip.background = element_blank(), panel.spacing.y = unit(1.2, "mm"), plot.margin = margin(3, 17, 2, 1, "mm"))
origin_height <- 20 + 4 * nrow(origin_data) + 2.5 * n_distinct(origin_data$origin)
save_panel(origin_panel, "origin",
           select(origin_data, origin, dataset = row, compounds, in_omnipath = in_op, share_in_omnipath = share_in_op) |>
               mutate(origin = sub("\n", " ", origin)) |> arrange(origin, dataset),
           width_mm = 90, height_mm = origin_height)

# ---- Coverage per species -------------------------------------------------
#
# One point per species with at least 20 compounds. The diamond is the share
# of all compounds of the group (kingdom or domain), each counted once: it is
# below the box where many compounds are known from few species. Species
# outside the four groups (brown algae, protists) are left out. Species are
# named by LOTUS only; the numbers are those of the first benchmark.

terms <- readr::read_tsv("data/derived/bio-benchmark/coverage_by_term.tsv", show_col_types = FALSE)
group_rows <- c("Bacteria" = "Bacteria", "Fungi" = "Fungi",
                "Plants and algae" = "Archaeplastida", "All animals" = "Metazoa")
group_colours <- c("Bacteria" = lead[["teal"]], "Fungi" = lead[["amber"]],
                   "Plants and algae" = lead[["green"]], "All animals" = lead[["coral"]])
pooled <- terms |>
    filter(dataset == "lotus", (field == "domain" & term == "Bacteria") | field == "kingdom") |>
    mutate(group = names(group_rows)[match(term, group_rows)]) |>
    transmute(group, compounds, share_in_op)
stopifnot(nrow(pooled) == 4, !anyNA(pooled$group))
species_data <- terms |>
    mutate(group = sub("^Animals$", "All animals", group)) |>
    filter(dataset == "lotus", field == "species", group %in% names(group_rows)) |>
    mutate(label = ifelse(term %in% selection$species, term, NA)) |>
    # fixed vertical spread, the same in every run
    arrange(group, term) |>
    mutate(spread = ((row_number() * 0.618034) %% 1 - 0.5) * 0.34, .by = group)
missing_species <- setdiff(selection$species, species_data$label)
if (length(missing_species)) stop("Not in the data: ", toString(missing_species))
group_labels <- species_data |>
    count(group) |> left_join(pooled, by = "group") |>
    mutate(y = match(group, rev(names(group_rows))),
           axis = sprintf("%s\n%s species\n%s compounds", group, with_commas(n), with_commas(compounds)))
species_data <- left_join(species_data, select(group_labels, group, y), by = "group")

species_panel <- ggplot(species_data, aes(x = share_in_op, colour = group)) +
    # 4,226 plant species need small, faint points; the other groups do not
    geom_point(aes(y = y - 0.2 + spread * 0.8, size = group == "Plants and algae", alpha = group == "Plants and algae"), stroke = 0) +
    scale_size_manual(values = c(`TRUE` = 0.35, `FALSE` = 0.8), guide = "none") +
    scale_alpha_manual(values = c(`TRUE` = 0.3, `FALSE` = 0.55), guide = "none") +
    geom_boxplot(aes(y = y + 0.13, group = group), width = 0.16, outlier.shape = NA, linewidth = 0.35, fill = "white") +
    geom_point(data = filter(species_data, !is.na(label)), aes(y = y - 0.2 + spread * 0.8), size = 1.1) +
    ggrepel::geom_text_repel(
        data = filter(species_data, !is.na(label)),
        aes(y = y - 0.2 + spread * 0.8, label = sub("^(\\w)\\w+ ", "\\1. ", label)),
        colour = "black", fontface = "italic", size = text_mm, seed = 1, min.segment.length = 0,
        segment.size = 0.2, box.padding = 0.25, bg.color = "white", bg.r = 0.15, max.overlaps = Inf
    ) +
    geom_point(data = group_labels, aes(y = y + 0.32, fill = group), shape = 23, size = 2, colour = "black", stroke = 0.3) +
    geom_text(data = group_labels, aes(y = y + 0.32, label = paste0("all: ", scales::percent(share_in_op, 1))),
              colour = "black", size = text_mm, hjust = 0, nudge_x = 0.025) +
    scale_colour_manual(values = group_colours, guide = "none") +
    scale_fill_manual(values = group_colours, guide = "none") +
    scale_x_continuous(labels = scales::percent, limits = c(0, 1), expand = expansion(add = 0.02)) +
    scale_y_continuous(breaks = group_labels$y, labels = group_labels$axis, limits = c(0.55, 4.5), expand = c(0, 0)) +
    labs(x = "Compounds of a species in OmniPath Metabo", y = NULL) +
    theme_bw_metabo(width_mm = 89) +
    theme(panel.grid.major.y = element_blank(), axis.ticks.y = element_blank())
save_panel(species_panel, "species",
           bind_rows(
               transmute(species_data, level = "species", group, name = term, compounds, share_in_omnipath = share_in_op),
               transmute(pooled, level = "whole group", group, name = group, compounds, share_in_omnipath = share_in_op)),
           width_mm = 90, height_mm = 140)

# ---- Overlap of the datasets ---------------------------------------------
#
# First the compounds that only one dataset has, for every dataset, then the
# largest combinations of several.

overlap_data <- read_derived("dataset_overlap") |>
    mutate(shared = grepl("+", datasets, fixed = TRUE)) |>
    arrange(shared, desc(compounds)) |>
    filter(!shared | row_number() <= selection$combinations, .by = shared) |>
    mutate(position = row_number())
# a dataset without compounds of its own has no column there
stopifnot(sum(!overlap_data$shared) <= n_sets)
overlap_bars <- overlap_data |>
    mutate(missing = compounds - in_op) |>
    pivot_longer(c(in_op, missing), names_to = "part", values_to = "n") |>
    mutate(part = factor(ifelse(part == "in_op", names(found_colours)[1], names(found_colours)[2]), names(found_colours)))
overlap_top <- ggplot(overlap_bars, aes(x = position, y = n)) +
    geom_col(aes(fill = part), position = position_stack(reverse = TRUE), width = 0.7) +
    # the first label is wider than its column and would touch the axis
    geom_text(data = overlap_data, aes(x = position + 0.1 * (position == 1), y = compounds, label = with_commas(compounds)), vjust = -0.4, size = text_mm) +
    scale_fill_manual(values = found_colours, name = NULL) +
    scale_x_continuous(limits = c(0.5, nrow(overlap_data) + 0.5), expand = c(0, 0)) +
    scale_y_continuous(labels = with_commas, expand = expansion(c(0, 0.1))) +
    geom_vline(xintercept = sum(!overlap_data$shared) + 0.5, colour = "grey60", linewidth = 0.3, linetype = "dashed") +
    annotate("text", x = sum(!overlap_data$shared) + c(0.3, 0.7), y = Inf, label = c("only in one dataset", "largest shared combinations"),
             hjust = c(1, 0), vjust = 1.6, size = text_mm, fontface = "bold") +
    coord_cartesian(clip = "off") +
    labs(x = NULL, y = "Compounds in exactly\nthese datasets") + theme_bw_metabo(width_mm = 180) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.grid.major.x = element_blank(),
          legend.position = "inside", legend.position.inside = c(0.85, 0.7))
overlap_share <- ggplot(overlap_data, aes(x = position, y = 1, fill = share_in_op)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(aes(label = scales::percent(share_in_op, 1), colour = share_in_op > 0.6), size = text_mm) +
    scale_fill_gradient(low = "white", high = lead[["teal"]], limits = c(0, 1), guide = "none") +
    scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "white"), guide = "none") +
    scale_x_continuous(limits = c(0.5, nrow(overlap_data) + 0.5), expand = c(0, 0)) +
    scale_y_continuous(breaks = 1, labels = "In OmniPath Metabo", expand = c(0, 0)) +
    labs(x = NULL, y = NULL) + theme_bw_metabo(width_mm = 180) +
    theme(axis.text.x = element_blank(), axis.ticks = element_blank(), panel.grid.major = element_blank())
# Every dataset has a row, also if none of its combinations is among the largest.
overlap_sets <- datasets[names(datasets) != "op"]
overlap_sizes <- coverage_data |> distinct(dataset, total)
overlap_labels <- setNames(sprintf("%s (%s)", overlap_sets, with_commas(overlap_sizes$total[match(names(overlap_sets), overlap_sizes$dataset)])),
                           names(overlap_sets))
overlap_panel <- patchwork::wrap_plots(overlap_top, overlap_share, plot_set_matrix(overlap_data$datasets, overlap_labels),
                                       ncol = 1, heights = c(1, 0.16, 0.12 * n_sets))
overlap_height <- 45 + 4.5 * n_sets
save_panel(overlap_panel, "overlap",
           transmute(overlap_data, datasets = vapply(strsplit(datasets, "+", fixed = TRUE), \(x) toString(overlap_sets[x]), ""),
                     compounds, in_omnipath = in_op, share_in_omnipath = share_in_op), 180, overlap_height)

number_data <- read_derived("overlap_by_number") |>
    mutate(number = factor(ifelse(datasets >= 5, "5 or more", datasets), c("1", "2", "3", "4", "5 or more"))) |>
    summarise(compounds = sum(compounds), in_op = sum(in_op), .by = number) |> mutate(share = in_op / compounds)
number_panel <- ggplot(number_data, aes(x = number, y = share)) +
    geom_col(fill = lead[["teal"]], width = 0.7) +
    geom_text(aes(label = paste0(scales::percent(share, 1), "\nof ", with_commas(compounds))), vjust = -0.2, size = text_mm, lineheight = 0.9) +
    scale_y_continuous(labels = scales::percent, breaks = seq(0, 1, 0.25), limits = c(0, 1.2), expand = c(0, 0)) +
    labs(x = "Number of datasets that contain the compound", y = "Compounds in OmniPath Metabo") +
    theme_bw_metabo(width_mm = 89) + theme(panel.grid.major.x = element_blank())
save_panel(number_panel, "overlap-number", rename(number_data, datasets = number, in_omnipath = in_op, share_in_omnipath = share), 75, 60)

# ---- Composites ----------------------------------------------------------

wrap <- function(plot) patchwork::wrap_elements(full = plot)
tagged <- function(composite) {
    composite + patchwork::plot_annotation(tag_levels = "A") & theme(plot.tag = theme_bw_metabo(width_mm = 180)$plot.tag)
}
main <- patchwork::wrap_plots(
    A = wrap(coverage_panel), B = wrap(origin_panel), C = wrap(species_panel), D = wrap(overlap_panel),
    design = "AC\nBC\nDD", heights = c(coverage_height, origin_height, overlap_height)
)
main_pdf <- save_figure_panel(tagged(main), "dataset-coverage-extended", figure_dir, 180, coverage_height + origin_height + overlap_height + 8)
supplement_pdf <- save_figure_panel(number_panel, "dataset-coverage-extended-supplement", figure_dir, 89, 65)

# The captioned PDFs need xelatex and the LaTeX class "standalone" (shell.nix).
if (nzchar(Sys.which("kpsewhich")) && length(suppressWarnings(system2("kpsewhich", "standalone.cls", stdout = TRUE)))) {
    compose_caption("dataset-coverage-extended-supplement", supplement_pdf, file.path(figure_dir, "caption-supplement.tex"), file.path(figure_dir, "out"), panel_count = 1L)
    compose_caption("dataset-coverage-extended", main_pdf, file.path(figure_dir, "caption.tex"), file.path(figure_dir, "out"), panel_count = 4L)
} else {
    message("Captioned PDFs skipped: LaTeX class standalone not found")
}
inputs <- c(file.path(derived_dir, paste0(c("match_levels", "origin_coverage", "dataset_overlap", "overlap_by_number"), ".tsv")),
            "data/derived/bio-benchmark/coverage_by_term.tsv")
write_derived_provenance("dataset-coverage-extended", figure_dir, inputs, file.path(derived_dir, "release_identity.json"))
