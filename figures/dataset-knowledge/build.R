# figures/dataset-knowledge/build.R
#
# What does OmniPath Metabo know about the compounds it shares with the
# published datasets? Draws only: every number comes from
# data/derived/bio-benchmark/ (analyses/bio-benchmark/).
#
# Panels of the full version, each also saved on its own; the main version has
# classes, resources-per-compound, knowledge-kinds and protein-links:
#   classes                 coverage per chemical superclass (step 07)
#   class-composition       superclasses of the compounds found and not found (step 07)
#   knowledge-kinds         kinds of knowledge, one group of columns per dataset (step 06)
#   protein-links           types of links to proteins and genes (step 10)
#   resources-per-compound  how many resources contain a compound (step 10)
#   entries                 entries per matched compound, with an example (step 06)
# Saved on their own only, as candidates for the supplement:
#   links-per-compound      number of links, median and quartiles (step 06)
#   knowledge-areas         diseases, tissues and pathways (step 10)
#   entry-reasons           why a compound has several entries (step 06)
#
# Style: docs/FIGURE_STYLE.md. What is shown: selection.yaml.

suppressPackageStartupMessages({
    library(metabo.figures)
    library(dplyr)
    library(ggplot2)
})

figure_dir <- "figures/dataset-knowledge"
derived_dir <- "data/derived/bio-benchmark"
read_derived <- function(name) {
    readr::read_tsv(file.path(derived_dir, paste0(name, ".tsv")), show_col_types = FALSE)
}
save_panel <- function(plot, name, data, width_mm, height_mm) {
    save_figure_panel(plot, name, figure_dir, width_mm, height_mm, data)
}

# The control is left out. All of OmniPath Metabo is the reference.
datasets <- benchmark_datasets()
datasets <- datasets[names(datasets) != "gnpssynthesis"]
lead <- palette_lead()
with_commas <- scales::label_comma()
dataset_factor <- function(id) factor(datasets[id], levels = datasets)
text_mm <- font_sizes()$body / .pt
selection <- yaml::read_yaml(file.path(figure_dir, "selection.yaml"))

# ---- Coverage per chemical class -----------------------------------------
#
# The classes come from Giné et al. 2026, a provisional source (decision D9 of
# the analysis). The control is left out: 90% of it has no class.

class_data <- read_derived("class_coverage") |>
    filter(dataset %in% names(datasets), dataset != "gnpssynthesis") |>
    summarise(compounds = sum(first_blocks), in_op = sum(in_op), .by = c(dataset, superclass)) |>
    mutate(share = in_op / compounds)
class_order <- class_data |> filter(superclass != "unclassified") |>
    summarise(n = sum(compounds), .by = superclass) |> arrange(desc(n)) |> pull(superclass)
class_cells <- function(classes) {
    class_data |>
        filter(superclass %in% c(classes, "unclassified")) |>
        mutate(row = factor(superclass, c(classes, "unclassified"), c(classes, "No class in the source")),
               column = droplevels(dataset_factor(dataset)),
               share = ifelse(compounds >= selection$smallest, share, NA)) |>
        arrange(row, column)
}
class_source_data <- function(data) {
    transmute(data, superclass = row, dataset = column, compounds, in_omnipath = in_op, share_in_omnipath = share)
}
main_classes <- class_cells(head(class_order, selection$superclasses))
# Column headings with the size of each dataset.
dataset_sizes <- class_data |> summarise(n = sum(compounds), .by = dataset)
size_labels <- setNames(paste0(sub("SpecGym", "\nSpecGym", sub(" ", "\n", datasets[dataset_sizes$dataset])), "\n", with_commas(dataset_sizes$n)),
                        datasets[dataset_sizes$dataset])
classes_panel <- plot_share_heatmap(main_classes, "In OmniPath") +
    scale_x_discrete(position = "top", expand = c(0, 0), labels = size_labels)
save_panel(classes_panel, "classes", class_source_data(main_classes), width_mm = 95, height_mm = 75)

# ---- Class composition ---------------------------------------

part_labels <- c("OP only" = "OmniPath Metabo only", "shared" = "In OmniPath", "dataset only" = "Not in OmniPath")
composition_classes <- head(class_order, 7)
composition_colours <- c(setNames(unname(lead[1:7]), composition_classes), "Other superclass" = lead[["pink"]],
                         "No class in the source" = lead[["unknown"]])
composition_data <- read_derived("class_by_set") |>
    filter(part != "OP only", dataset != "gnpssynthesis") |>
    mutate(class = case_when(superclass == "unclassified" ~ "No class in the source",
                             superclass %in% composition_classes ~ superclass, TRUE ~ "Other superclass"),
           class = factor(class, names(composition_colours)), part = factor(part_labels[part], rev(part_labels)),
           title = droplevels(dataset_factor(dataset))) |>
    summarise(compounds = sum(first_blocks), share = sum(share), .by = c(title, part, class)) |> arrange(title, part, class)
composition_panel <- ggplot(composition_data, aes(x = share, y = part, fill = class)) +
    geom_col(position = position_stack(reverse = TRUE), width = 0.7) +
    facet_wrap(~title, ncol = 1, strip.position = "top") +
    scale_x_continuous(labels = scales::percent, expand = c(0, 0)) + scale_fill_manual(values = composition_colours, name = NULL) +
    labs(x = "Compounds, by chemical superclass", y = NULL) + theme_bw_metabo(width_mm = 89) +
    theme(legend.position = "bottom", legend.location = "plot", panel.grid.major.y = element_blank(),
          plot.margin = margin(2, 5, 2, 2, "mm")) + guides(fill = guide_legend(ncol = 2))
save_panel(composition_panel, "class-composition", rename(composition_data, dataset = title, superclass = class), 90, 95)

# ---- Kinds of knowledge --------------------------------------------------

kind_labels <- c(gene_product = "Proteins and genes", reaction = "Reactions", pathway = "Pathways", disease = "Diseases",
                 food = "Foods", species_metabolite = "Organisms", biospecimen = "Biospecimens", tissue = "Tissues",
                 cell_type = "Cell types", subcellular = "Cell compartments")
# One group of columns per dataset, one column per kind. A compound can have
# several kinds, so the columns of a dataset do not add up to 100 %.
kind_colours <- c(gene_product = lead[["teal"]], biospecimen = lead[["amber"]], disease = lead[["magenta"]],
                  subcellular = lead[["sky"]], reaction = lead[["coral"]], pathway = lead[["green"]], food = lead[["lime"]],
                  species_metabolite = lead[["pink"]], tissue = palette_rwth()[["blue_marguerite"]],
                  cell_type = palette_rwth()[["scorpion"]], none = lead[["unknown"]])
kind_labels <- c(kind_labels, none = "None of these")
stopifnot(setequal(names(kind_colours), names(kind_labels)))
no_kind <- read_derived("knowledge_per_compound") |>
    filter(scope == "any stereoisomer", kinds == 0) |> transmute(dataset, kind = "none", compounds, total, share)
kind_data <- read_derived("knowledge_by_kind") |>
    filter(scope == "any stereoisomer") |> select(dataset, kind, compounds, total, share) |> bind_rows(no_kind) |>
    filter(kind %in% names(kind_labels), dataset %in% names(datasets)) |>
    mutate(column = dataset_factor(dataset), part = factor(kind, names(kind_colours)),
           # below 1 % the column is as good as empty
           label = ifelse(share >= 0.01, round(100 * share), "")) |>
    arrange(column, part)
stopifnot(nrow(kind_data) == length(kind_labels) * length(datasets))
kind_axis <- kind_data |> distinct(column, total) |>
    with(setNames(paste0(column, "\n", with_commas(total), " compounds"), column))
kinds_panel <- ggplot(kind_data, aes(x = column, y = share, fill = part)) +
    geom_vline(xintercept = seq_len(length(datasets) - 1) + 0.5, colour = "grey85", linewidth = 0.3) +
    geom_col(position = position_dodge(width = 0.92), width = 0.86) +
    geom_text(aes(label = label), position = position_dodge(width = 0.92), vjust = -0.35, size = text_mm) +
    scale_fill_manual(values = kind_colours, labels = kind_labels, name = NULL) +
    scale_x_discrete(labels = kind_axis, expand = expansion(add = 0.5)) +
    scale_y_continuous(labels = scales::percent, limits = c(0, 0.85), breaks = seq(0, 0.8, 0.2), expand = c(0, 0)) +
    labs(x = NULL, y = "Matched compounds with this knowledge") + guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
    theme_bw_metabo(width_mm = 180) +
    theme(panel.grid.major.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "bottom",
          plot.margin = margin(2, 2, 2, 6, "mm"))
save_panel(kinds_panel, "knowledge-kinds",
           transmute(kind_data, dataset = column, kind = kind_labels[kind], compounds, total, share), 180, 80)

# ---- Links per compound --------------------------------------------------

# Same order and colours as the columns above.
partner_data <- read_derived("knowledge_partners") |>
    filter(scope == "any stereoisomer", kind %in% names(kind_labels), dataset %in% names(datasets), compounds >= selection$smallest) |>
    mutate(column = dataset_factor(dataset), part = factor(kind, names(kind_colours))) |> arrange(column, part)
links_panel <- ggplot(partner_data, aes(x = column, y = median, colour = part)) +
    geom_vline(xintercept = seq_len(length(datasets) - 1) + 0.5, colour = "grey85", linewidth = 0.3) +
    geom_linerange(aes(ymin = q25, ymax = q75), position = position_dodge(width = 0.85), linewidth = 1.1, alpha = 0.55) +
    geom_point(position = position_dodge(width = 0.85), size = 1.6) +
    scale_colour_manual(values = kind_colours, labels = kind_labels, name = NULL) +
    scale_x_discrete(expand = expansion(add = 0.5)) + scale_y_log10(labels = with_commas) +
    labs(x = NULL, y = "Links per compound that has any\n(median and quartiles)") + guides(colour = guide_legend(nrow = 2, byrow = TRUE)) +
    theme_bw_metabo(width_mm = 180) +
    theme(panel.grid.major.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "bottom")
save_panel(links_panel, "links-per-compound",
           transmute(partner_data, dataset = column, kind = kind_labels[kind], compounds, q25, median, q75, max), 180, 75)

# ---- Types of protein links ----------------------------------------------

link_colours <- c("Enzyme regulators" = lead[["teal"]], "Transporters" = lead[["green"]], "Receptors and signalling" = lead[["magenta"]],
                  "Drug targets and assays" = lead[["amber"]], "Networks and other links" = lead[["sky"]])
matched_sets <- datasets[names(datasets) != "op"]
protein_data <- read_derived("protein_link_types") |>
    mutate(link_type = sub("^Drug targets and binding assays$", "Drug targets and assays", link_type)) |>
    filter(dataset %in% names(matched_sets), link_type %in% names(link_colours)) |>
    mutate(column = droplevels(dataset_factor(dataset)), part = factor(link_type, names(link_colours)),
           label = ifelse(share >= 0.01, round(100 * share), "")) |> arrange(column, part)
stopifnot(nrow(protein_data) == length(link_colours) * length(matched_sets))
protein_panel <- ggplot(protein_data, aes(x = column, y = share, fill = part)) +
    geom_vline(xintercept = seq_len(length(matched_sets) - 1) + 0.5, colour = "grey85", linewidth = 0.3) +
    geom_col(position = position_dodge(width = 0.9), width = 0.82) +
    geom_text(aes(label = label), position = position_dodge(width = 0.9), vjust = -0.35, size = text_mm) +
    scale_fill_manual(values = link_colours, name = NULL) + scale_x_discrete(expand = expansion(add = 0.5), labels = \(x) sub("SpecGym", "\nSpecGym", sub(" ", "\n", x))) +
    scale_y_continuous(labels = scales::percent, limits = c(0, 0.75), breaks = seq(0, 0.6, 0.2), expand = c(0, 0)) +
    labs(x = NULL, y = "Matched compounds with this link") + guides(fill = guide_legend(ncol = 2)) + theme_bw_metabo(width_mm = 89) +
    theme(panel.grid.major.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "bottom", legend.location = "plot")
save_panel(protein_panel, "protein-links", select(protein_data, dataset = column, link_type, compounds, total, share), 89, 75)

# ---- Resources per compound ----------------------------------------------

resource_levels <- c("1 resource", "2", "3-4", "5-9", "10 or more")
resource_colours <- setNames(c(lead[["unknown"]], grDevices::colorRampPalette(c(lead[["sky"]], lead[["teal"]]))(4)), resource_levels)
resource_means <- read_derived("resources_summary")
resource_data <- read_derived("resources_per_compound") |>
    filter(dataset %in% names(matched_sets)) |>
    mutate(row = droplevels(dataset_factor(dataset)), part = cut(resources, c(0, 1, 2, 4, 9, Inf), resource_levels)) |>
    summarise(compounds = sum(compounds), share = sum(share), .by = c(dataset, row, part)) |>
    mutate(mean = resource_means$mean_resources[match(dataset, resource_means$dataset)], note = sprintf("%.1f", mean)) |> arrange(row, part)
resources_panel <- plot_share_bars(resource_data, resource_colours, x_title = "Compounds by number of resources",
                                   note_title = "Mean", legend_rows = 2L)
save_panel(resources_panel, "resources-per-compound",
           select(resource_data, dataset = row, resources = part, compounds, share, mean_resources = mean), 89, 75)

# ---- Areas of knowledge --------------------------------------------------

area_titles <- c(disease = "Disease", tissue = "Tissue", pathway = "Pathway")
area_data <- read_derived("knowledge_areas") |>
    filter(dataset %in% names(matched_sets), kind %in% names(area_titles)) |>
    transmute(dataset, kind, area, compounds, share = share_of_linked) |>
    # every area for every dataset: an area without a compound is 0
    tidyr::complete(tidyr::nesting(kind, area), dataset, fill = list(compounds = 0, share = 0)) |>
    mutate(mean_share = mean(share), .by = c(kind, area))
kept <- area_data |> distinct(kind, area, mean_share) |> filter(!grepl("^Other", area)) |>
    slice_max(mean_share, n = selection$areas, by = kind, with_ties = FALSE)
area_data <- semi_join(area_data, kept, by = c("kind", "area")) |>
    mutate(column = droplevels(dataset_factor(dataset)), kind = factor(area_titles[kind], area_titles),
           row = reorder(paste(area, kind, sep = "___"), mean_share), label = ifelse(share < 0.0995, ifelse(share < 0.005, "<1", round(100 * share)), round(100 * share))) |>
    arrange(kind, desc(row), column)
areas_panel <- ggplot(area_data, aes(x = column, y = row, fill = share)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(aes(label = label, colour = share > 0.6), size = text_mm, show.legend = FALSE) +
    facet_grid(kind ~ ., scales = "free_y", space = "free_y") +
    scale_fill_gradient(low = "white", high = lead[["teal"]], limits = c(0, 1), labels = scales::percent, name = "Compounds with a link of the kind",
                        guide = guide_colourbar(barwidth = unit(40, "mm"), barheight = unit(2.4, "mm"), title.position = "top",
                                                title.hjust = 0.5, frame.colour = "grey60", frame.linewidth = 0.2)) +
    scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "white")) +
    scale_x_discrete(position = "top", expand = c(0, 0), labels = \(x) sub("SpecGym", "\nSpecGym", sub(" ", "\n", x))) +
    scale_y_discrete(expand = c(0, 0), labels = \(x) stringr::str_to_sentence(sub("___.*", "", x))) +
    labs(x = NULL, y = NULL) + theme_bw_metabo(width_mm = 120) + theme(legend.position = "bottom", panel.grid.major = element_blank())
save_panel(areas_panel, "knowledge-areas", select(area_data, kind, area, dataset = column, compounds, share), 120, 145)

# ---- Entries per compound ------------------------------------------------

# Ordered scale: light to dark. One entry is the plain case.
entry_labels <- c("1" = "1 entry", "2" = "2", "3" = "3", "4" = "4", "5 or more" = "5 or more")
entry_colours <- setNames(c(lead[["unknown"]], grDevices::colorRampPalette(c(lead[["sky"]], lead[["teal"]]))(4)), entry_labels)
entry_data <- read_derived("entries_per_compound") |>
    filter(dataset %in% names(datasets)) |>
    mutate(row = dataset_factor(dataset), part = factor(entry_labels[entries], entry_labels),
           several = 1 - share[entries == "1"], .by = dataset) |>
    mutate(note = scales::percent(several, 1)) |> arrange(row, part)
stopifnot(!anyNA(entry_data$part))
entry_bars <- plot_share_bars(entry_data, entry_colours, x_title = "Compounds by number of entries",
                              note_title = "2 or more", legend_rows = 2L) +
    theme(plot.margin = margin(6, 12, 2, 2, "mm"))

# The example: lactic acid. Columns are the form, rows the charge state.
example <- read_derived("entries_example") |>
    mutate(form = case_when(grepl("UHFFFAOYSA", inchikey) ~ "Not specified", grepl("REOHCLBHSA", inchikey) ~ "L form", TRUE ~ "D form"),
           form = factor(form, c("Not specified", "L form", "D form")),
           charge = factor(ifelse(grepl("-N$", inchikey), "Acid", "Ion"), c("Ion", "Acid")),
           name = sub("2-hydroxypropanoic acid", "lactic acid", label))
stopifnot(nrow(example) == 6, nrow(distinct(example, form, charge)) == 6)
example_panel <- ggplot(example, aes(x = form, y = charge)) +
    geom_tile(aes(fill = form != "Not specified"), colour = "white", linewidth = 0.8, alpha = 0.6) +
    geom_text(aes(label = name), size = text_mm) +
    scale_fill_manual(values = c(`TRUE` = lead[["sky"]], `FALSE` = lead[["unknown"]]), guide = "none") +
    scale_x_discrete(position = "top", expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
    labs(x = NULL, y = NULL, title = "Example: one compound, six entries") + theme_bw_metabo(width_mm = 89) +
    theme(panel.grid.major = element_blank(), panel.border = element_blank(), axis.ticks = element_blank())
entries_panel <- patchwork::wrap_plots(example_panel, entry_bars, ncol = 1, heights = c(0.28, 1))
save_panel(entries_panel, "entries", select(entry_data, dataset = row, entries = part, compounds, share), 90, 85)
readr::write_csv(select(example, form, charge, name, inchikey, relations = relation_count),
                 file.path(figure_dir, "source_data", "entries-example.csv"))

reason_labels <- c("stereoisomers or isotopes" = "Other stereoisomers or isotopes", "charge states" = "Other charge states", "both" = "Both")
reason_data <- read_derived("entries_reasons") |>
    filter(dataset %in% names(datasets)) |>
    mutate(row = dataset_factor(dataset), part = factor(reason_labels[reason], reason_labels), share = share_of_several,
           note = with_commas(sum(compounds)), .by = dataset) |> arrange(row, part)
stopifnot(!anyNA(reason_data$part))
reasons_panel <- plot_share_bars(reason_data, setNames(unname(lead[c("teal", "amber", "lime")]), reason_labels),
                                 x_title = "Compounds with several entries, by reason", note_title = "Compounds", legend_rows = 2L)
save_panel(reasons_panel, "entry-reasons", select(reason_data, dataset = row, reason = part, compounds, share), 100, 60)

# ---- Composite -----------------------------------------------------------

# The entries without the example, which needs the width of the separate plot.
# ---- Composites ----------------------------------------------------------
#
# The main version has few panels; the full version keeps all that were
# considered for it. Their captions are caption.tex and caption-full.tex.

tagged <- function(composite) {
    composite + patchwork::plot_annotation(tag_levels = "A") &
        theme(plot.tag = theme_bw_metabo(width_mm = 180)$plot.tag)
}
wrap <- function(plot) patchwork::wrap_elements(full = plot)

# The protein links are as wide as the kinds here, so that the two line up.
wide_protein <- protein_panel + guides(fill = guide_legend(nrow = 1)) + scale_x_discrete(expand = expansion(add = 0.5)) +
    theme(legend.location = "panel")
main <- ((wrap(classes_panel) | wrap(resources_panel)) + patchwork::plot_layout(widths = c(100, 80))) /
    wrap(kinds_panel) / wrap(wide_protein) + patchwork::plot_layout(heights = c(80, 74, 58))
main_pdf <- save_figure_panel(tagged(main), "dataset-knowledge", figure_dir, 180, 212)

panels <- lapply(list(classes_panel, composition_panel, kinds_panel, protein_panel, resources_panel, entry_bars),
                 wrap)
full <- ((panels[[1]] | panels[[2]]) + patchwork::plot_layout(widths = c(95, 85))) / panels[[3]] /
    ((panels[[4]] | panels[[5]] | panels[[6]]) + patchwork::plot_layout(widths = c(66, 56, 58))) +
    patchwork::plot_layout(heights = c(82, 74, 74))
full_pdf <- save_figure_panel(tagged(full), "dataset-knowledge-full", figure_dir, 180, 230)

# The captioned PDFs need xelatex and the LaTeX class "standalone" (shell.nix).
if (nzchar(Sys.which("kpsewhich")) && length(suppressWarnings(system2("kpsewhich", "standalone.cls", stdout = TRUE)))) {
    compose_caption("dataset-knowledge-full", full_pdf, file.path(figure_dir, "caption-full.tex"), file.path(figure_dir, "out"), panel_count = 6L)
    compose_caption("dataset-knowledge", main_pdf, file.path(figure_dir, "caption.tex"), file.path(figure_dir, "out"), panel_count = 4L)
} else {
    message("Captioned PDFs skipped: LaTeX class standalone not found")
}
inputs <- file.path(derived_dir, c("class_coverage.tsv", "class_by_set.tsv", "knowledge_per_compound.tsv",
                                   "knowledge_by_kind.tsv", "entries_per_compound.tsv", "entries_reasons.tsv",
                                   "entries_example.tsv", "knowledge_partners.tsv", "protein_link_types.tsv",
                                   "resources_per_compound.tsv", "resources_summary.tsv", "knowledge_areas.tsv"))
write_derived_provenance("dataset-knowledge", figure_dir, inputs, file.path(derived_dir, "release_identity.json"))
