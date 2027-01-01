# figures/dataset-knowledge-extended/build.R
#
# What does OmniPath Metabo know about the compounds it shares with the
# published datasets? The figure dataset-knowledge for the datasets listed as
# figure_datasets in the config.yml of the analysis. Draws only: every number
# comes from data/derived/bio-benchmark-extended/ (step 05).
#
# Main figure, each panel also saved on its own:
#   classes                  coverage per chemical superclass
#   resources-per-compound   how many resources contain a compound
#   knowledge-kinds          kinds of knowledge, one group of columns per dataset
#   protein-links            types of links to proteins and genes
# Supplementary figure:
#   class-composition        superclasses of the compounds found and not found
#   entries                  entries per matched compound
#
# Style: docs/FIGURE_STYLE.md. What is shown: selection.yaml.

suppressPackageStartupMessages({
    library(metabo.figures)
    library(dplyr)
    library(ggplot2)
})

figure_dir <- "figures/dataset-knowledge-extended"
derived_dir <- "data/derived/bio-benchmark-extended"
read_derived <- function(name) {
    readr::read_tsv(file.path(derived_dir, paste0(name, ".tsv")), show_col_types = FALSE)
}
save_panel <- function(plot, name, data, width_mm, height_mm) {
    save_figure_panel(plot, name, figure_dir, width_mm, height_mm, data)
}

# All of OmniPath Metabo is the reference.
datasets <- benchmark_datasets_extended()
matched_sets <- datasets[names(datasets) != "op"]
lead <- palette_lead()
with_commas <- scales::label_comma()
dataset_factor <- function(id) droplevels(factor(datasets[id], levels = datasets))
text_mm <- font_sizes()$body / .pt
# Heights follow the number of datasets.
n_sets <- length(matched_sets)
selection <- yaml::read_yaml(file.path(figure_dir, "selection.yaml"))

# ---- Coverage per chemical class -----------------------------------------
#
# The classes come from Giné et al. 2026, a provisional source (decision D9).

class_data <- read_derived("class_coverage") |> filter(dataset %in% names(matched_sets)) |> rename(share = share_in_op)
class_order <- class_data |> filter(superclass != "unclassified") |>
    summarise(n = sum(compounds), .by = superclass) |> arrange(desc(n)) |> pull(superclass)
shown_classes <- head(class_order, selection$superclasses)
class_cells <- class_data |>
    filter(superclass %in% c(shown_classes, "unclassified")) |>
    mutate(row = factor(superclass, c(shown_classes, "unclassified"), c(shown_classes, "No class in the source")),
           column = dataset_factor(dataset),
           share = ifelse(compounds >= selection$smallest, share, NA)) |>
    arrange(row, column)
# Column headings with the size of each dataset.
dataset_sizes <- summarise(class_data, n = sum(compounds), .by = dataset)
size_labels <- setNames(paste0(datasets[dataset_sizes$dataset], "\n", with_commas(dataset_sizes$n)),
                        datasets[dataset_sizes$dataset])
classes_panel <- plot_share_heatmap(class_cells, "In OmniPath") +
    scale_x_discrete(position = "top", expand = c(0, 0), labels = size_labels) +
    # the columns are too narrow for names side by side
    theme(axis.text.x.top = element_text(angle = 90, hjust = 0, vjust = 0.5, lineheight = 0.95), plot.margin = margin(4, 2, 1, 1, "mm"))
save_panel(classes_panel, "classes",
           transmute(class_cells, superclass = row, dataset = column, compounds, in_omnipath = in_op, share_in_omnipath = share), 97, 92)

# ---- Class composition ---------------------------------------------------

composition_classes <- head(class_order, 7)
composition_colours <- c(setNames(unname(lead[1:7]), composition_classes), "Other superclass" = lead[["pink"]],
                         "No class in the source" = lead[["unknown"]])
composition_data <- class_data |>
    transmute(dataset, superclass, `In OmniPath` = in_op, `Not in OmniPath` = compounds - in_op) |>
    tidyr::pivot_longer(c(`In OmniPath`, `Not in OmniPath`), names_to = "part", values_to = "compounds") |>
    mutate(class = case_when(superclass == "unclassified" ~ "No class in the source",
                             superclass %in% composition_classes ~ superclass, TRUE ~ "Other superclass"),
           class = factor(class, names(composition_colours)), part = factor(part, c("Not in OmniPath", "In OmniPath")),
           title = dataset_factor(dataset)) |>
    summarise(compounds = sum(compounds), .by = c(title, part, class)) |>
    mutate(share = compounds / sum(compounds), .by = c(title, part)) |> arrange(title, part, class)
composition_panel <- ggplot(composition_data, aes(x = share, y = part, fill = class)) +
    geom_col(position = position_stack(reverse = TRUE), width = 0.8) +
    facet_grid(title ~ ., switch = "y", labeller = label_wrap_gen(14)) +
    scale_x_continuous(labels = scales::percent, expand = c(0, 0)) + scale_y_discrete(labels = c("In OmniPath" = "In", "Not in OmniPath" = "Not in")) +
    scale_fill_manual(values = composition_colours, name = NULL) +
    labs(x = "Compounds in or not in OmniPath, by superclass", y = NULL) + theme_bw_metabo(width_mm = 89) +
    theme(legend.position = "bottom", legend.location = "plot", panel.grid.major.y = element_blank(), strip.placement = "outside",
          strip.background = element_blank(), strip.text.y.left = element_text(angle = 0, hjust = 1, face = "plain"),
          panel.spacing.y = unit(0.8, "mm"), plot.margin = margin(2, 5, 2, 2, "mm")) + guides(fill = guide_legend(ncol = 2))
composition_height <- 25 + 10 * n_sets
save_panel(composition_panel, "class-composition", rename(composition_data, dataset = title, superclass = class), 90, composition_height)

# ---- Kinds of knowledge --------------------------------------------------
#
# A compound can have several kinds, so the shares of a dataset do not add up
# to 100 %.

kind_labels <- c(gene_product = "Proteins and genes", biospecimen = "Biospecimens", disease = "Diseases", subcellular = "Cell compartments",
                 reaction = "Reactions", pathway = "Pathways", food = "Foods", species_metabolite = "Organisms", tissue = "Tissues",
                 cell_type = "Cell types", none = "None of these")
kind_colours <- c(gene_product = lead[["teal"]], biospecimen = lead[["amber"]], disease = lead[["magenta"]],
                  subcellular = lead[["sky"]], reaction = lead[["coral"]], pathway = lead[["green"]], food = lead[["lime"]],
                  species_metabolite = lead[["pink"]], tissue = palette_rwth()[["blue_marguerite"]],
                  cell_type = palette_rwth()[["scorpion"]], none = lead[["unknown"]])
kind_data <- read_derived("knowledge_by_kind") |>
    filter(dataset %in% names(datasets)) |>
    mutate(column = dataset_factor(dataset), part = factor(kind, names(kind_colours)),
           # below 1 % the column is as good as empty
           label = ifelse(share >= 0.01, round(100 * share), "")) |>
    arrange(column, part)
stopifnot(nrow(kind_data) == length(kind_labels) * length(datasets), !anyNA(kind_data$part))

# Columns: one group per dataset, in lines.
column_plot <- function(data, colours, labels, y_title, highest, per_line, legend_rows) {
    lines <- data |> distinct(column, total) |>
        mutate(line = (row_number() - 1) %/% per_line, axis = paste0(stringr::str_wrap(column, 90 / per_line), "\n", with_commas(total), " compounds"))
    data <- left_join(data, select(lines, column, line), by = "column")
    # empty places fill the last line, so that all columns are equally wide
    empty <- (-nrow(lines)) %% per_line
    if (empty > 0) {
        blanks <- strrep(" ", seq_len(empty))
        data <- mutate(data, column = factor(column, c(levels(column), blanks))) |>
            bind_rows(data.frame(column = factor(blanks, c(levels(data$column), blanks)), line = max(lines$line), share = 0, label = "",
                                 part = factor(levels(data$part)[1], levels(data$part))))
    }
    ggplot(data, aes(x = column, y = share, fill = part)) +
        geom_col(position = position_dodge(width = 0.92), width = 0.86) +
        geom_text(aes(label = label), position = position_dodge(width = 0.92), vjust = -0.35, size = text_mm) +
        facet_wrap(~line, ncol = 1, scales = "free_x") +
        scale_fill_manual(values = colours, labels = labels, name = NULL) +
        scale_x_discrete(labels = \(x) coalesce(setNames(lines$axis, lines$column)[x], ""), expand = expansion(add = 0.5)) +
        scale_y_continuous(labels = scales::percent, limits = c(0, highest), breaks = seq(0, 1, 0.25), expand = c(0, 0)) +
        labs(x = NULL, y = y_title) + guides(fill = guide_legend(nrow = legend_rows, byrow = TRUE)) +
        theme_bw_metabo(width_mm = 180) +
        theme(panel.grid.major.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "bottom",
              strip.text = element_blank(), strip.background = element_blank(), plot.margin = margin(2, 2, 2, 6, "mm"))
}
kind_source <- transmute(kind_data, dataset = column, kind = kind_labels[kind], compounds, total, share)
kinds_panel <- column_plot(kind_data, kind_colours, kind_labels, "Matched compounds with this knowledge", 0.95, 5, 2)
kinds_height <- 15 + 40 * ceiling(length(datasets) / 5)
save_panel(kinds_panel, "knowledge-kinds", kind_source, 180, kinds_height)

# ---- Types of protein links ----------------------------------------------

link_colours <- c("Enzyme regulators" = lead[["teal"]], "Transporters" = lead[["green"]], "Receptors and signalling" = lead[["magenta"]],
                  "Drug targets and assays" = lead[["amber"]], "Networks and other links" = lead[["sky"]])
protein_data <- read_derived("protein_link_types") |>
    mutate(link_type = sub("^Drug targets and binding assays$", "Drug targets and assays", link_type)) |>
    filter(dataset %in% names(matched_sets)) |>
    mutate(column = dataset_factor(dataset), part = factor(link_type, names(link_colours)),
           label = ifelse(share >= 0.01, round(100 * share), "")) |> arrange(column, part)
stopifnot(nrow(protein_data) == length(link_colours) * length(matched_sets), !anyNA(protein_data$part))
protein_source <- select(protein_data, dataset = column, link_type, compounds, total, share)
protein_panel <- column_plot(protein_data, link_colours, waiver(), "Matched compounds with this link", 0.8, n_sets, 1)
save_panel(protein_panel, "protein-links", protein_source, 180, 62)

# ---- Resources and entries per compound ----------------------------------

resource_levels <- c("1 resource", "2", "3-4", "5-9", "10 or more")
ordered_colours <- c(lead[["unknown"]], grDevices::colorRampPalette(c(lead[["sky"]], lead[["teal"]]))(4))
resource_data <- read_derived("resources_per_compound") |>
    filter(dataset %in% names(datasets)) |>
    mutate(row = dataset_factor(dataset), part = cut(resources, c(0, 1, 2, 4, 9, Inf), resource_levels)) |>
    summarise(compounds = sum(compounds), share = sum(share), .by = c(row, part, mean_resources)) |>
    mutate(note = sprintf("%.1f", mean_resources)) |> arrange(row, part)
resources_panel <- plot_share_bars(resource_data, setNames(ordered_colours, resource_levels), x_title = "Compounds by number of resources",
                                   note_title = "Mean", legend_rows = 2L) + theme(plot.margin = margin(6, 10, 2, 2, "mm"))
save_panel(resources_panel, "resources-per-compound", select(resource_data, dataset = row, resources = part, compounds, share, mean_resources), 82, 92)

entry_levels <- c("1 entry", "2", "3", "4", "5 or more")
entry_data <- read_derived("entries_per_compound") |>
    filter(dataset %in% names(datasets)) |>
    mutate(row = dataset_factor(dataset), part = factor(sub("^1$", "1 entry", entries), entry_levels)) |>
    mutate(note = scales::percent(1 - share[part == "1 entry"], 1), .by = dataset) |> arrange(row, part)
stopifnot(!anyNA(entry_data$part))
entries_panel <- plot_share_bars(entry_data, setNames(ordered_colours, entry_levels), x_title = "Compounds by number of entries",
                                 note_title = "2 or more", legend_rows = 2L) + theme(plot.margin = margin(6, 12, 2, 2, "mm"))
save_panel(entries_panel, "entries", select(entry_data, dataset = row, entries = part, compounds, share), 89, 75)

# ---- Composites ----------------------------------------------------------

wrap <- function(plot) patchwork::wrap_elements(full = plot)
tagged <- function(composite) {
    composite + patchwork::plot_annotation(tag_levels = "A") & theme(plot.tag = theme_bw_metabo(width_mm = 180)$plot.tag)
}
main <- patchwork::wrap_plots(
    A = wrap(classes_panel), B = wrap(resources_panel), C = wrap(kinds_panel), D = wrap(protein_panel),
    # columns of 2 mm
    design = c(patchwork::area(1, 1, 1, 49), patchwork::area(1, 50, 1, 90), patchwork::area(2, 1, 2, 90), patchwork::area(3, 1, 3, 90)),
    heights = c(94, kinds_height, 62)
)
main_pdf <- save_figure_panel(tagged(main), "dataset-knowledge-extended", figure_dir, 180, 94 + kinds_height + 62 + 6)
supplement <- patchwork::wrap_plots(wrap(composition_panel), wrap(entries_panel), ncol = 2)
supplement_pdf <- save_figure_panel(tagged(supplement), "dataset-knowledge-extended-supplement", figure_dir, 180, composition_height + 5)

# The captioned PDFs need xelatex and the LaTeX class "standalone" (shell.nix).
if (nzchar(Sys.which("kpsewhich")) && length(suppressWarnings(system2("kpsewhich", "standalone.cls", stdout = TRUE)))) {
    compose_caption("dataset-knowledge-extended-supplement", supplement_pdf, file.path(figure_dir, "caption-supplement.tex"), file.path(figure_dir, "out"), panel_count = 2L)
    compose_caption("dataset-knowledge-extended", main_pdf, file.path(figure_dir, "caption.tex"), file.path(figure_dir, "out"), panel_count = 4L)
} else {
    message("Captioned PDFs skipped: LaTeX class standalone not found")
}
inputs <- file.path(derived_dir, paste0(c("class_coverage", "knowledge_by_kind", "protein_link_types", "resources_per_compound", "entries_per_compound"), ".tsv"))
write_derived_provenance("dataset-knowledge-extended", figure_dir, inputs, file.path(derived_dir, "release_identity.json"))
