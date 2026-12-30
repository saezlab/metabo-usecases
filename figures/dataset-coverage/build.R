# figures/dataset-coverage/build.R
#
# What of eight published datasets does OmniPath Metabo hold? Draws only:
# every number comes from data/derived/bio-benchmark/ (analyses/bio-benchmark/).
#
# Panels of the full version, each also saved on its own; the main version has
# coverage, studies and overlap:
#   coverage     coverage per dataset, by level of the match (step 05)
#   origin       coverage by the organisms that a dataset names (step 09)
#   studies      every study: names found, not found, without structure (step 09)
#   species      the spread over all LOTUS species (step 09)
#   overlap      UpSet plot: compounds shared by the datasets, and their coverage (step 07)
# Saved on their own only, as candidates for the supplement:
#   terms        lollipops: phyla, species and samples on one axis (step 09)
#   usable-names
#
# Style: docs/FIGURE_STYLE.md. What is named or shown: selection.yaml.

suppressPackageStartupMessages({
    library(metabo.figures)
    library(dplyr)
    library(tidyr)
    library(ggplot2)
})

figure_dir <- "figures/dataset-coverage"
derived_dir <- "data/derived/bio-benchmark"
read_derived <- function(name) {
    readr::read_tsv(file.path(derived_dir, paste0(name, ".tsv")), show_col_types = FALSE)
}
save_panel <- function(plot, name, data, width_mm, height_mm) {
    save_figure_panel(plot, name, figure_dir, width_mm, height_mm, data)
}

selection <- yaml::read_yaml(file.path(figure_dir, "selection.yaml"))
datasets <- benchmark_datasets()
lead <- palette_lead()
text_mm <- font_sizes()$body / .pt
with_commas <- scales::label_comma()
dataset_factor <- function(id) factor(datasets[id], levels = datasets)

# ---- Coverage per dataset ------------------------------------------------
#
# Unit: first InChIKey block. Matches of the skeleton only are split by the
# reason, because in MassBank Human it is the dataset, which gives no
# stereochemistry.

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
stopifnot(!anyNA(coverage_data$part))

coverage_panel <- plot_share_bars(
    coverage_data, match_colours, x_title = "Compounds of the dataset",
    note_title = "In OmniPath", legend_rows = 5L
)
save_panel(coverage_panel, "coverage",
           coverage_data |> arrange(row, part) |>
               select(dataset = row, match = part, compounds, total, share, share_in_omnipath = in_op),
           width_mm = 88, height_mm = 70)

# ---- Coverage by origin --------------------------------------------------
#
# Only the organisms that the dataset itself names; nothing is looked up
# elsewhere. MassBank Human and the Blood Exposome are human by design. A LOTUS
# compound counts in every group that it is reported from.

terms <- read_derived("coverage_by_term")
origin_levels <- c("Human", "Other animals", "Plants and algae", "Fungi", "Bacteria", "Other or unspecified", "Not given")
found_colours <- c("In OmniPath Metabo" = lead[["teal"]], "Not in OmniPath Metabo" = lead[["unknown"]])
origin_data <- read_derived("coverage_by_origin") |>
    filter(dataset != "gnpssynthesis") |>
    mutate(origin = factor(origin, origin_levels, sub("Not given", "Organism not given\nin the dataset", origin_levels)),
           row = droplevels(dataset_factor(dataset)), share_missing = 1 - share_in_op,
           note = paste0(scales::percent(share_in_op, 1), " of ", with_commas(compounds)))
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
    labs(x = "Compounds that the dataset reports from the organisms", y = NULL) +
    theme_bw_metabo(width_mm = 89) +
    theme(legend.position = "bottom", legend.location = "plot", panel.grid.major.y = element_blank(),
          strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1),
          strip.background = element_blank(), panel.spacing.y = unit(1, "mm"), plot.margin = margin(3, 17, 2, 2, "mm"))
save_panel(origin_panel, "origin",
           select(origin_data, origin, dataset = row, compounds, in_omnipath = in_op, share_in_omnipath = share_in_op) |>
               mutate(origin = sub("\n", " ", origin)) |> arrange(origin, dataset),
           width_mm = 92, height_mm = 75)

# ---- Coverage per study --------------------------------------------------
#
# One thin column per study, sorted by the share found: every study of
# Metabolomics Workbench with enough named compounds, and every dataset of
# MassBank Human. Many Workbench names have no structure.

study_groups <- c("human" = "Workbench:\nhuman", "mouse" = "Workbench:\nmouse", "other" = "Workbench:\nother",
                  "massbank" = "MassBank\nHuman")
study_colours <- c("Found in OmniPath Metabo" = lead[["teal"]], "Structure known, not in OmniPath Metabo" = lead[["amber"]],
                   "Name only, no structure to match" = lead[["unknown"]])
study_data <- read_derived("coverage_by_study") |>
    filter(dataset %in% c("workbench", "massbankhuman")) |>
    mutate(group = case_when(dataset == "massbankhuman" ~ "massbank", organism == "Homo sapiens" ~ "human",
                             organism == "Mus musculus" ~ "mouse", TRUE ~ "other"),
           items = ifelse(is.na(names), compounds, names),
           found = ifelse(is.na(names), in_op, names_in_op),
           not_found = ifelse(is.na(names), compounds - in_op, names_with_structure - names_in_op),
           no_structure = items - found - not_found) |>
    filter(items >= selection$smallest) |>
    arrange(match(group, names(study_groups)), desc(found / items), desc((found + not_found) / items), study) |>
    mutate(position = row_number(), title = sprintf("%s\n%s studies", study_groups[group], with_commas(n())), .by = group) |>
    mutate(title = factor(title, unique(title)))
study_parts <- study_data |>
    pivot_longer(c(found, not_found, no_structure), names_to = "part", values_to = "n") |>
    mutate(share = n / items, part = factor(names(study_colours)[match(part, c("found", "not_found", "no_structure"))], names(study_colours)))
study_medians <- summarise(study_data, share = median(found / items), middle = (max(position) + 1) / 2, .by = title)
# One stepped area per part instead of thousands of columns, which show
# hairlines between them in a PDF: every study has a left and a right edge.
study_steps <- study_parts |>
    arrange(title, position, part) |>
    mutate(top = cumsum(share), bottom = top - share, .by = c(title, position)) |>
    tidyr::expand_grid(edge = c(-0.5, 0.5)) |>
    arrange(title, part, position, edge)
studies_panel <- ggplot(study_steps, aes(x = position + edge)) +
    geom_ribbon(aes(ymin = bottom, ymax = top, fill = part)) +
    geom_label(data = study_medians, aes(x = middle, y = 0.12, label = paste0("median\n", scales::percent(share, 1))),
               size = text_mm, lineheight = 0.9, linewidth = 0, label.padding = unit(0.8, "mm")) +
    facet_wrap(~title, scales = "free_x", nrow = 1) +
    scale_fill_manual(values = study_colours, name = NULL) +
    scale_x_continuous(expand = c(0, 0)) + scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
    labs(x = "One column per study, sorted by the share found", y = "Named compounds of the study") +
    guides(fill = guide_legend(nrow = 3)) +
    theme_bw_metabo(width_mm = 89) +
    theme(legend.position = "bottom", legend.location = "plot", axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          panel.grid.major = element_blank(), strip.text = element_text(face = "plain"))
save_panel(studies_panel, "studies",
           select(study_data, source, study, organism, position, items, found, structure_not_found = not_found, no_structure),
           width_mm = 95, height_mm = 80)

# ---- Coverage per species -------------------------------------------------
#
# One point per species with at least 20 compounds. The diamond is the share
# of all compounds of the group (kingdom or domain), each counted once: it is
# below the box where many compounds are known from few species. Species
# outside the four groups (brown algae, protists) are left out.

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
           width_mm = 92, height_mm = 85)

# ---- Overlap of the datasets ---------------------------------------------
#
# UpSet plot: every compound counts once, in the column of all datasets that
# have it. The bars are split by OmniPath Metabo, which is up to a thousand
# times larger than a dataset and would hide the others as a set of its own.

overlap_data <- read_derived("dataset_overlap") |>
    slice_max(compounds, n = selection$combinations, with_ties = FALSE) |>
    mutate(position = row_number())
overlap_bars <- overlap_data |>
    mutate(missing = compounds - in_op) |>
    pivot_longer(c(in_op, missing), names_to = "part", values_to = "n") |>
    mutate(part = factor(ifelse(part == "in_op", names(found_colours)[1], names(found_colours)[2]), names(found_colours)))
overlap_top <- ggplot(overlap_bars, aes(x = position, y = n)) +
    geom_col(aes(fill = part), position = position_stack(reverse = TRUE), width = 0.7) +
    geom_text(data = overlap_data, aes(y = compounds, label = with_commas(compounds)), vjust = -0.4, size = text_mm) +
    scale_fill_manual(values = found_colours, name = NULL) +
    scale_x_continuous(limits = c(0.5, nrow(overlap_data) + 0.5), expand = c(0, 0)) +
    scale_y_continuous(labels = with_commas, expand = expansion(c(0, 0.1))) +
    labs(x = NULL, y = "Compounds in exactly\nthese datasets") + theme_bw_metabo(width_mm = 180) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.grid.major.x = element_blank(),
          legend.position = "inside", legend.position.inside = c(0.85, 0.8))
overlap_share <- ggplot(overlap_data, aes(x = position, y = 1, fill = share_in_op)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(aes(label = scales::percent(share_in_op, 1), colour = share_in_op > 0.6), size = text_mm) +
    scale_fill_gradient(low = "white", high = lead[["teal"]], limits = c(0, 1), guide = "none") +
    scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "white"), guide = "none") +
    scale_x_continuous(limits = c(0.5, nrow(overlap_data) + 0.5), expand = c(0, 0)) +
    scale_y_continuous(breaks = 1, labels = "In OmniPath Metabo", expand = c(0, 0)) +
    labs(x = NULL, y = NULL) + theme_bw_metabo(width_mm = 180) +
    theme(axis.text.x = element_blank(), axis.ticks = element_blank(), panel.grid.major = element_blank())
overlap_sets <- datasets[c("massbankhuman", "bloodexposome", "massspecgym", "lotus", "msnlib")]
# Row labels with the size of each dataset.
overlap_sizes <- coverage_data |> distinct(dataset, total)
overlap_labels <- setNames(sprintf("%s (%s)", overlap_sets, with_commas(overlap_sizes$total[match(names(overlap_sets), overlap_sizes$dataset)])),
                           names(overlap_sets))
overlap_panel <- patchwork::wrap_plots(overlap_top, overlap_share, plot_set_matrix(overlap_data$datasets, overlap_labels),
                                       ncol = 1, heights = c(1, 0.16, 0.62))
save_panel(overlap_panel, "overlap",
           transmute(overlap_data, datasets = vapply(strsplit(datasets, "+", fixed = TRUE), \(x) toString(overlap_sets[x]), ""),
                     compounds, in_omnipath = in_op, share_in_omnipath = share_in_op), 180, 70)

# ---- Supplement: lollipops on one axis -----------------------------------

all_groups <- c("Bacteria" = lead[["teal"]], "Fungi" = lead[["amber"]], "Plants and algae" = lead[["green"]],
                "Animals" = lead[["coral"]], "Archaea" = lead[["magenta"]], "Other organisms" = lead[["unknown"]],
                "Human samples" = lead[["pink"]])
blocks <- c("Phylum\n(LOTUS)", "Largest species\n(LOTUS)", "Sample type\n(MassBank\nHuman)", "Evidence\n(Blood\nExposome)")
lollipop_data <- terms |>
    mutate(block = case_when(dataset == "lotus" & field == "phylum" ~ blocks[1], dataset == "lotus" & field == "species" ~ blocks[2],
                             dataset == "massbankhuman" & field == "sample_type" ~ blocks[3],
                             dataset == "bloodexposome" & field == "evidence" ~ blocks[4]),
           block = factor(block, blocks)) |>
    filter(!is.na(block)) |>
    slice_max(compounds, n = selection$lollipops, by = block, with_ties = FALSE) |>
    mutate(group = factor(coalesce(sub("^Other$", "Other organisms", group), "Human samples"), names(all_groups)),
           name = ifelse(dataset == "lotus", term, stringr::str_to_sentence(sub("^PMC", "Published", term))),
           row = reorder(paste(name, block, sep = "___"), share_in_op)) |>
    arrange(block, desc(share_in_op))
lollipop_panel <- ggplot(lollipop_data, aes(x = share_in_op, y = row)) +
    geom_segment(aes(x = 0, xend = share_in_op, yend = row), colour = lead[["unknown"]], linewidth = 0.3) +
    geom_point(aes(colour = group), size = 1.4) +
    geom_text(aes(x = 1.03, label = with_commas(compounds)), hjust = 0, size = text_mm) +
    facet_grid(block ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_y_discrete(labels = \(x) sub("___.*", "", x)) +
    scale_x_continuous(labels = scales::percent, breaks = seq(0, 1, 0.25), limits = c(0, 1.2), expand = c(0, 0)) +
    scale_colour_manual(values = all_groups, name = NULL) + guides(colour = guide_legend(nrow = 3)) +
    labs(x = "Compounds in OmniPath Metabo (right: number of compounds)", y = NULL) + theme_bw_metabo(width_mm = 89) +
    theme(legend.position = "bottom", legend.location = "plot", panel.grid.major.y = element_blank(),
          strip.placement = "outside", strip.text.y.left = element_text(angle = 0))
save_panel(lollipop_panel, "terms", select(lollipop_data, block, name, group, compounds, in_omnipath = in_op, share_in_omnipath = share_in_op) |>
               mutate(block = gsub("\n", " ", block)), 110, 225)

# ---- Supplement: usable names of the names sets --------------------------

motrpac_tissues <- c(KIDNEY = "Kidney", LIVER = "Liver", LUNG = "Lung", HEART = "Heart", BAT = "Brown adipose tissue",
                     `WAT-SC` = "White adipose tissue", HIPPOC = "Hippocampus", PLASMA = "Plasma",
                     `SKM-GN` = "Gastrocnemius muscle", COLON = "Colon", OVARY = "Ovary", SPLEEN = "Spleen",
                     SMLINT = "Small intestine", ADRNL = "Adrenal gland", TESTES = "Testes", HYPOTH = "Hypothalamus",
                     VENACV = "Vena cava", CORTEX = "Cortex", `SKM-VL` = "Vastus lateralis muscle")
usable_data <- read_derived("coverage_usable_names") |>
    mutate(term = ifelse(dataset == "motrpac" & field == "tissue", motrpac_tissues[term], term)) |>
    mutate(panel = case_when(dataset == "motrpac" & field == "tissue" ~ "MoTrPAC: tissue",
                             dataset == "workbench" & field == "organism" ~ "Workbench: organism",
                             dataset == "workbench" & field == "source" ~ "Workbench: sample")) |>
    filter(!is.na(panel)) |>
    # a tissue code without a name must not pass unseen
    (\(d) { stopifnot(!anyNA(d$term)); d })() |>
    slice_max(names, n = 20, by = panel, with_ties = FALSE) |>
    mutate(row = reorder(paste(term, panel, sep = "___"), share_in_op)) |> arrange(panel, desc(share_in_op))
usable_panel <- ggplot(usable_data, aes(x = share_in_op, y = row)) +
    geom_col(fill = lead[["magenta"]], width = 0.65) +
    geom_text(aes(label = with_commas(names)), hjust = -0.15, size = text_mm) +
    facet_wrap(~panel, scales = "free_y") + scale_y_discrete(labels = function(x) stringr::str_trunc(sub("___.*", "", x), 28)) +
    scale_x_continuous(labels = scales::percent, limits = c(0, 1.2), breaks = c(0, 0.5, 1), expand = c(0, 0)) +
    labs(x = "Names that lead to a structure in OmniPath Metabo (number: names)", y = NULL) +
    theme_bw_metabo(width_mm = 180) + theme(panel.grid.major.y = element_blank())
save_panel(usable_panel, "usable-names", select(usable_data, panel, term, names, in_omnipath = in_op, share = share_in_op), 180, 80)

# ---- Composite -----------------------------------------------------------

# ---- Composites ----------------------------------------------------------
#
# The main version has few panels; the full version keeps all that were
# considered for it. Their captions are caption.tex and caption-full.tex.

tagged <- function(composite) {
    composite + patchwork::plot_annotation(tag_levels = "A") &
        theme(plot.tag = theme_bw_metabo(width_mm = 180)$plot.tag)
}
wrap <- function(plot) patchwork::wrap_elements(full = plot)

main <- ((wrap(coverage_panel) | wrap(studies_panel)) + patchwork::plot_layout(widths = c(90, 90))) / wrap(overlap_panel) +
    patchwork::plot_layout(heights = c(82, 70))
main_pdf <- save_figure_panel(tagged(main), "dataset-coverage", figure_dir, 180, 152)

panels <- lapply(list(coverage_panel, origin_panel, studies_panel, species_panel, overlap_panel),
                 wrap)
full <- ((panels[[1]] | panels[[2]]) + patchwork::plot_layout(widths = c(88, 92))) /
    ((panels[[3]] | panels[[4]]) + patchwork::plot_layout(widths = c(90, 90))) / panels[[5]] +
    patchwork::plot_layout(heights = c(76, 84, 68))
full_pdf <- save_figure_panel(tagged(full), "dataset-coverage-full", figure_dir, 180, 228)

# The captioned PDFs need xelatex and the LaTeX class "standalone" (shell.nix).
if (nzchar(Sys.which("kpsewhich")) && length(suppressWarnings(system2("kpsewhich", "standalone.cls", stdout = TRUE)))) {
    compose_caption("dataset-coverage-full", full_pdf, file.path(figure_dir, "caption-full.tex"), file.path(figure_dir, "out"), panel_count = 5L)
    compose_caption("dataset-coverage", main_pdf, file.path(figure_dir, "caption.tex"), file.path(figure_dir, "out"), panel_count = 3L)
} else {
    message("Captioned PDFs skipped: LaTeX class standalone not found")
}
inputs <- file.path(derived_dir, c("match_levels.tsv", "coverage_by_term.tsv", "coverage_by_origin.tsv", "coverage_by_study.tsv",
                                   "dataset_overlap.tsv", "coverage_usable_names.tsv"))
write_derived_provenance("dataset-coverage", figure_dir, inputs, file.path(derived_dir, "release_identity.json"))
