# figures/cancer-cell-lines/build.R
#
# Figure of the NRF2 cancer cell lines use case. Draws only: every number
# comes from data/derived/cancer-cell-lines-nrf2/ (analyses/cancer-cell-lines-nrf2/).
#
# Panels, each also saved on its own:
#   identifiers      identifiers per ion before (published) and after OmniPath Metabo (step 08)
#   volcano          NRF2 against comparison lines, per ion (step 10)
#   targets-to-ions  NFE2L2 targets that reach a changed ion through a reaction (steps 11, 12)
#   ora              pathway sets over-represented among changed ions (step 13)
#   knowledge-bars   prior knowledge on the changed ions: total and share per category (step 14)
#   knowledge        the same as a heatmap per kind (step 14); saved, not in the composite
#
# Style: docs/FIGURE_STYLE.md (lead palette, text at least 6 pt).
# Status: draft (2026-12-11); no provenance sidecar yet.

suppressPackageStartupMessages({
    library(metabo.figures)
    library(dplyr)
    library(tidyr)
    library(ggplot2)
})

derived_dir <- "data/derived/cancer-cell-lines-nrf2"
out_dir <- "figures/cancer-cell-lines/out"
source_dir <- "figures/cancer-cell-lines/source_data"
fs::dir_create(out_dir)
fs::dir_create(source_dir)

candidates <- readr::read_tsv(file.path(derived_dir, "08_ion_candidates.tsv"), show_col_types = FALSE)
results <- readr::read_tsv(file.path(derived_dir, "10_nrf2_results.tsv"), show_col_types = FALSE)
changed <- readr::read_tsv(file.path(derived_dir, "11_changed_ions.tsv"), show_col_types = FALSE)
links <- readr::read_tsv(file.path(derived_dir, "12_nrf2_ion_links.tsv"), show_col_types = FALSE)
ora <- readr::read_tsv(file.path(derived_dir, "13_metsigdb_ora.tsv"), show_col_types = FALSE)
knowledge <- readr::read_tsv(file.path(derived_dir, "14_ion_knowledge.tsv"), show_col_types = FALSE)

# Names in the source write primes as runs of quotes; one quote each.
first_name <- function(names) gsub('"+', "'", sub(";.*", "", names))

# Lead palette (docs/FIGURE_STYLE.md): first entries in order, grey for
# "none". Direction of change is the same in every panel.
lead <- palette_lead()
# Higher in NRF2 in the red (magenta), lower in the blue (teal), as in the
# first draft.
colour_up <- lead[["magenta"]]
colour_down <- lead[["teal"]]
colour_none <- lead[["unknown"]]

# Text drawn in the plot: 6 pt, the minimum of the style, in mm.
text_mm <- font_sizes()$body / .pt

# Output formats; SVG needs svglite (not available for every R build).
formats <- c("pdf", if (requireNamespace("svglite", quietly = TRUE)) "svg", "png")

# Saves a panel as PDF, SVG and PNG (preview) and its plotted values as CSV.
save_panel <- function(plot, name, data, width_mm, height_mm) {
    for (ext in formats) {
        ggsave(file.path(out_dir, paste0(name, ".", ext)), plot,
               width = width_mm, height = height_mm, units = "mm", dpi = 300, bg = "white")
    }
    readr::write_csv(data, file.path(source_dir, paste0(name, ".csv")))
}

# ---- Identifiers per ion -------------------------------------------------
#
# For each ion: does at least one candidate have the identifier? Published:
# HMDB and KEGG of Shorthouse et al.; from OmniPath Metabo: InChIKey, ChEBI,
# KEGG. Bars: the combinations (UpSet), most frequent first.

identifier_columns <- c(
    "HMDB (published)" = "hmdb",
    "KEGG (published)" = "kegg_published",
    "InChIKey (OmniPath)" = "inchikey",
    "ChEBI (OmniPath)" = "chebi",
    "KEGG (OmniPath)" = "kegg"
)

ion_identifiers <- candidates %>%
    group_by(ionIdx) %>%
    summarise(across(all_of(unname(identifier_columns)), ~ any(!is.na(.x)))) %>%
    rename(!!!setNames(identifier_columns, names(identifier_columns)))

combinations <- ion_identifiers %>%
    count(across(all_of(names(identifier_columns))), name = "ions") %>%
    arrange(desc(ions)) %>%
    mutate(combination = factor(row_number()))

combination_dots <- combinations %>%
    pivot_longer(all_of(names(identifier_columns)), names_to = "identifier", values_to = "present") %>%
    mutate(identifier = factor(identifier, levels = rev(names(identifier_columns))),
           source = if_else(grepl("published", identifier), "published", "OmniPath Metabo"))

identifier_bars <- ggplot(combinations, aes(x = combination, y = ions)) +
    geom_col(fill = colour_none, width = 0.7) +
    geom_text(aes(label = ions), vjust = -0.3, size = text_mm) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(x = NULL, y = "Ions") +
    theme_bw_metabo(width_mm = 89) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          panel.grid.major.x = element_blank())

identifier_matrix <- ggplot(combination_dots, aes(x = combination, y = identifier)) +
    geom_line(data = filter(combination_dots, present), aes(group = combination), colour = "grey40") +
    geom_point(aes(colour = if_else(present, source, "absent")), size = 2) +
    scale_colour_manual(values = c(published = lead[["teal"]], `OmniPath Metabo` = lead[["magenta"]],
                                   absent = colour_none),
                        breaks = c("published", "OmniPath Metabo", "absent"),
                        labels = c("published (Shorthouse et al.)", "added by OmniPath Metabo", "absent"),
                        name = NULL) +
    labs(x = NULL, y = NULL) +
    theme_bw_metabo(width_mm = 89) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          panel.grid = element_blank(), legend.position = "bottom") +
    guides(colour = guide_legend(nrow = 2))

identifiers_panel <- patchwork::wrap_plots(identifier_bars, identifier_matrix, ncol = 1, heights = c(2, 1.5))
save_panel(identifiers_panel, "identifiers",
           select(combinations, ions, all_of(names(identifier_columns))),
           width_mm = 89, height_mm = 75)

# ---- Volcano -------------------------------------------------------------
#
# log2 fold change against -log10 adjusted p-value; changed ions (step 11)
# in colour. Labelled: changed ions that a CollecTRI target of NFE2L2
# reaches (step 12), and the four changed ions with the largest absolute
# fold change. (Six ions share the lowest adjusted p-value, so ranking by
# p-value would label a crowded corner.)

collectri_ions <- unique(links$ionIdx[links$changed & links$collectri])
strongest <- changed %>%
    filter(rank(-abs(logFC), ties.method = "first") <= 4) %>%
    pull(ionIdx)

volcano_data <- results %>%
    mutate(
        changed = ionIdx %in% changed$ionIdx,
        direction = case_when(!changed ~ "not changed", logFC > 0 ~ "higher in NRF2", TRUE ~ "lower in NRF2"),
        label = if_else(ionIdx %in% c(collectri_ions, strongest),
                        paste0(first_name(names), if_else(candidates > 1, "*", "")), NA_character_)
    )

volcano_panel <- ggplot(volcano_data, aes(x = logFC, y = -log10(adj.P.Val), colour = direction)) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.3, colour = "grey50") +
    geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey50") +
    geom_point(data = filter(volcano_data, !changed), size = 0.7, alpha = 0.6) +
    geom_point(data = filter(volcano_data, changed), size = 1.4) +
    ggrepel::geom_text_repel(aes(label = label), size = text_mm, max.overlaps = Inf, min.segment.length = 0,
                             segment.size = 0.2, box.padding = 0.4, point.padding = 0.2, na.rm = TRUE, show.legend = FALSE) +
    scale_colour_manual(values = c(`not changed` = colour_none, `higher in NRF2` = colour_up,
                                   `lower in NRF2` = colour_down), name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.1))) +
    labs(x = "log2 fold change (NRF2 / comparison)", y = "-log10 adjusted p-value") +
    theme_bw_metabo(width_mm = 89) +
    # top margin: room for the panel tag of the composite
    theme(legend.position = "bottom", plot.margin = margin(5, 2, 2, 2, "mm"))

save_panel(volcano_panel, "volcano",
           select(volcano_data, ionIdx, name = label, logFC, adj.P.Val, direction),
           width_mm = 89, height_mm = 80)

# ---- NFE2L2 targets to changed ions --------------------------------------

changed_links <- links %>%
    filter(changed) %>%
    distinct(enzyme, collectri, ionIdx)

ion_nodes <- changed %>%
    filter(ionIdx %in% changed_links$ionIdx) %>%
    left_join(links %>% filter(changed) %>% group_by(ionIdx) %>%
                  summarise(excluded = any(!is.na(exclusion_class))), by = "ionIdx") %>%
    arrange(desc(logFC)) %>%
    mutate(
        y = rev(seq(0, 1, length.out = n())),
        label = paste0(first_name(names), if_else(candidates > 1, "*", ""))
    )

link_pairs <- changed_links %>%
    left_join(select(ion_nodes, ionIdx, y_ion = y), by = "ionIdx")

target_nodes <- link_pairs %>%
    group_by(enzyme, collectri) %>%
    summarise(order = mean(y_ion), .groups = "drop") %>%
    arrange(desc(order), enzyme) %>%
    mutate(y = rev(seq(0, 1, length.out = n())),
           collection = if_else(collectri, "CollecTRI", "CollecTRI2 only"))

link_pairs <- link_pairs %>%
    left_join(select(target_nodes, enzyme, y_target = y, collection), by = "enzyme")

# CollecTRI or CollecTRI2-only is shown by line type and label weight, so
# that colour keeps one meaning (direction of change) in the whole figure.
ion_nodes <- ion_nodes %>%
    mutate(direction = if_else(logFC > 0, "higher in NRF2", "lower in NRF2"))

targets_panel <- ggplot() +
    geom_segment(data = link_pairs, aes(x = 0, xend = 1, y = y_target, yend = y_ion, linetype = collection),
                 colour = "grey40", alpha = 0.5, linewidth = 0.3) +
    geom_text(data = target_nodes,
              aes(x = -0.03, y = y, label = enzyme, fontface = if_else(collectri, "bold", "plain")),
              hjust = 1, size = text_mm) +
    geom_point(data = ion_nodes, aes(x = 1, y = y, fill = direction, shape = excluded), size = 2.6, stroke = 0.3) +
    geom_text(data = ion_nodes, aes(x = 1.06, y = y, label = label), hjust = 0, size = text_mm) +
    annotate("text", x = c(-0.12, 1.25), y = 1.04, label = c("NFE2L2 targets", "Changed ions"),
             size = text_mm, fontface = "bold") +
    scale_linetype_manual(values = c(CollecTRI = "solid", `CollecTRI2 only` = "22"),
                          labels = c("CollecTRI (bold)", "CollecTRI2 only"), name = "Target in") +
    scale_fill_manual(values = c(`higher in NRF2` = colour_up, `lower in NRF2` = colour_down), name = NULL) +
    scale_shape_manual(values = c(`FALSE` = 21, `TRUE` = 22), labels = c("no", "yes"),
                       name = "Exclusion list") +
    guides(fill = guide_legend(override.aes = list(shape = 21))) +
    coord_cartesian(xlim = c(-0.45, 1.9), ylim = c(-0.01, 1.06), clip = "off") +
    theme_void(base_size = font_sizes()$body) +
    theme(legend.position = "bottom", legend.box = "vertical",
          legend.key.size = unit(3, "mm"),
          legend.text = element_text(size = font_sizes()$legend),
          legend.title = element_text(size = font_sizes()$legend, face = "bold"))

save_panel(targets_panel, "targets-to-ions",
           link_pairs %>%
               left_join(select(ion_nodes, ionIdx, ion_label = label, logFC, excluded), by = "ionIdx") %>%
               select(target = enzyme, collection, ionIdx, ion_label, logFC, excluded),
           width_mm = 89, height_mm = 165)

# ---- Over-represented pathway sets --------------------------------------
#
# Pathway sets (KEGG, Reactome, WikiPathways) with FDR < 0.05 in their
# resource, and the NRF2 and glutathione sets of the analysis config (step 12)
# also when they do not pass. ClassyFire chemical classes and MACdb are left
# out here (step 13 shows them).

ora_data <- ora %>%
    filter(resource %in% c("KEGG", "Reactome", "WikiPathways"), fdr < 0.05 | nrf2_set) %>%
    mutate(passes = if_else(fdr < 0.05, "yes", "no"),
           set_type = if_else(nrf2_set, "glutathione / NRF2 set", "other"),
           label = stringr::str_wrap(set_label, 48),
           label = reorder(label, -fdr))

ora_panel <- ggplot(ora_data, aes(x = -log10(fdr), y = label)) +
    geom_vline(xintercept = -log10(0.05), linetype = "dashed", linewidth = 0.3, colour = "grey50") +
    geom_segment(aes(x = 0, xend = -log10(fdr), yend = label), colour = "grey60", linewidth = 0.3) +
    geom_point(aes(size = changed_ions, fill = passes, shape = set_type), stroke = 0.3) +
    facet_grid(resource ~ ., scales = "free_y", space = "free_y") +
    scale_fill_manual(values = c(yes = lead[["teal"]], no = colour_none), name = "FDR < 0.05") +
    scale_shape_manual(values = c(`glutathione / NRF2 set` = 24, other = 21), name = NULL) +
    scale_size_area(max_size = 3, breaks = c(2, 3, 4, 5), name = "Changed ions") +
    guides(fill = guide_legend(override.aes = list(shape = 21, size = 2)),
           shape = guide_legend(override.aes = list(size = 2))) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.08))) +
    labs(x = "-log10 FDR (within resource)", y = NULL) +
    theme_bw_metabo(width_mm = 89) +
    theme(legend.position = "bottom", legend.box = "vertical", panel.grid.major.y = element_blank(),
          strip.text.y = element_text(angle = 0, hjust = 0))

save_panel(ora_panel, "ora",
           ora_data %>% transmute(resource, set, set_label, ions, changed_ions, fdr, nrf2_set),
           width_mm = 89, height_mm = 75)

# ---- Prior knowledge on the changed ions ---------------------------------
#
# Relations of each changed ion in the release by kind of partner (step 14);
# NRF2-linked ions (reached by a CollecTRI target, step 12) on top.

kind_levels <- c("Proteins", "Reactions", "Pathways", "Diseases", "Locations",
                 "Chemical classes", "Chemicals", "Foods", "Literature figures", "Other")

knowledge_data <- knowledge %>%
    left_join(select(changed, ionIdx, candidates), by = "ionIdx") %>%
    mutate(name = gsub('"+', "'", name),
           group = factor(if_else(nrf2_linked, "NRF2-linked", "other changed"),
                          levels = c("NRF2-linked", "other changed")),
           kind = factor(kind, levels = kind_levels)) %>%
    group_by(ionIdx) %>%
    mutate(total = sum(relations)) %>%
    ungroup() %>%
    mutate(name = reorder(name, total))

knowledge_panel <- ggplot(filter(knowledge_data, relations > 0), aes(x = kind, y = name, fill = relations)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    facet_grid(group ~ ., scales = "free_y", space = "free_y") +
    scale_fill_gradient(low = lead[["sky"]], high = lead[["teal"]], trans = "log10",
                        breaks = c(1, 10, 100, 1000), name = "Relations") +
    guides(fill = guide_colourbar(barwidth = unit(30, "mm"), barheight = unit(2.4, "mm"))) +
    labs(x = NULL, y = NULL) +
    theme_bw_metabo(width_mm = 89) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank(),
          legend.position = "bottom", strip.text.y = element_text(angle = 0, hjust = 0))

save_panel(knowledge_panel, "knowledge",
           knowledge_data %>% transmute(ionIdx, name = as.character(name), nrf2_linked, kind, relations, resources),
           width_mm = 89, height_mm = 95)

# ---- Prior knowledge as bars ---------------------------------------------
#
# Per changed ion: all relations (log scale) and their share per category
# (step 14 merges the ten kinds into seven categories). Lead palette in
# order, grey for "Other"; there is no direction of change in this panel.

category_levels <- c("Proteins", "Reactions and pathways", "Diseases", "Chemistry", "Foods",
                     "Literature figures", "Other")
category_colours <- setNames(
    c(lead[["teal"]], lead[["magenta"]], lead[["amber"]], lead[["lime"]], lead[["coral"]],
      lead[["green"]], colour_none),
    category_levels
)

category_data <- knowledge_data %>%
    group_by(ionIdx, name, group, category) %>%
    summarise(relations = sum(relations), .groups = "drop") %>%
    mutate(category = factor(category, levels = category_levels))

total_data <- category_data %>%
    group_by(ionIdx, name, group) %>%
    summarise(relations = sum(relations), .groups = "drop")

bars_theme <- theme_bw_metabo(width_mm = 89) +
    theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank())

knowledge_totals <- ggplot(total_data, aes(x = relations, y = name)) +
    geom_col(fill = colour_none, width = 0.7) +
    facet_grid(group ~ ., scales = "free_y", space = "free_y") +
    scale_x_log10(breaks = c(1, 100, 10000), labels = c("1", "100", "10,000"),
                  expand = expansion(mult = c(0, 0.05))) +
    labs(x = "Relations", y = NULL) +
    bars_theme +
    theme(strip.text.y = element_blank(), strip.background = element_blank(),
          plot.margin = margin(2, 4, 2, 2, "mm"))

knowledge_shares <- ggplot(category_data, aes(x = relations, y = name, fill = category)) +
    geom_col(position = "fill", width = 0.7) +
    facet_grid(group ~ ., scales = "free_y", space = "free_y") +
    scale_fill_manual(values = category_colours, name = NULL) +
    scale_x_continuous(labels = scales::percent, breaks = c(0, 0.5, 1), expand = c(0, 0)) +
    labs(x = "Share of relations", y = NULL) +
    bars_theme +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), legend.position = "bottom") +
    guides(fill = guide_legend(nrow = 3))

knowledge_bars_panel <- patchwork::wrap_plots(knowledge_totals, knowledge_shares, widths = c(1, 1.3)) +
    patchwork::plot_layout(guides = "collect") &
    theme(legend.position = "bottom")

save_panel(knowledge_bars_panel, "knowledge-bars",
           category_data %>%
               left_join(rename(total_data, total = relations), by = c("ionIdx", "name", "group")) %>%
               transmute(ionIdx, name = as.character(name), group, category, relations,
                         share = relations / total, total),
           width_mm = 100, height_mm = 105)

# ---- Composite -----------------------------------------------------------
#
# Top row: identifiers, volcano. Below: targets to ions (left, two rows
# high), over-represented sets over prior knowledge (right).

top_row <- patchwork::wrap_elements(full = identifiers_panel) | patchwork::wrap_elements(full = volcano_panel)
right_column <- patchwork::wrap_elements(full = ora_panel) / patchwork::wrap_elements(full = knowledge_bars_panel) +
    patchwork::plot_layout(heights = c(70, 100))
bottom_rows <- (patchwork::wrap_elements(full = targets_panel) | right_column) +
    patchwork::plot_layout(widths = c(80, 100))

composite <- (top_row / bottom_rows) +
    patchwork::plot_layout(heights = c(75, 170)) +
    patchwork::plot_annotation(tag_levels = "A") &
    # panel tags as the style defines them (bold capitals)
    theme(plot.tag = theme_bw_metabo(width_mm = 180)$plot.tag)

for (ext in formats) {
    ggsave(file.path(out_dir, paste0("cancer-cell-lines.", ext)), composite,
           width = 180, height = 245, units = "mm", dpi = 300, bg = "white")
}
