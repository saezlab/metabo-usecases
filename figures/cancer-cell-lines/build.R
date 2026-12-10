# figures/cancer-cell-lines/build.R
#
# Figure of the NRF2 cancer cell lines use case. Draws only: every number
# comes from data/derived/cancer-cell-lines-nrf2/ (analyses/cancer-cell-lines-nrf2/).
#
# Panels, each also saved on its own:
#   identifiers      identifiers per ion before (published) and after OmniPath Metabo (step 08)
#   volcano          NRF2 against comparison lines, per ion (step 10)
#   targets-to-ions  NFE2L2 targets that reach a changed ion through a reaction (steps 11, 12)
#
# Status: draft (2026-12-10); no provenance sidecar or caption yet.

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

# Names in the source write primes as runs of quotes; one quote each.
first_name <- function(names) gsub('"+', "'", sub(";.*", "", names))

colour_up <- "#B2182B"
colour_down <- "#2166AC"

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
    geom_col(fill = "grey30", width = 0.7) +
    geom_text(aes(label = ions), vjust = -0.3, size = 2.3) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(x = NULL, y = "Ions") +
    theme_bw_metabo(width_mm = 89) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          panel.grid.major.x = element_blank())

identifier_matrix <- ggplot(combination_dots, aes(x = combination, y = identifier)) +
    geom_line(data = filter(combination_dots, present), aes(group = combination), colour = "grey30") +
    geom_point(aes(colour = if_else(present, source, "absent")), size = 2) +
    scale_colour_manual(values = c(published = "grey30", `OmniPath Metabo` = colour_up, absent = "grey88"),
                        breaks = c("published", "OmniPath Metabo", "absent"),
                        labels = c("published (Shorthouse et al.)", "added by OmniPath Metabo", "absent"),
                        name = NULL) +
    labs(x = NULL, y = NULL) +
    theme_bw_metabo(width_mm = 89) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          panel.grid = element_blank(), legend.position = "bottom")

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
    ggrepel::geom_text_repel(aes(label = label), size = 2.1, max.overlaps = Inf, min.segment.length = 0,
                             segment.size = 0.2, box.padding = 0.25, na.rm = TRUE, show.legend = FALSE) +
    scale_colour_manual(values = c(`not changed` = "grey70", `higher in NRF2` = colour_up,
                                   `lower in NRF2` = colour_down), name = NULL) +
    labs(x = "log2 fold change (NRF2 / comparison)", y = "-log10 adjusted p-value") +
    theme_bw_metabo(width_mm = 89) +
    theme(legend.position = "bottom")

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
        label = paste0(first_name(names), if_else(candidates > 1, paste0(" (+", candidates - 1, ")"), ""))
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

targets_panel <- ggplot() +
    geom_segment(data = link_pairs, aes(x = 0, xend = 1, y = y_target, yend = y_ion, colour = collection),
                 alpha = 0.4, linewidth = 0.3) +
    geom_text(data = target_nodes, aes(x = -0.03, y = y, label = enzyme, colour = collection),
              hjust = 1, size = 1.9) +
    geom_point(data = ion_nodes, aes(x = 1, y = y, fill = logFC, shape = excluded), size = 2.6, stroke = 0.3) +
    geom_text(data = ion_nodes, aes(x = 1.06, y = y, label = label), hjust = 0, size = 2.2) +
    annotate("text", x = c(-0.12, 1.25), y = 1.05, label = c("NFE2L2 targets", "Changed ions"),
             size = 2.5, fontface = "bold") +
    scale_colour_manual(values = c(CollecTRI = colour_up, `CollecTRI2 only` = "grey55"), name = "Target in") +
    scale_fill_gradient2(low = colour_down, mid = "white", high = colour_up, midpoint = 0,
                         name = "log2 FC") +
    scale_shape_manual(values = c(`FALSE` = 21, `TRUE` = 22), labels = c("no", "yes"),
                       name = "Exclusion list") +
    coord_cartesian(xlim = c(-0.45, 1.9), ylim = c(-0.02, 1.07), clip = "off") +
    theme_void(base_size = 7) +
    theme(legend.position = "bottom", legend.box = "vertical",
          legend.key.size = unit(3, "mm"), legend.text = element_text(size = 6),
          legend.title = element_text(size = 6.5))

save_panel(targets_panel, "targets-to-ions",
           link_pairs %>%
               left_join(select(ion_nodes, ionIdx, ion_label = label, logFC, excluded), by = "ionIdx") %>%
               select(target = enzyme, collection, ionIdx, ion_label, logFC, excluded),
           width_mm = 89, height_mm = 150)

# ---- Composite -----------------------------------------------------------
#
# Left column: identifiers over volcano; right column: targets to ions.

left_column <- patchwork::wrap_elements(full = identifiers_panel) /
    patchwork::wrap_elements(full = volcano_panel) +
    patchwork::plot_layout(heights = c(75, 80))

composite <- (left_column | patchwork::wrap_elements(full = targets_panel)) +
    patchwork::plot_annotation(tag_levels = "A",
                               theme = theme(plot.tag = element_text(size = 12, face = "bold")))

for (ext in formats) {
    ggsave(file.path(out_dir, paste0("cancer-cell-lines.", ext)), composite,
           width = 180, height = 160, units = "mm", dpi = 300, bg = "white")
}
