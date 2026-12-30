# Shared by steps 03 to 08: the published datasets and how they are drawn.

# The registry as a table, one row per dataset, in the order of the file.
dataset_registry <- function(settings) {
    registry <- yaml::read_yaml(file.path(settings$paths$analysis, "config", "datasets.yml"))
    purrr::imap(registry, \(x, id) tibble::tibble(dataset = id, title = x$title, set = x$set, tests = x$tests,
                                                 version = x$version, license = x$license, main = x$main)) |>
        purrr::list_rbind() |>
        dplyr::filter(set != "lookup")
}

# Views `record`, `structure` and `stated_context` over the tables written by
# prepare_datasets.py, with a column `dataset`.
create_dataset_views <- function(con, settings, datasets) {
    files <- c(record = "records", structure = "structures", stated_context = "context")
    purrr::iwalk(files, \(file, view) {
        parts <- file.path(settings$paths$build, datasets, paste0(file, ".parquet"))
        missing <- parts[!file.exists(parts)]
        if (length(missing)) stop("Run prepare_datasets.py first; missing: ", paste(missing, collapse = ", "))
        query <- paste(sprintf("SELECT '%s' AS dataset, * FROM read_parquet('%s')", datasets, parts),
                       collapse = " UNION ALL BY NAME ")
        DBI::dbExecute(con, sprintf("CREATE TEMP VIEW %s AS %s", view, query))
    })
}

# Dataset titles as an ordered factor, the first one on top of a plot.
dataset_factor <- function(id, registry) {
    factor(registry$title[match(id, registry$dataset)], levels = rev(registry$title))
}

# Number and share for the text of a plot or table.
count_share <- function(n, total) {
    paste0(scales::label_comma()(n), " (", scales::percent(n / total, 0.1), ")")
}
