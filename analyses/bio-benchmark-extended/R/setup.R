# Shared by the steps of the extended benchmark. The functions for the release
# and the context rules come from analyses/bio-benchmark/R, unchanged.

source(here::here("analyses", "bio-benchmark", "R", "release.R"))
source(here::here("analyses", "bio-benchmark", "R", "datasets.R"))

# Settings of both analyses: `base` is the first benchmark (read only),
# the rest belongs to this one.
extended_settings <- function() {
    analysis_dir <- here::here("analyses", "bio-benchmark-extended")
    config <- yaml::read_yaml(file.path(analysis_dir, "config", "config.yml"))
    base_dir <- here::here("analyses", "bio-benchmark")
    base <- yaml::read_yaml(file.path(base_dir, "config", "config.yml"))
    base$paths <- list(analysis = base_dir, derived = here::here(base$derived_directory),
                       build = here::here(base$build_directory))
    paths <- list(
        analysis = analysis_dir,
        derived = here::here(config$derived_directory),
        build = here::here(config$build_directory),
        figures = file.path(analysis_dir, "output", "figures"),
        spill = here::here(config$spill_directory)
    )
    purrr::walk(paths, dir.create, recursive = TRUE, showWarnings = FALSE)
    c(config, base[c("release", "release_sha256", "memory_limit")], list(paths = paths, base = base))
}

# All datasets, the first eight and the added ones, in the order of the
# categories. `added` marks the new ones, `folder` is where the tables are.
all_datasets <- function(settings) {
    home <- readr::read_tsv(file.path(settings$paths$analysis, "config", "categories.tsv"), show_col_types = FALSE) |>
        dplyr::filter(home) |> dplyr::distinct(dataset, .keep_all = TRUE)
    both <- dplyr::bind_rows(
        dplyr::mutate(dataset_registry(settings$base), added = FALSE, folder = file.path(settings$base$paths$build, dataset)),
        dplyr::mutate(dataset_registry(settings), added = TRUE, folder = file.path(settings$paths$build, dataset))
    )
    stopifnot(setequal(both$dataset, home$dataset), !anyDuplicated(both$dataset))
    dplyr::inner_join(dplyr::select(home, dataset, category), both, by = "dataset")
}

category_titles <- c(organism = "Organism", sample_type = "Sample type", tissue = "Tissue",
                     reaction = "Enzyme and reaction", exposure = "Exposure", structure_only = "Structure only",
                     control = "Control")

# Views `record`, `structure` and `stated_context` over the tables of all datasets.
create_all_views <- function(con, datasets) {
    files <- c(record = "records", structure = "structures", stated_context = "context")
    purrr::iwalk(files, \(file, view) {
        parts <- file.path(datasets$folder, paste0(file, ".parquet"))
        missing <- parts[!file.exists(parts)]
        if (length(missing)) stop("Prepare the datasets first; missing: ", paste(missing, collapse = ", "))
        query <- paste(sprintf("SELECT '%s' AS dataset, * FROM read_parquet('%s')", datasets$dataset, parts),
                       collapse = " UNION ALL BY NAME ")
        DBI::dbExecute(con, sprintf("CREATE TEMP VIEW %s AS %s", view, query))
    })
}

outcomes <- c("Exact", "Same stereochemistry", "Skeleton: dataset is flat", "Skeleton: OP is flat",
              "Skeleton: other stereochemistry", "Skeleton: isotopes differ", "Not in OP")

# Temporary table `match`: the outcome of every key of the main records. Same
# rules as step 05 of the first benchmark; step 01 checks that the results of
# the first eight datasets are the same.
create_match_table <- function(con) {
    run <- \(sql) invisible(DBI::dbExecute(con, sql))
    run("
    CREATE TEMP TABLE dataset_key AS
    SELECT dataset, key, left(key, 14) AS block1, left(key, 25) AS block12,
           bool_or(coalesce(stereo, false)) AS stereo, bool_or(coalesce(isotope, false)) AS isotope
    FROM (SELECT DISTINCT dataset, s FROM record WHERE main) JOIN structure USING (dataset, s)
    WHERE key IS NOT NULL GROUP BY ALL")
    run("
    CREATE TEMP TABLE op_key AS
    WITH wanted AS (SELECT DISTINCT block1 FROM dataset_key),
    k AS (
        SELECT entity_n, id AS key, left(id, 14) AS block1, left(id, 25) AS block12
        FROM entity_identifier JOIN entity USING (entity_n)
        WHERE ns = 'inchikey' AND entity_type = 'chemical_entity' AND left(id, 14) IN (SELECT block1 FROM wanted)
    ),
    i AS (
        SELECT entity_n, min(id) AS inchi FROM entity_identifier
        WHERE ns = 'inchi' AND entity_n IN (SELECT entity_n FROM k) GROUP BY entity_n
    )
    SELECT DISTINCT k.*, coalesce(contains(inchi, '/i'), false) AS isotope,
           coalesce(regexp_matches(split_part(inchi, '/i', 1), '/[tb]'), substr(key, 16, 8) <> 'UHFFFAOY') AS stereo
    FROM k LEFT JOIN i USING (entity_n)")
    run("
    CREATE TEMP TABLE match AS
    WITH skeleton AS (
        SELECT block1, count(DISTINCT entity_n) AS op_entities, bool_or(stereo) AS op_has_stereo,
               bool_or(NOT stereo) AS op_has_flat
        FROM op_key GROUP BY block1
    ),
    second AS (SELECT DISTINCT block12 FROM op_key),
    exact AS (SELECT DISTINCT key FROM op_key)
    SELECT d.*, coalesce(o.op_entities, 0) AS op_entities,
           CASE WHEN o.block1 IS NULL THEN 'Not in OP'
                WHEN e.key IS NOT NULL THEN 'Exact'
                WHEN s.block12 IS NOT NULL THEN 'Same stereochemistry'
                WHEN NOT d.stereo AND o.op_has_stereo THEN 'Skeleton: dataset is flat'
                WHEN d.stereo AND NOT o.op_has_stereo THEN 'Skeleton: OP is flat'
                WHEN d.stereo THEN 'Skeleton: other stereochemistry'
                ELSE 'Skeleton: isotopes differ' END AS outcome
    FROM dataset_key d
    LEFT JOIN skeleton o USING (block1) LEFT JOIN second s USING (block12) LEFT JOIN exact e USING (key)")
}

# `match` as a view of the file that step 01 wrote.
read_match <- function(con, settings) {
    file <- file.path(settings$paths$build, "match.parquet")
    if (!file.exists(file)) stop("Run step 01 first")
    invisible(DBI::dbExecute(con, sprintf("CREATE TEMP VIEW match AS SELECT * FROM read_parquet('%s')", file)))
}

# The tables of step 06: `compounds` (compound and level of every first block of a
# dataset) and `members` (entries of OP behind every compound that is found).
read_compounds <- function(con, settings) {
    for (name in c("compounds", "members")) {
        file <- file.path(settings$paths$build, paste0(name, ".parquet"))
        if (!file.exists(file)) stop("Run step 06 first")
        DBI::dbExecute(con, sprintf("CREATE TEMP VIEW %s AS SELECT * FROM read_parquet('%s')", name, file))
    }
}

write_results <- function(settings, ...) {
    purrr::iwalk(list(...), \(table, name) {
        readr::write_tsv(table, file.path(settings$paths$derived, paste0(name, ".tsv")))
    })
}
