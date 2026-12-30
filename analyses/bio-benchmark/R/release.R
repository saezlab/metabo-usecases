# Shared by the steps: the release, and the rules that say which link counts
# as which context.

# Settings and paths of the analysis; creates the output folders.
analysis_settings <- function() {
    analysis_dir <- here::here("analyses", "bio-benchmark")
    config <- yaml::read_yaml(file.path(analysis_dir, "config", "config.yml"))
    paths <- list(
        analysis = analysis_dir,
        derived = here::here(config$derived_directory),
        build = here::here(config$build_directory),
        figures = file.path(analysis_dir, "output", "figures"),
        spill = here::here(config$spill_directory)
    )
    purrr::walk(paths, dir.create, recursive = TRUE, showWarnings = FALSE)
    c(config, list(paths = paths))
}

# Opens the pinned release, and stops if it is another one.
open_release <- function(settings) {
    con <- omnipath.client::op_connect(
        database = Sys.getenv("OMNIPATH_DATA_ROOT"),
        release = settings$release,
        temp_directory = settings$paths$spill,
        memory_limit = settings$memory_limit
    )
    stopifnot(identical(omnipath.client::op_database_info(con)$sha256, settings$release_sha256))
    con
}

# Temporary table `partner`: every entity with the namespace the context
# rules use. GO, UBERON and ChEBI are split (explained in step 02).
create_partner_table <- function(con, settings) {
    config_table <- function(name) {
        readr::read_tsv(file.path(settings$paths$analysis, "config", name), show_col_types = FALSE)
    }
    DBI::dbWriteTable(con, "context_rule", config_table("context_rules.tsv"), temporary = TRUE)
    DBI::dbWriteTable(con, "biospecimen", config_table("biospecimens.tsv"), temporary = TRUE)
    invisible(DBI::dbExecute(con, "
    CREATE TEMP TABLE partner AS
    WITH RECURSIVE below(root, entity_key) AS (
        SELECT identifier, entity_key FROM entity
        WHERE identifier IN ('GO:0005575', 'CHEBI:75763', 'CHEBI:75787')
        UNION
        SELECT below.root, o.child_key
        FROM ontology_edge o JOIN below ON o.parent_key = below.entity_key
        WHERE o.predicate = 'subclass_of'
    )
    SELECT e.entity_n, e.entity_type, e.identifier, e.label, e.namespace,
           CASE WHEN e.namespace = 'go' AND e.entity_key IN (SELECT entity_key FROM below WHERE root = 'GO:0005575')
                    THEN 'go_component'
                WHEN e.namespace = 'go' THEN 'go_process_function'
                WHEN e.identifier IN (SELECT identifier FROM biospecimen) THEN 'uberon_biospecimen'
                WHEN e.namespace = 'uberon' THEN 'uberon_tissue'
                WHEN e.entity_key IN (SELECT entity_key FROM below WHERE root LIKE 'CHEBI:%')
                     AND e.label LIKE '% metabolite' AND e.label <> 'drug metabolite' THEN 'chebi_species_role'
                ELSE e.namespace END AS rule_namespace
    FROM entity e
    "))
}

# Temporary table `link`: entity, context kind and partner, read from both
# ends of every relation except ontology relations.
create_link_table <- function(con) {
    invisible(DBI::dbExecute(con, "
    CREATE TEMP TABLE link AS
    WITH relation_end AS (
        SELECT subject_n AS entity_n, object_n AS partner_n, subject_type AS entity_type,
               predicate, 'subject' AS side, resources
        FROM relation WHERE category <> 'ontology'
        UNION ALL
        SELECT object_n, subject_n, object_type, predicate, 'object', resources
        FROM relation WHERE category <> 'ontology'
    )
    SELECT DISTINCT c.kind, r.entity_type, r.entity_n, r.partner_n, r.resources
    FROM relation_end r
    JOIN partner p ON p.entity_n = r.partner_n
    JOIN context_rule c
      ON c.partner_type = p.entity_type
     AND (c.partner_namespace = '*' OR c.partner_namespace = p.rule_namespace)
     AND (c.predicate = '*' OR c.predicate = r.predicate)
     AND (c.entity_side = '*' OR c.entity_side = r.side)
    WHERE r.entity_type IN ('chemical_entity', 'protein', 'gene', 'microrna', 'macromolecular_complex',
                            'molecular_activity', 'pathway', 'food')
    "))
}

# RaMP pathways that exist once per lipid ("Cardiolipin Biosynthesis CL(...)").
pathway_template <- "(Biosynthesis (CL|TG|PC|PE)\\(|^Acylcarnitine )"

# The kinds that place a chemical in biology. Class, role, partners in a
# mixture and literature are not among them.
biological_kinds <- c("pathway", "reaction", "gene_product", "food", "disease", "biospecimen", "tissue",
                      "cell_type", "subcellular", "species_metabolite")
