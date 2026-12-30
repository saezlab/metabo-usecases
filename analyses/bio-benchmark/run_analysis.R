#!/usr/bin/env Rscript
# Entry point of the bio-benchmark analysis: renders the steps in order,
# each in a fresh R session. Reports go to output/ (gitignored).
#
# Usage (from the repository root, on beauty; see README.md):
#   Rscript analyses/bio-benchmark/run_analysis.R        # all steps
#   Rscript analyses/bio-benchmark/run_analysis.R 02     # one step
#
# Steps 03 to 10 read the tables of prepare_datasets.py. Steps 06 to 10 also
# read build/bio-benchmark/match.parquet, written by step 05, and step 09
# reads knowledge.parquet, written by step 06. Step 10 checks its counts
# against the results of step 06.

steps <- c(
    "01" = "01_database_content.Rmd",
    "02" = "02_entity_context.Rmd",
    "03" = "03_dataset_characterization.Rmd",
    "04" = "04_inchikey_translation.Rmd",
    "05" = "05_structure_matching.Rmd",
    "06" = "06_knowledge_and_stereo.Rmd",
    "07" = "07_chemical_classes.Rmd",
    "08" = "08_context_agreement.Rmd",
    "09" = "09_coverage_by_term.Rmd",
    "10" = "10_resources_and_links.Rmd"
)

analysis_dir <- here::here("analyses", "bio-benchmark")
args <- commandArgs(trailingOnly = TRUE)
selected <- if (length(args)) args else names(steps)
unknown <- setdiff(selected, names(steps))
if (length(unknown)) stop("Unknown step(s): ", paste(unknown, collapse = ", "))
if (!nzchar(Sys.getenv("OMNIPATH_DATA_ROOT"))) stop("Set OMNIPATH_DATA_ROOT (docs/DB_ACCESS.md)")
if (!rmarkdown::pandoc_available()) stop("pandoc not found; on beauty run inside nix-shell -p pandoc")

for (id in selected) {
    started <- Sys.time()
    callr::r(
        function(input, output_dir) {
            rmarkdown::render(input, output_dir = output_dir, envir = new.env(), quiet = TRUE)
        },
        args = list(
            input = file.path(analysis_dir, steps[[id]]),
            output_dir = file.path(analysis_dir, "output")
        ),
        show = FALSE
    )
    message(sprintf("%s: done in %.0f s", steps[[id]],
                    as.numeric(difftime(Sys.time(), started, units = "secs"))))
}
