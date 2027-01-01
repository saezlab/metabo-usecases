#!/usr/bin/env Rscript
# Entry point of the extended bio-benchmark: renders the steps in order,
# each in a fresh R session. Reports go to output/ (gitignored).
#
# Usage (from the repository root, on beauty; see README.md):
#   Rscript analyses/bio-benchmark-extended/run_analysis.R        # all steps
#   Rscript analyses/bio-benchmark-extended/run_analysis.R 02     # one step
#
# Step 01 also reads the tables of the first benchmark (build/bio-benchmark/),
# and all other steps need match.parquet, written by step 01. Step 06 also needs the
# tables of normalise_structures.py. It runs before steps 04 and 05, which count the
# compounds that it writes.

steps <- c(
    "01" = "01_structure_coverage.Rmd",
    "02" = "02_context_by_category.Rmd",
    "03" = "03_reactions.Rmd",
    "06" = "06_extended_matching.Rmd",
    "04" = "04_origins_overlap.Rmd",
    "05" = "05_classes_and_knowledge.Rmd"
)

analysis_dir <- here::here("analyses", "bio-benchmark-extended")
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
