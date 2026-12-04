#!/usr/bin/env Rscript
# Entry point of the database-content analysis.
#
# Renders the steps in order, each in a fresh R session, so that every step
# depends only on the release and on the files written by earlier steps.
# Reports go to analyses/database-content/output/ (gitignored).
#
# Usage (from the repository root, on beauty):
#   export OMNIPATH_DATA_ROOT=/scratch/instances/metsig1/data-2026.11.19
#   Rscript analyses/database-content/run_analysis.R          # all steps
#   Rscript analyses/database-content/run_analysis.R 02 03    # selected steps
#   Rscript analyses/database-content/run_analysis.R --list   # show steps
#
# Rendering needs pandoc on the PATH (on beauty: nix-shell -p pandoc).

steps <- c(
    "01" = "01_release.Rmd",
    "02" = "02_chemical_class.Rmd",
    "03" = "03_structural_specificity.Rmd",
    "04" = "04_metabolic_domain.Rmd"
)

analysis_dir <- here::here("analyses", "database-content")
report_dir <- file.path(analysis_dir, "output")

args <- commandArgs(trailingOnly = TRUE)
if ("--list" %in% args) {
    cat(paste(names(steps), steps), sep = "\n")
    quit(status = 0)
}
selected <- if (length(args)) args else names(steps)
unknown <- setdiff(selected, names(steps))
if (length(unknown)) stop("Unknown step(s): ", paste(unknown, collapse = ", "))
if (!nzchar(Sys.getenv("OMNIPATH_DATA_ROOT"))) stop("Set OMNIPATH_DATA_ROOT (docs/DB_ACCESS.md)")
if (!rmarkdown::pandoc_available()) stop("pandoc not found; on beauty run inside nix-shell -p pandoc")

for (id in selected) {
    message(sprintf("[%s] %s: rendering %s", format(Sys.time(), "%H:%M:%S"), id, steps[[id]]))
    started <- Sys.time()
    callr::r(
        function(input, output_dir) {
            rmarkdown::render(input, output_dir = output_dir, envir = new.env(), quiet = TRUE)
        },
        args = list(input = file.path(analysis_dir, steps[[id]]), output_dir = report_dir),
        show = FALSE
    )
    message(sprintf("[%s] %s: done in %.0f s", format(Sys.time(), "%H:%M:%S"), id,
                    as.numeric(difftime(Sys.time(), started, units = "secs"))))
}
