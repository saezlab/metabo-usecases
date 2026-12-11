#!/usr/bin/env Rscript
# Entry point of the NRF2 cancer cell lines pipeline.
#
# Renders the steps in order, each in a fresh R session, so that every step
# depends only on the files written by earlier steps. Reports go to
# analyses/cancer-cell-lines-nrf2/output/ (gitignored).
#
# Usage (from the repository root):
#   Rscript analyses/cancer-cell-lines-nrf2/run_pipeline.R          # all steps
#   Rscript analyses/cancer-cell-lines-nrf2/run_pipeline.R 01       # selected steps
#   Rscript analyses/cancer-cell-lines-nrf2/run_pipeline.R --list   # show steps
#   Rscript analyses/cancer-cell-lines-nrf2/run_pipeline.R replicate-model   # an audit
#
# Audits are side analyses that inform a decision; they are not part of the
# steps and run only when named.
# replicate-model runs a permutation test (200 x 2 models, about 15 min):
# do not run it with the others unless its notebook changed.
#
# Rendering needs pandoc on the PATH (on beauty: nix-shell -p pandoc).

steps <- c(
    "01" = "01_import.Rmd",
    "02" = "02_cell_lines.Rmd",
    "03" = "03_batch.Rmd",
    "04" = "04_genotypes.Rmd",
    "05" = "05_qc.Rmd",
    "06" = "06_sample_selection.Rmd",
    "07" = "07_transform.Rmd",
    "08" = "08_metabolite_annotation.Rmd",
    "09" = "09_model_choice.Rmd",
    "10" = "10_differential_nrf2.Rmd",
    "11" = "11_changed_metabolites.Rmd",
    "12" = "12_nrf2_metabolites.Rmd",
    "13" = "13_metsigdb_ora.Rmd",
    "14" = "14_prior_knowledge.Rmd"
)

audits <- c(
    "replicate-model" = "audit_replicate_model.Rmd",
    "nrf2-activity" = "audit_nrf2_activity.Rmd",
    "pk-networks" = "explore_pk_networks.Rmd"
)
notebooks <- c(steps, audits)

pipeline_dir <- here::here("analyses", "cancer-cell-lines-nrf2")
report_dir <- file.path(pipeline_dir, "output")

args <- commandArgs(trailingOnly = TRUE)
if ("--list" %in% args) {
    cat(paste(names(steps), steps), sep = "\n")
    cat("Audits:", paste(names(audits), audits), sep = "\n")
    quit(status = 0)
}
selected <- if (length(args)) args else names(steps)
unknown <- setdiff(selected, names(notebooks))
if (length(unknown)) stop("Unknown step(s): ", paste(unknown, collapse = ", "))
if (!rmarkdown::pandoc_available()) stop("pandoc not found; on beauty run inside nix-shell -p pandoc")

for (id in selected) {
    message(sprintf("[%s] %s: rendering %s", format(Sys.time(), "%H:%M:%S"), id, notebooks[[id]]))
    started <- Sys.time()
    callr::r(
        function(input, output_dir) {
            rmarkdown::render(input, output_dir = output_dir, envir = new.env(), quiet = TRUE)
        },
        args = list(input = file.path(pipeline_dir, notebooks[[id]]), output_dir = report_dir),
        show = FALSE
    )
    message(sprintf("[%s] %s: done in %.0f s", format(Sys.time(), "%H:%M:%S"), id,
                    as.numeric(difftime(Sys.time(), started, units = "secs"))))
}
