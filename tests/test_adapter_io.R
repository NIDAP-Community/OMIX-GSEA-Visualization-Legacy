#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", args[grepl("^--file=", args)])
root <- normalizePath(file.path(dirname(script), ".."))
Sys.setenv(OMIX_ADAPTER_TEST_MODE = "1")
Sys.setenv(OMIX_ADAPTER_CODE_ROOT = file.path(root, "code"))
source(file.path(root, "code", "main.R"))

fixture_root <- tempfile("gsea-vis-adapter-")
dir.create(file.path(fixture_root, "msigdb", "release"), recursive = TRUE)
dir.create(file.path(fixture_root, "gsea_filter_results", "run"), recursive = TRUE)
dir.create(file.path(fixture_root, "deg-training", "run"), recursive = TRUE)
on.exit(unlink(fixture_root, recursive = TRUE, force = TRUE), add = TRUE)

msigdb <- file.path(fixture_root, "msigdb", "release", "MSigDB_test.csv")
gsea <- file.path(fixture_root, "gsea_filter_results", "run", "filtered_gsea_results.csv")
deg <- file.path(fixture_root, "deg-training", "run", "DEG_Analysis.csv")
metadata <- file.path(fixture_root, "deg-training", "run", "Sample_Metadata.csv")

write.csv(data.frame(collection = "H", gene_set_name = "HALLMARK_TEST", gene_symbol = "A"), msigdb, row.names = FALSE)
write.csv(data.frame(contrast = "B-A", collection = "H", pathway = "HALLMARK_TEST", inPathway = "A,B"), gsea, row.names = FALSE)
write.csv(data.frame(GeneName = c("A", "B"), `B-A_tstat` = c(2, -1), check.names = FALSE), deg, row.names = FALSE)
write.csv(data.frame(Sample = c("A1", "B1"), Group = c("A", "B")), metadata, row.names = FALSE)

stopifnot(
  identical(find_msigdb_file(file.path(fixture_root, "msigdb")), msigdb),
  identical(find_gsea_filter_file(file.path(fixture_root, "gsea_filter_results")), gsea)
)
bundle <- find_deg_analysis_bundle(file.path(fixture_root, "deg-training"))
stopifnot(
  identical(bundle$deg_table, deg),
  identical(bundle$sample_metadata, metadata)
)

unlink(metadata)
rank_only_bundle <- find_deg_analysis_bundle(
  file.path(fixture_root, "deg-training"),
  require_sample_metadata = FALSE
)
stopifnot(
  identical(rank_only_bundle$deg_table, deg),
  is.null(rank_only_bundle$sample_metadata)
)
heatmap_metadata_error <- tryCatch(
  { find_deg_analysis_bundle(file.path(fixture_root, "deg-training")); NULL },
  error = identity
)
stopifnot(
  inherits(heatmap_metadata_error, "error"),
  grepl("Leading-edge heatmap", conditionMessage(heatmap_metadata_error), fixed = TRUE)
)
write.csv(
  data.frame(Sample = c("A1", "B1"), Group = c("A", "B")),
  metadata,
  row.names = FALSE
)

partial_error <- tryCatch(
  { resolve_explicit_deg_inputs(deg, NULL); NULL },
  error = identity
)
stopifnot(
  inherits(partial_error, "error"),
  grepl("--sample_metadata", conditionMessage(partial_error), fixed = TRUE)
)

explicit <- resolve_explicit_deg_inputs(deg, metadata)
stopifnot(
  identical(explicit$deg_table, deg),
  identical(explicit$sample_metadata, metadata)
)

rank_only_explicit <- resolve_explicit_deg_inputs(
  deg,
  NULL,
  require_sample_metadata = FALSE
)
stopifnot(
  identical(rank_only_explicit$deg_table, deg),
  is.null(rank_only_explicit$sample_metadata)
)

duplicate_dir <- file.path(fixture_root, "msigdb", "second")
dir.create(duplicate_dir)
file.copy(msigdb, file.path(duplicate_dir, "MSigDB_copy.csv"))
ambiguous <- tryCatch(
  { find_msigdb_file(file.path(fixture_root, "msigdb")); NULL },
  error = identity
)
stopifnot(
  inherits(ambiguous, "error"),
  grepl(msigdb, conditionMessage(ambiguous), fixed = TRUE),
  grepl("MSigDB_copy.csv", conditionMessage(ambiguous), fixed = TRUE)
)

# Workflow results can be mounted under opaque directory names rather than
# the standalone capsule's named dataset mounts.
workflow_dir <- file.path(fixture_root, "workflow-generated-result")
dir.create(workflow_dir)
workflow_gsea <- file.path(workflow_dir, basename(gsea))
workflow_deg_dir <- file.path(fixture_root, "workflow-generated-deg")
dir.create(workflow_deg_dir)
workflow_deg <- file.path(workflow_deg_dir, basename(deg))
workflow_metadata <- file.path(workflow_deg_dir, basename(metadata))
stopifnot(file.rename(gsea, workflow_gsea), file.rename(deg, workflow_deg),
          file.rename(metadata, workflow_metadata))
stopifnot(identical(find_gsea_filter_file(fixture_root), workflow_gsea))
workflow_rds <- file.path(workflow_dir, "filtered_gsea_results.rds")
saveRDS(data.frame(contrast = "B-A"), workflow_rds)
stopifnot(identical(find_gsea_filter_file(fixture_root), workflow_gsea))
workflow_bundle <- find_deg_analysis_bundle(fixture_root)
stopifnot(identical(workflow_bundle$deg_table, workflow_deg),
          identical(workflow_bundle$sample_metadata, workflow_metadata))
file.copy(workflow_gsea, gsea)
ambiguous_gsea <- tryCatch(find_gsea_filter_file(fixture_root), error = identity)
stopifnot(inherits(ambiguous_gsea, "error"),
          grepl(gsea, conditionMessage(ambiguous_gsea), fixed = TRUE),
          grepl(workflow_gsea, conditionMessage(ambiguous_gsea), fixed = TRUE))
file.copy(workflow_deg, deg)
ambiguous_deg <- tryCatch(find_deg_analysis_bundle(fixture_root), error = identity)
stopifnot(inherits(ambiguous_deg, "error"),
          grepl(deg, conditionMessage(ambiguous_deg), fixed = TRUE),
          grepl(workflow_deg, conditionMessage(ambiguous_deg), fixed = TRUE))

unlink(c(gsea, deg))
unlink(file.path(duplicate_dir, "MSigDB_copy.csv"))
read_gsea_filter <- function(path) {
  stopifnot(identical(path, workflow_gsea))
  data.frame(contrast = "B-A")
}
resolve_selection <- function(gsea_filter, config) list(selected_rows = gsea_filter)
restore_msigdb_membership <- function(rows, path) rows
load_deg_table_as_ranked_stats <- function(path, contrasts) {
  stopifnot(identical(path, workflow_deg), identical(contrasts, "B-A"))
  list()
}
resolve_heatmap_inputs <- function(config, bundle) {
  stopifnot(identical(bundle$sample_metadata, workflow_metadata))
  list(batch_result = NULL, plots_to_include = config$plots_to_include)
}
inputs <- load_inputs(list(msigdb_database = NULL, gsea_filter_results = NULL,
                           deg_table = NULL, sample_metadata = NULL,
                           plots_to_include = "ES+RNK+LE"), fixture_root)
stopifnot(identical(inputs$selected_rows$contrast, "B-A"))

message("GSEA Visualization adapter I/O checks passed")
