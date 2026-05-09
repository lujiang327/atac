#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ArchR)
})
source("src/genome.R")
source("src/archr_utils.R")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  stop("Usage: Rscript src/preprocess.R <samples.tsv> <project_name> <genome> <threads> [sample_base_dir] [genome_reference]")
}

samples_file <- args[1]
project_name <- args[2]
genome <- args[3]
threads <- as.integer(args[4])
sample_base_dir <- ifelse(length(args) >= 5, args[5], "")
genome_reference <- ifelse(length(args) >= 6, args[6], "")

resolve_path <- function(path, base_dir = "") {
  if (is.na(path) || path == "") {
    return(path)
  }
  if (grepl("^/", path)) {
    return(normalizePath(path, mustWork = FALSE))
  }
  if (!is.na(base_dir) && nzchar(base_dir)) {
    return(normalizePath(file.path(base_dir, path), mustWork = FALSE))
  }
  normalizePath(path, mustWork = FALSE)
}

cat("Project:", project_name, "\n")
cat("Genome:", genome, "\n")
if (nzchar(genome_reference)) {
  cat("10x ARC reference:", genome_reference, "\n")
}

set_archr_threads(threads)
annotations <- setup_archr_genome(genome, genome_reference)

config <- read.delim(samples_file, stringsAsFactors = FALSE, check.names = FALSE)
required_cols <- c("sample_id", "fragment_path", "feature_matrix_h5")
missing_cols <- setdiff(required_cols, colnames(config))
if (length(missing_cols) > 0) {
  stop("Missing required columns in samples file: ", paste(missing_cols, collapse = ", "))
}

config$fragment_path <- vapply(config$fragment_path, resolve_path, character(1), base_dir = sample_base_dir)
config$feature_matrix_h5 <- vapply(config$feature_matrix_h5, resolve_path, character(1), base_dir = sample_base_dir)

missing_fragments <- config$fragment_path[!file.exists(config$fragment_path)]
if (length(missing_fragments) > 0) {
  stop("Missing ATAC fragment files:\n", paste(missing_fragments, collapse = "\n"))
}

missing_matrices <- config$feature_matrix_h5[!file.exists(config$feature_matrix_h5)]
if (length(missing_matrices) > 0) {
  stop("Missing feature matrix H5 files:\n", paste(missing_matrices, collapse = "\n"))
}

atac_files <- setNames(config$fragment_path, config$sample_id)

arrow_files <- createArrowFiles(
  inputFiles = atac_files,
  sampleNames = names(atac_files),
  geneAnnotation = annotations$geneAnnotation,
  genomeAnnotation = annotations$genomeAnnotation,
  minTSS = 1,
  minFrags = 100,
  addTileMat = TRUE,
  addGeneScoreMat = TRUE
)

proj <- ArchRProject(
  ArrowFiles = arrow_files,
  outputDirectory = project_name,
  copyArrows = TRUE,
  geneAnnotation = annotations$geneAnnotation,
  genomeAnnotation = annotations$genomeAnnotation
)

se_rna_list <- list()
for (i in seq_len(nrow(config))) {
  sample <- config$sample_id[i]
  se_rna_list[[sample]] <- import10xFeatureMatrix(
    input = config$feature_matrix_h5[i],
    names = sample
  )
}

se_rna <- do.call(cbind, se_rna_list)
proj <- addGeneExpressionMatrix(
  input = proj,
  seRNA = se_rna,
  force = TRUE
)

metadata_cols <- setdiff(colnames(config), c("fragment_path", "feature_matrix_h5"))
for (col in metadata_cols) {
  values <- setNames(config[[col]], config$sample_id)
  proj@cellColData[[col]] <- values[as.character(proj$Sample)]
}

if (nzchar(genome_reference)) {
  proj@projectMetadata$cellranger_arc_reference <- genome_reference
}

saveArchRProject(
  ArchRProj = proj,
  outputDirectory = project_name,
  load = FALSE
)
