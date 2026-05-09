#!/usr/bin/env Rscript

library(ArchR)

# Load other packages
library(future)
library(ggplot2)
library(patchwork)
library(dplyr)
source("src/cli.R")
source("src/archr_utils.R")

args <- parse_cli(
  defaults = list(
    genome = "mm39",
    threads = 4L,
    suffix = "_processed",
    lsi_resolution = 0.2,
    lsi_sample_cells = 10000L,
    lsi_nstart = 10L,
    rna_var_features = 2500L,
    atac_cluster_res = 1.0,
    rna_cluster_res = 1.0,
    combined_cluster_res = 3.0,
    combined_dims = 55L,
    cluster_dims = 20L,
    umap_mindist = 0.8,
    plot_width = 1200L,
    plot_height = 800L,
    plot_res = 150L
  ),
  required = c("project_name"),
  integer = c("threads", "lsi_sample_cells", "lsi_nstart", "rna_var_features", "combined_dims", "cluster_dims", "plot_width", "plot_height", "plot_res"),
  numeric = c("lsi_resolution", "atac_cluster_res", "rna_cluster_res", "combined_cluster_res", "umap_mindist")
)

set_archr_threads(args$threads)
if (args$genome != "mm39") {
  addArchRGenome(args$genome)
}

input_dir  <- args$project_name
output_dir <- paste0(args$project_name, args$suffix)

proj_ALL <- loadArchRProject(path = input_dir, force = FALSE, showLogo = TRUE)

cat(sprintf("Loaded project with %d cells\n", nCells(proj_ALL)))

proj_ALL <- addIterativeLSI(
  ArchRProj = proj_ALL,
  clusterParams = list(
    resolution = args$lsi_resolution,
    sampleCellsPre = args$lsi_sample_cells,
    n.start = args$lsi_nstart
  ),
  saveIterations = FALSE,
  useMatrix = "TileMatrix",
  depthCol = "nFrags",
  name = "LSI_ATAC"
)

proj_ALL <- addIterativeLSI(
  ArchRProj = proj_ALL,
  clusterParams = list(
    resolution = args$lsi_resolution,
    sampleCells = args$lsi_sample_cells,
    n.start = args$lsi_nstart
  ),
  saveIterations = FALSE,
  useMatrix = "GeneExpressionMatrix",
  depthCol = "Gex_nUMI",
  varFeatures = args$rna_var_features,
  firstSelection = "variable",
  binarize = FALSE,
  name = "LSI_RNA"
)

proj_ALL <- addCombinedDims(proj_ALL,
                            reducedDims = c("LSI_ATAC", "LSI_RNA"),
                            name = "LSI_Combined")

proj_ALL <- addUMAP(proj_ALL, reducedDims = "LSI_ATAC",
                    name = "UMAP_ATAC", minDist = args$umap_mindist, force = TRUE)

proj_ALL <- addUMAP(proj_ALL, reducedDims = "LSI_RNA",
                    name = "UMAP_RNA", minDist = args$umap_mindist, force = TRUE)

proj_ALL <- addUMAP(proj_ALL, reducedDims = "LSI_Combined",
                    dimsToUse = 1:args$combined_dims, name = "UMAP_Combined",
                    minDist = args$umap_mindist, force = TRUE)

proj_ALL <- addClusters(proj_ALL, reducedDims = "LSI_ATAC",
                        name = "Clusters_ATAC",
                        resolution = args$atac_cluster_res, force = TRUE)

proj_ALL <- addClusters(proj_ALL, reducedDims = "LSI_RNA",
                        name = "Clusters_RNA",
                        resolution = args$rna_cluster_res, force = TRUE)

proj_ALL <- addClusters(proj_ALL, reducedDims = "LSI_Combined",
                        dimsToUse = 1:args$cluster_dims,
                        name = "Clusters_Combined",
                        resolution = args$combined_cluster_res, force = TRUE)

saveArchRProject(proj_ALL, outputDirectory = output_dir, load = FALSE)

cat("=== ArchR pipeline completed successfully ===\n")
