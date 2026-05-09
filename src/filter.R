library(ArchR)
library(future)
library(ggplot2)
library(patchwork)
library(Matrix)
library(dplyr)
source("src/cli.R")
source("src/archr_utils.R")

args <- parse_cli(
  defaults = list(
    genome = "mm39",
    threads = 4L,
    suffix = "_filtered",
    min_tss_enrichment = 10,
    min_nfrags = 5000L,
    min_gex_ngenes = 1000L,
    max_gex_ngenes = 7000L,
    min_gex_numi = 1500L,
    max_gex_numi = 30000L
  ),
  required = c("project_name"),
  integer = c("threads", "min_nfrags", "min_gex_ngenes", "max_gex_ngenes", "min_gex_numi", "max_gex_numi"),
  numeric = c("min_tss_enrichment")
)

# Initialize ArchR
set_archr_threads(args$threads)
if (args$genome != "mm39") {
    addArchRGenome(args$genome)
}

# Define input and output paths
input_dir <- args$project_name
output_dir <- paste0(args$project_name, args$suffix)

# Load ArchR project from original directory
cat(sprintf("Loading ArchR project from: %s\n", input_dir))
proj_ALL <- loadArchRProject(path = input_dir, force = FALSE, showLogo = TRUE)

# Display initial cell counts
cat("\n=== Initial Cell Counts ===\n")
cat(sprintf("Total cells before filtering: %d\n", nCells(proj_ALL)))
cat("Cells per sample:\n")
initial_counts <- table(proj_ALL$Sample)
print(initial_counts)

# Create PRE-FILTERING QC plots
cat("\n=== Generating Pre-filtering QC Plots ===\n")
prefilter_figure_name <- paste0(input_dir, "_preFilterQC.pdf")
pdf(file = prefilter_figure_name, width = 12, height = 8)

# Create each pre-filter plot separately and print them in the PDF
# Remove ALL NA values before plotting to avoid quantile error
proj_ALL_clean <- proj_ALL[
    !is.na(proj_ALL$TSSEnrichment) &
    !is.na(proj_ALL$nFrags) &
    !is.na(proj_ALL$Gex_nUMI) &
    !is.na(proj_ALL$Gex_nGenes)
]

pre_p1 <- plotGroups(
    ArchRProj = proj_ALL_clean,
    groupBy = "Sample",
    colorBy = "cellColData",
    name = "TSSEnrichment",
    plotAs = "violin",
    alpha = 0.4,
    addBoxPlot = TRUE
)
print(pre_p1)

pre_p2 <- plotGroups(
    ArchRProj = proj_ALL_clean,
    groupBy = "Sample",
    colorBy = "cellColData",
    name = "log10(nFrags)",
    plotAs = "violin",
    alpha = 0.4,
    addBoxPlot = TRUE
)
print(pre_p2)

pre_p3 <- plotGroups(
    ArchRProj = proj_ALL_clean,
    groupBy = "Sample",
    colorBy = "cellColData",
    name = "Gex_nUMI",
    plotAs = "violin",
    alpha = 0.4,
    addBoxPlot = TRUE
)
print(pre_p3)

pre_p4 <- plotGroups(
    ArchRProj = proj_ALL_clean,
    groupBy = "Sample",
    colorBy = "cellColData",
    name = "Gex_nGenes",
    plotAs = "violin",
    alpha = 0.4,
    addBoxPlot = TRUE
)
print(pre_p4)

dev.off()

cat(sprintf("Pre-filtering QC plots saved to: %s\n", prefilter_figure_name))

# Apply filtering SAMPLE BY SAMPLE
cat(sprintf("\n=== Applying Filters (Sample by Sample) ===\n"))
cat(sprintf("TSSEnrichment > %.2f\n", args$min_tss_enrichment))
cat(sprintf("nFrags > %d\n", args$min_nfrags))
cat(sprintf("Gex_nGenes: %d - %d\n", args$min_gex_ngenes, args$max_gex_ngenes))
cat(sprintf("Gex_nUMI: %d - %d\n", args$min_gex_numi, args$max_gex_numi))

# Get unique samples
samples <- unique(proj_ALL$Sample)
cat("\nFiltering each sample individually:\n")

# Create empty list to store filtered cells
filtered_cells <- c()

# Filter each sample separately
for (sample in samples) {
    cat(sprintf("\n  Processing sample: %s\n", sample))
    
    # Get cells for this sample
    sample_cells <- proj_ALL$cellNames[proj_ALL$Sample == sample]
    proj_sample <- proj_ALL[sample_cells, ]
    
    # Count before filtering
    before <- length(sample_cells)
    
    # Apply filters for this sample
    keep_cells <- proj_sample$cellNames[
        proj_sample$TSSEnrichment > args$min_tss_enrichment &
        proj_sample$nFrags > args$min_nfrags &
        !is.na(proj_sample$Gex_nUMI) &
        proj_sample$Gex_nGenes > args$min_gex_ngenes &
        proj_sample$Gex_nGenes < args$max_gex_ngenes &
        proj_sample$Gex_nUMI > args$min_gex_numi &
        proj_sample$Gex_nUMI < args$max_gex_numi
    ]
    
    # Count after filtering
    after <- length(keep_cells)
    
    # Add to filtered cells list
    filtered_cells <- c(filtered_cells, keep_cells)
    
    cat(sprintf("    Before: %d, After: %d (%.1f%% kept)\n", 
                before, after, (after/before)*100))
}

# Create filtered project
cat("\n=== Creating filtered project ===\n")
proj_filtered <- proj_ALL[filtered_cells, ]

# Display post-filtering cell counts
cat("\n=== Post-filtering Cell Counts ===\n")
cat(sprintf("Total cells after filtering: %d\n", nCells(proj_filtered)))
cat("Cells per sample:\n")
final_counts <- table(proj_filtered$Sample)
print(final_counts)

# Show retention percentages
cat("\n=== Retention by Sample ===\n")
for (sample in names(initial_counts)) {
    initial <- initial_counts[sample]
    final <- ifelse(sample %in% names(final_counts), final_counts[sample], 0)
    retention <- (final/initial)*100
    cat(sprintf("%s: %d -> %d (%.1f%% retained)\n", 
                sample, initial, final, retention))
}

# Create POST-FILTERING QC plots
cat("\n=== Generating Post-filtering QC Plots ===\n")
figure_name <- paste0(input_dir, "_postFilterQC.pdf")

pdf(file = figure_name, width = 12, height = 8)

# Create each plot separately and print them in the PDF
p1 <- plotGroups(
    ArchRProj = proj_filtered,
    groupBy = "Sample",
    colorBy = "cellColData",
    name = "TSSEnrichment",
    plotAs = "violin",
    alpha = 0.4,
    addBoxPlot = TRUE
)
print(p1)

p2 <- plotGroups(
    ArchRProj = proj_filtered,
    groupBy = "Sample",
    colorBy = "cellColData",
    name = "log10(nFrags)",
    plotAs = "violin",
    alpha = 0.4,
    addBoxPlot = TRUE
)
print(p2)

p3 <- plotGroups(
    ArchRProj = proj_filtered,
    groupBy = "Sample",
    colorBy = "cellColData",
    name = "Gex_nUMI",
    plotAs = "violin",
    alpha = 0.4,
    addBoxPlot = TRUE
)
print(p3)

p4 <- plotGroups(
    ArchRProj = proj_filtered,
    groupBy = "Sample",
    colorBy = "cellColData",
    name = "Gex_nGenes",
    plotAs = "violin",
    alpha = 0.4,
    addBoxPlot = TRUE
)
print(p4)

dev.off()

cat(sprintf("Post-filtering QC plots saved to: %s\n", figure_name))

# Save filtered project to new directory
cat(sprintf("\n=== Saving filtered project to: %s ===\n", output_dir))
saveArchRProject(ArchRProj = proj_filtered, outputDirectory = output_dir, load = FALSE)

cat("\n=== Script completed successfully ===\n")
cat(sprintf("Original project remains at: %s\n", input_dir))
cat(sprintf("Filtered project saved to: %s\n", output_dir))
cat(sprintf("Pre-filtering plots saved to: %s\n", prefilter_figure_name))
cat(sprintf("Post-filtering plots saved to: %s\n", figure_name))
