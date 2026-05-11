# Running the TH Multiome Analysis

Run all commands from the project root:

```bash
cd /Users/louis/Desktop/lab/code/atac
conda activate archr
```

If `conda activate archr` is not available in the terminal, use:

```bash
conda run -n archr <command>
```

For example:

```bash
conda run -n archr Rscript src/preprocess.R ...
```

## Full Manual Run

### 1. Preprocess

Creates Arrow files and the initial ArchR project `TH_multiome`.

```bash
Rscript src/preprocess.R \
  samples.tsv \
  TH_multiome \
  mm39 \
  4 \
  /Users/louis/Desktop/lab/code/r_demo \
  /Users/louis/Desktop/lab/data/genome_reference/refdata-cellranger-arc-GRCm39-2024-A
```

### 2. Filter Cells

Creates `TH_multiome_filtered`.

```bash
Rscript src/filter.R \
  --project_name TH_multiome \
  --genome mm39 \
  --threads 4 \
  --suffix _filtered \
  --min_tss_enrichment 10 \
  --min_nfrags 1000 \
  --min_gex_ngenes 1000 \
  --max_gex_ngenes 7000 \
  --min_gex_numi 1500 \
  --max_gex_numi 30000
```

### 3. Add LSI, Clusters, and UMAPs

Creates `TH_multiome_filtered_UMAP`.

```bash
Rscript src/addUMAP.R \
  --project_name TH_multiome_filtered \
  --genome mm39 \
  --threads 4 \
  --suffix _UMAP
```

### 4. Create UMAP and QC Plots

Creates the main cluster, sample, condition, genotype, day, and QC PDFs.

```bash
Rscript src/plot.R \
  --project_name TH_multiome_filtered_UMAP
```

### 5. Plot Marker Genes

Uses genes listed in `markers.txt`.

```bash
Rscript src/plotMarkers.R \
  --project_name TH_multiome_filtered_UMAP \
  --markers markers.txt
```

Optional sentinel if you want to match the Snakemake target:

```bash
touch markers_done.txt
```

## Optional Annotation

After inspecting:

```text
TH_multiome_filtered_UMAP_BothSamples_CombinedClusters_UMAP.pdf
```

Edit `annotations.txt` as cluster-label pairs with no header:

```text
1,CellTypeA
2,CellTypeB
3,CellTypeC
```

Then run:

```bash
Rscript src/annotate.R \
  --project_name TH_multiome_filtered_UMAP \
  --annotation_file annotations.txt \
  --suffix _annotated
```

This creates:

```text
TH_multiome_filtered_UMAP_annotated/
TH_multiome_filtered_UMAP_annotated.png
```

## Optional Marker Peaks

Run this after annotation.

```bash
Rscript src/markerPeaks.R \
  --project_name TH_multiome_filtered_UMAP_annotated \
  --suffix _peaks
```

## Rerun From Scratch

Generated ArchR outputs are ignored by git and can be removed before a clean rerun:

```bash
rm -rf \
  TH_multiome \
  TH_multiome_filtered \
  TH_multiome_filtered_UMAP \
  TH_multiome_filtered_UMAP_annotated \
  TH_multiome_filtered_UMAP_annotated_peaks \
  TH1.arrow \
  TH2.arrow \
  ArchRLogs \
  QualityControl \
  tmp \
  markers_done.txt
```

PDF outputs can also be removed if you want plots regenerated cleanly:

```bash
rm -f TH_multiome*.pdf TH_multiome*.png
```

## Expected Outputs

Main project folders:

```text
TH_multiome/
TH_multiome_filtered/
TH_multiome_filtered_UMAP/
```

Main plots:

```text
TH_multiome_preFilterQC.pdf
TH_multiome_postFilterQC.pdf
TH_multiome_filtered_UMAP_Combined_UMAP.pdf
TH_multiome_filtered_UMAP_ATAC_UMAP.pdf
TH_multiome_filtered_UMAP_RNA_UMAP.pdf
TH_multiome_filtered_UMAP_Combined_condition_UMAP.pdf
TH_multiome_filtered_UMAP_BothSamples_CombinedClusters_UMAP.pdf
TH_multiome_filtered_UMAP_<gene>_UMAP.pdf
```

## Notes

- `samples.tsv` is the sample metadata source.
- Relative paths in `samples.tsv` resolve under `/Users/louis/Desktop/lab/code/r_demo`.
- The reference is `/Users/louis/Desktop/lab/data/genome_reference/refdata-cellranger-arc-GRCm39-2024-A`.
- The workflow uses custom ArchR `mm39` annotations from the 10x GRCm39 ARC GTF because this ArchR version does not natively support `addArchRGenome("mm39")`.
- Generated heavy files are ignored by git: Arrow files, ArchR project folders, logs, QC folders, and `tmp/`.
