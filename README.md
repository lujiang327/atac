# TH multiome analysis

This workflow mirrors the ArchR-based analysis in
`/Users/louis/Desktop/lab/code/reference/astrocyte_multiomics`, adapted for the
samples listed in `samples.tsv`.

The core aligned these samples against the 10x mouse GRCm39 ARC reference:

`/Users/louis/Desktop/lab/data/genome_reference/refdata-cellranger-arc-GRCm39-2024-A`

## Inputs

`samples.tsv` is the source of truth for sample metadata:

| column | description |
| --- | --- |
| `sample_id` | ArchR sample name |
| `fragment_path` | `atac_fragments.tsv.gz`, resolved relative to `sample_base_dir` in `config.yaml` |
| `feature_matrix_h5` | `filtered_feature_bc_matrix.h5`, resolved relative to `sample_base_dir` |
| `day`, `genotype`, `condition` | metadata copied into ArchR cell metadata |

Current relative paths resolve under:

`/Users/louis/Desktop/lab/code/r_demo`

## Run

```bash
snakemake --cores 4
```

The default workflow runs preprocessing, filtering, ATAC/RNA/combined UMAPs,
QC plots, and marker-gene UMAPs.

This workspace was run manually with the existing `archr` conda environment
because `snakemake` is not installed on `PATH`:

```bash
conda run -n archr Rscript src/preprocess.R samples.tsv TH_multiome mm39 4 /Users/louis/Desktop/lab/code/r_demo /Users/louis/Desktop/lab/data/genome_reference/refdata-cellranger-arc-GRCm39-2024-A
conda run -n archr Rscript src/filter.R --project_name TH_multiome --genome mm39 --threads 4 --suffix _filtered --min_tss_enrichment 10 --min_nfrags 1000 --min_gex_ngenes 1000 --max_gex_ngenes 7000 --min_gex_numi 1500 --max_gex_numi 30000
conda run -n archr Rscript src/addUMAP.R --project_name TH_multiome_filtered --genome mm39 --threads 4 --suffix _UMAP
conda run -n archr Rscript src/plot.R --project_name TH_multiome_filtered_UMAP
conda run -n archr Rscript src/plotMarkers.R --project_name TH_multiome_filtered_UMAP --markers markers.txt
```

## Filtering

Default thresholds match the reference project:

| metric | threshold |
| --- | --- |
| TSS enrichment | `> 10` |
| ATAC fragments | `> 1000` |
| RNA genes | `1000 - 7000` |
| RNA UMIs | `1500 - 30000` |

Filtering result from the current run:

| Sample | Before filtering | After filtering | Retention |
| --- | ---: | ---: | ---: |
| TH1 | 24,871 | 15,246 | 61.3% |
| TH2 | 35,364 | 15,846 | 44.8% |
| Total | 60,235 | 31,092 | 51.6% |

The combined clustering run produced 25 combined clusters.

## Main Outputs

- `TH_multiome`: initial ArchR project with RNA integrated
- `TH_multiome_filtered`: filtered ArchR project
- `TH_multiome_filtered_UMAP`: filtered project with LSI, UMAPs, and clusters
- `TH_multiome_preFilterQC.pdf` and `TH_multiome_postFilterQC.pdf`
- `TH_multiome_filtered_UMAP_Combined_UMAP.pdf`
- `TH_multiome_filtered_UMAP_ATAC_UMAP.pdf`
- `TH_multiome_filtered_UMAP_RNA_UMAP.pdf`
- `TH_multiome_filtered_UMAP_Combined_condition_UMAP.pdf`
- marker-gene PDFs named `TH_multiome_filtered_UMAP_<gene>_UMAP.pdf`

## Optional Annotation

Cluster annotation is manual. After reviewing
`TH_multiome_filtered_UMAP_BothSamples_CombinedClusters_UMAP.pdf`, edit
`annotations.txt` as `cluster,label` pairs and set this in `config.yaml`:

```yaml
run_annotation: true
```

Then rerun Snakemake to create the annotated project and marker peak outputs.
