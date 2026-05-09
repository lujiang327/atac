configfile: "config.yaml"

project = config["project_name"]
filtered = project + config["filter_suffix"]
umap = filtered + config["umap_suffix"]
annotated = umap + config["annotation_suffix"]
peaks = annotated + config["peaks_suffix"]

base_outputs = [
    directory(project),
    directory(filtered),
    directory(umap),
    umap + "_Combined_UMAP.pdf",
    umap + "_ATAC_UMAP.pdf",
    umap + "_RNA_UMAP.pdf",
    "markers_done.txt",
]

annotation_outputs = [
    directory(annotated),
    umap + "_annotated.png",
    directory(peaks),
]

rule all:
    input:
        base_outputs + (annotation_outputs if config.get("run_annotation", False) else [])


rule preprocess:
    input:
        samples=config["samples_tsv"]
    output:
        directory(project)
    params:
        project=project,
        genome=config["genome"],
        threads=config["threads"],
        sample_base_dir=config.get("sample_base_dir", ""),
        genome_reference=config.get("genome_reference", "")
    shell:
        "Rscript src/preprocess.R {input.samples} {params.project} {params.genome} {params.threads} {params.sample_base_dir} {params.genome_reference}"


rule filter:
    input:
        directory(project)
    output:
        directory(filtered)
    params:
        project=project,
        genome=config["genome"],
        threads=config["threads"],
        suffix=config["filter_suffix"],
        min_tss_enrichment=config["min_tss_enrichment"],
        min_nfrags=config["min_nfrags"],
        min_gex_ngenes=config["min_gex_ngenes"],
        max_gex_ngenes=config["max_gex_ngenes"],
        min_gex_numi=config["min_gex_numi"],
        max_gex_numi=config["max_gex_numi"]
    shell:
        "Rscript src/filter.R --project_name {params.project} --genome {params.genome} --threads {params.threads} --suffix {params.suffix} --min_tss_enrichment {params.min_tss_enrichment} --min_nfrags {params.min_nfrags} --min_gex_ngenes {params.min_gex_ngenes} --max_gex_ngenes {params.max_gex_ngenes} --min_gex_numi {params.min_gex_numi} --max_gex_numi {params.max_gex_numi}"


rule addUMAP:
    input:
        directory(filtered)
    output:
        directory(umap)
    params:
        project=filtered,
        genome=config["genome"],
        threads=config["threads"],
        suffix=config["umap_suffix"]
    shell:
        "Rscript src/addUMAP.R --project_name {params.project} --genome {params.genome} --threads {params.threads} --suffix {params.suffix}"


rule plot:
    input:
        directory(umap)
    output:
        umap + "_Combined_UMAP.pdf",
        umap + "_ATAC_UMAP.pdf",
        umap + "_RNA_UMAP.pdf"
    params:
        project=umap
    shell:
        "Rscript src/plot.R --project_name {params.project}"


rule plotMarkers:
    input:
        dir=directory(umap),
        markers=config["MarkerGenes"]
    output:
        out="markers_done.txt"
    params:
        project=umap
    shell:
        """
        Rscript src/plotMarkers.R --project_name {params.project} --markers {input.markers}
        touch {output.out}
        """


rule annotate:
    input:
        dir=directory(umap),
        annotations=config["ANNOTATIONS"]
    output:
        dir=directory(annotated),
        annotated_png=umap + "_annotated.png"
    params:
        suffix=config["annotation_suffix"]
    shell:
        "Rscript src/annotate.R --project_name {input.dir} --annotation_file {input.annotations} --suffix {params.suffix}"


rule markerPeaks:
    input:
        dir=directory(annotated)
    output:
        dir=directory(peaks)
    params:
        suffix=config["peaks_suffix"]
    shell:
        "Rscript src/markerPeaks.R --project_name {input.dir} --suffix {params.suffix}"
