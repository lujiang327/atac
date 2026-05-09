setup_archr_genome <- function(genome, genome_reference = "") {
  if (genome != "mm39") {
    addArchRGenome(genome)
    return(list(geneAnnotation = getGeneAnnotation(), genomeAnnotation = getGenomeAnnotation()))
  }

  if (!requireNamespace("BSgenome.Mmusculus.UCSC.mm39", quietly = TRUE)) {
    stop("BSgenome.Mmusculus.UCSC.mm39 is required for genome: mm39")
  }
  if (!requireNamespace("rtracklayer", quietly = TRUE)) {
    stop("rtracklayer is required to import the GRCm39 GTF")
  }
  if (!requireNamespace("GenomicRanges", quietly = TRUE)) {
    stop("GenomicRanges is required for custom genome annotation")
  }

  gtf_file <- file.path(genome_reference, "genes", "genes.gtf")
  if (!file.exists(gtf_file)) {
    stop("GRCm39 GTF not found: ", gtf_file)
  }

  suppressPackageStartupMessages({
    library(BSgenome.Mmusculus.UCSC.mm39)
    library(GenomicRanges)
  })

  message("Building custom ArchR mm39 annotations from: ", gtf_file)
  gtf <- rtracklayer::import(gtf_file)
  gtf <- GenomeInfoDb::keepStandardChromosomes(gtf, pruning.mode = "coarse")

  genes <- gtf[gtf$type == "gene"]
  exons <- gtf[gtf$type == "exon"]
  transcripts <- gtf[gtf$type == "transcript"]
  if (length(transcripts) == 0) {
    transcripts <- genes
  }

  gene_symbol <- as.character(mcols(genes)$gene_name)
  gene_symbol[is.na(gene_symbol) | gene_symbol == ""] <- as.character(mcols(genes)$gene_id)[is.na(gene_symbol) | gene_symbol == ""]
  gene_id_to_symbol <- setNames(gene_symbol, as.character(mcols(genes)$gene_id))

  mcols(genes)$symbol <- gene_symbol
  mcols(exons)$symbol <- gene_id_to_symbol[as.character(mcols(exons)$gene_id)]
  mcols(transcripts)$symbol <- gene_id_to_symbol[as.character(mcols(transcripts)$gene_id)]
  mcols(exons)$symbol[is.na(mcols(exons)$symbol) | mcols(exons)$symbol == ""] <- as.character(mcols(exons)$gene_id)[is.na(mcols(exons)$symbol) | mcols(exons)$symbol == ""]
  mcols(transcripts)$symbol[is.na(mcols(transcripts)$symbol) | mcols(transcripts)$symbol == ""] <- as.character(mcols(transcripts)$gene_id)[is.na(mcols(transcripts)$symbol) | mcols(transcripts)$symbol == ""]

  tss <- unique(resize(transcripts, width = 1, fix = "start"))

  blacklist <- GenomicRanges::GRanges()
  genome_annotation <- createGenomeAnnotation(
    genome = BSgenome.Mmusculus.UCSC.mm39,
    blacklist = blacklist
  )
  gene_annotation <- createGeneAnnotation(
    genes = genes,
    exons = exons,
    TSS = tss
  )

  list(geneAnnotation = gene_annotation, genomeAnnotation = genome_annotation)
}
