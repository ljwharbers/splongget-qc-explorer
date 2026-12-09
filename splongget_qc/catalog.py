"""Known per-cell QC metric names -> modality, label, log scale.

Covers SPLONGGET stage 3/4 (Seurat + Signac), Seurat/Signac defaults, cellranger(-arc) per_barcode_metrics,
scanpy calculate_qc_metrics, SnapATAC2 and ArchR. A column is offered as a slider only if its name is here or
it is passed with --metric. Names are matched exactly (case-sensitive), as they appear in meta.data / obs.
"""

# name: (modality, label, log-scale, short axis label)
METRICS = {
    # --- RNA: Seurat / SPLONGGET stage 3
    "nCount_RNA": ("rna", "UMIs per nucleus", True, "UMIs"),
    "nFeature_RNA": ("rna", "Genes per nucleus", True, "genes"),
    "percent.mt": ("rna", "Mitochondrial UMIs (%)", False, "% mito"),
    "percent.mito": ("rna", "Mitochondrial UMIs (%)", False, "% mito"),
    "percent_mito": ("rna", "Mitochondrial UMIs (%)", False, "% mito"),
    "percent.ribo": ("rna", "Ribosomal UMIs (%)", False, "% ribo"),
    "top20_pct": ("rna", "UMIs in top 20 genes (%)", False, "% top-20"),
    "percent.malat1": ("rna", "MALAT1 UMIs (%)", False, "% MALAT1"),
    "log10GenesPerUMI": ("rna", "Complexity (log10 genes / log10 UMIs)", False, "complexity"),
    "doublet_score": ("rna", "Doublet score", False, "doublet score"),
    "scDblFinder.score": ("rna", "scDblFinder doublet score", False, "doublet score"),
    "doublet_scores": ("rna", "Doublet score (scrublet)", False, "doublet score"),
    # --- RNA: scanpy
    "total_counts": ("rna", "UMIs per nucleus", True, "UMIs"),
    "n_genes_by_counts": ("rna", "Genes per nucleus", True, "genes"),
    "n_counts": ("rna", "UMIs per nucleus", True, "UMIs"),
    "n_genes": ("rna", "Genes per nucleus", True, "genes"),
    "pct_counts_mt": ("rna", "Mitochondrial UMIs (%)", False, "% mito"),
    "pct_counts_ribo": ("rna", "Ribosomal UMIs (%)", False, "% ribo"),
    "pct_counts_in_top_20_genes": ("rna", "UMIs in top 20 genes (%)", False, "% top-20"),
    # --- RNA: cellranger-arc per_barcode_metrics
    "gex_umis_count": ("rna", "UMIs per nucleus", True, "UMIs"),
    # --- ATAC: Signac / SPLONGGET stage 4
    "fragments": ("atac", "Fragments per nucleus", True, "fragments"),
    "nCount_ATAC": ("atac", "Fragments in peaks", True, "in-peak fragments"),
    "nFeature_ATAC": ("atac", "Peaks with a fragment", True, "peaks"),
    "pct_reads_in_peaks": ("atac", "FRiP (%)", False, "FRiP %"),
    "TSS.enrichment": ("atac", "TSS enrichment", False, "TSSe"),
    "nucleosome_signal": ("atac", "Nucleosome signal", False, "nucleosome signal"),
    "blacklist_ratio": ("atac", "Blacklist ratio", False, "blacklist ratio"),
    "passed_filters": ("atac", "Fragments per nucleus (cellranger)", True, "fragments"),
    "peak_region_fragments": ("atac", "Fragments in peaks (cellranger)", True, "in-peak fragments"),
    "atac_fragments": ("atac", "Fragments per nucleus (cellranger-arc)", True, "fragments"),
    "atac_peak_region_fragments": ("atac", "Fragments in peaks (cellranger-arc)", True, "in-peak fragments"),
    # --- ATAC: SnapATAC2
    "n_fragment": ("atac", "Fragments per nucleus", True, "fragments"),
    "tsse": ("atac", "TSS enrichment (SnapATAC2)", False, "TSSe"),
    "frac_dup": ("atac", "Duplicate fragments (fraction)", False, "dup fraction"),
    "frac_mito": ("atac", "Mitochondrial fragments (fraction)", False, "mito fraction"),
    "frip": ("atac", "FRiP (fraction)", False, "FRiP"),
    # --- ATAC: ArchR
    "nFrags": ("atac", "Fragments per nucleus", True, "fragments"),
    "TSSEnrichment": ("atac", "TSS enrichment (ArchR)", False, "TSSe"),
    "FRIP": ("atac", "FRiP (fraction)", False, "FRiP"),
    "NucleosomeRatio": ("atac", "Nucleosome ratio (ArchR)", False, "nucleosome ratio"),
    "BlacklistRatio": ("atac", "Blacklist ratio (ArchR)", False, "blacklist ratio"),
    "DoubletEnrichment": ("atac", "Doublet enrichment (ArchR)", False, "doublet enrichment"),
}

# per-modality metric roles, used to pick default QC scatter panels (first name present wins)
ROLES = {
    "rna_counts": ["nCount_RNA", "total_counts", "n_counts", "gex_umis_count"],
    "rna_genes": ["nFeature_RNA", "n_genes_by_counts", "n_genes"],
    "rna_mito": ["percent.mt", "percent.mito", "percent_mito", "pct_counts_mt"],
    "atac_frags": ["fragments", "atac_fragments", "passed_filters", "n_fragment", "nFrags"],
    "atac_tss": ["TSS.enrichment", "tsse", "TSSEnrichment"],
    "atac_peaks": ["nCount_ATAC", "atac_peak_region_fragments", "peak_region_fragments"],
    "atac_frip": ["pct_reads_in_peaks", "frip", "FRIP"],
}

# categorical columns offered for colouring when present (in this order); more with --group
GROUPS = [
    ("celltypist", "CellTypist label"), ("majority_voting", "CellTypist majority vote"), ("predicted_labels", "CellTypist label"),
    ("predicted.celltype", "Predicted cell type"), ("predicted.celltype.l2", "Predicted cell type (l2)"),
    ("cell_type", "Cell type"), ("celltype", "Cell type"),
    ("seurat_clusters", "Seurat clusters"), ("leiden", "Leiden"), ("louvain", "Louvain"), ("Clusters", "ArchR clusters"),
    ("Phase", "Cell-cycle phase"), ("phase", "Cell-cycle phase"),
    ("doublet_class", "Doublet class"), ("scDblFinder.class", "scDblFinder class"), ("predicted_doublet", "Predicted doublet"),
]

# categorical doublet calls -> "Drop doublets" toggle (level values that mean doublet)
DOUBLET_CLASS = [("doublet_class", ["doublet"]), ("scDblFinder.class", ["doublet"]),
                 ("predicted_doublet", ["True", "TRUE", "1"])]

# embeddings: preferred reduction / obsm names per modality (first present wins; matched case-insensitively)
EMBEDDINGS = {
    "rna": ["umap.rna", "rna.umap", "umap_rna", "rna_umap", "rnaumap", "x_umap_rna", "umap", "x_umap", "ref.umap",
            "wnn.umap", "wnnumap", "umap.wnn", "x_umap_wnn"],
    "atac": ["umap.atac", "atac.umap", "umap_atac", "atac_umap", "atacumap", "x_umap_atac", "umap", "x_umap", "umap_lsi",
             "wnn.umap", "wnnumap", "umap.wnn", "x_umap_wnn"],
}
