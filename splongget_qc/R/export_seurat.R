#!/usr/bin/env Rscript
# Export per-cell metadata and 2-D embeddings from a Seurat / Signac object (or a data.frame) saved as .rds,
# as a gzipped TSV the splongget-qc builder reads. Read-only: the object is never modified or re-saved.
#
# Usage:
#   Rscript export_seurat.R --rds obj.rds --out cells.tsv.gz [--reductions umap,umap.atac] [--list]
#
# Output columns: barcode, every atomic meta.data column, and for each exported reduction
# "emb:<name>:1" and "emb:<name>:2" (the first two dimensions). By default every reduction whose name
# contains "umap", "tsne" or "wnn" is exported. --list prints the reductions and meta.data columns and exits.
#
# Memory: readRDS needs roughly 2-3x the file size (a 4 GB Signac object ~ 10 GB RSS); run it in a job on a
# compute node, not on a login node.

args = commandArgs(trailingOnly = TRUE)
opt = list(rds = NULL, out = NULL, reductions = NULL, list = FALSE)
i = 1
while (i <= length(args)) {
  a = args[i]
  if (a == "--list") { opt$list = TRUE; i = i + 1; next }
  if (!a %in% c("--rds", "--out", "--reductions") || i == length(args)) stop("unknown or incomplete argument: ", a)
  opt[[sub("^--", "", a)]] = args[i + 1]
  i = i + 2
}
if (is.null(opt$rds)) stop("--rds is required")
if (is.null(opt$out) && !opt$list) stop("--out is required (or --list)")

# SeuratObject defines the classes; Signac's ChromatinAssay class is only needed if it is installed.
have_so = requireNamespace("SeuratObject", quietly = TRUE)
suppressPackageStartupMessages(suppressWarnings({
  if (have_so) library(SeuratObject)
  if (requireNamespace("Signac", quietly = TRUE)) library(Signac)
  invisible(NULL)
}))

t0 = Sys.time()
message("reading ", opt$rds)
obj = readRDS(opt$rds)
message("read in ", round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), " s; class ", paste(class(obj), collapse = "/"))

if (is.data.frame(obj)) {
  md = obj
  emb = list()
} else if (methods::is(obj, "Seurat")) {
  if (!have_so) stop("this is a Seurat object; install SeuratObject to read it")
  md = obj@meta.data
  emb = list()
  for (r in names(obj@reductions)) {
    e = obj@reductions[[r]]@cell.embeddings
    if (ncol(e) >= 2) emb[[r]] = e[, 1:2, drop = FALSE]
  }
} else {
  stop("unsupported object class: ", paste(class(obj), collapse = "/"),
       ". Save a Seurat/Signac object, or a data.frame with cell barcodes as rownames.")
}

if (opt$list) {
  cat("cells:", nrow(md), "\n")
  cat("reductions:", if (length(emb)) paste(names(emb), collapse = ", ") else "(none)", "\n")
  cat("meta.data columns:\n"); print(colnames(md))
  quit(save = "no", status = 0)
}

want = if (!is.null(opt$reductions)) strsplit(opt$reductions, ",")[[1]] else grep("umap|tsne|wnn", names(emb), value = TRUE, ignore.case = TRUE)
miss = setdiff(want, names(emb))
if (length(miss)) stop("reduction(s) not in the object: ", paste(miss, collapse = ", "), ". Available: ", paste(names(emb), collapse = ", "))

# atomic columns only; factors as character, logicals as TRUE/FALSE
keep = vapply(md, function(x) is.atomic(x) && is.null(dim(x)), logical(1))
if (any(!keep)) message("skipping non-atomic meta.data columns: ", paste(colnames(md)[!keep], collapse = ", "))
out = data.frame(barcode = rownames(md), stringsAsFactors = FALSE)
for (j in colnames(md)[keep]) {
  x = md[[j]]
  if (is.factor(x)) x = as.character(x)
  out[[j]] = x
}
for (r in want) {
  e = emb[[r]]
  stopifnot(all(rownames(e) %in% out$barcode))
  m = match(out$barcode, rownames(e))
  out[[paste0("emb:", r, ":1")]] = unname(e[m, 1])
  out[[paste0("emb:", r, ":2")]] = unname(e[m, 2])
}

tmp = paste0(opt$out, ".tmp")
con = gzfile(tmp, "w")
write.table(out, con, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
close(con)
invisible(file.rename(tmp, opt$out))
message("wrote ", opt$out, ": ", nrow(out), " cells, ", ncol(out) - 1, " columns (", length(want), " embeddings: ", paste(want, collapse = ", "), ")")
