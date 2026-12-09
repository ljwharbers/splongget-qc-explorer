# cellqc-explorer

An interactive QC-threshold explorer for single-cell and single-nucleus data: RNA, ATAC, or both (multiome), with
optional spatial positions. Drag a slider for any per-cell QC metric and see live which cells drop out of the
per-metric histograms, the QC scatters, the RNA/ATAC UMAPs and the spatial map. Then copy the thresholds or download
the kept barcodes.

- Works with **RNA only, ATAC only, or both**, with or without spatial positions.
- The page is a **single offline HTML file**. Data is read by your browser and never uploaded.
- Two ways in:
  1. **Your own objects**: Seurat / Signac `.rds`, AnnData `.h5ad` (scanpy, SnapATAC2), or a per-cell `.tsv`/`.csv`
     (e.g. cellranger-arc `per_barcode_metrics.csv`, an ArchR `cellColData` export). Common metric names from these
     tools are recognised automatically; anything else can be added with `--metric`.
  2. **A SPLONGGET pipeline run** (long-read single-nucleus multiome + Trekker; stage 3, optionally stage 4): defaults
     are the thresholds the run used, and the page checks itself against the pipeline's own QC flags.

## Install

Python ≥ 3.8 with `numpy` and `pandas`; `h5py` for `.h5ad`; R with `SeuratObject` (and `Signac`, if your objects
have ChromatinAssays) for `.rds`.

```bash
pip install git+https://github.com/ljwharbers/cellqc-explorer   # or, to develop:
git clone https://github.com/ljwharbers/cellqc-explorer && cd cellqc-explorer
pip install -e .            # or: pip install -e '.[h5ad]'
cellqc --help               # without installing: python -m cellqc --help (from the repo root)
```

## Quick start

```bash
# your own Seurat (RNA) + Signac (ATAC) objects, with spatial coordinates (optional)
cellqc build --sample S1 --rna S1_rna.rds --atac S1_atac.rds \
    --coords S1_coords.txt --mad 5 --out-dir qc_explorer --html

# one multiome Seurat object with both assays
cellqc build --sample S1 --rna S1.rds --atac S1.rds --rna-umap umap.rna --atac-umap umap.atac --html

# RNA only (scanpy .h5ad) / ATAC only (SnapATAC2 .h5ad or a table)
cellqc build --sample S1 --rna S1_rna.h5ad --html
cellqc build --sample S1 --atac S1_atac.h5ad --threshold tsse=6, --threshold n_fragment=5000, --html

# a SPLONGGET pipeline run (reads sample.sh; stage 4 is optional)
cellqc pipeline --config SPLONGGET_pipeline_runs/S1/sample.sh --out-dir qc_explorer --html
```

Each run writes `<out-dir>/<sample>.json` (the **bundle**). With `--html` it also writes `<sample>_qc_explorer.html`, a
copy of the page with the data inlined, which you can open by double-clicking or send to someone.

To look at several samples in one page, open the data-free page and drop the bundles onto it. The page also accepts
several files at once.

```bash
cellqc html --out qc_explorer.html                       # data-free page
cellqc html qc_explorer/*.json --out all_samples.html    # several samples inlined
```

`cellqc inspect <file>` shows what the builder recognises in an object or table: metrics, embeddings, groups and
spatial columns. Run it first on objects you have not used before.

**Memory:** `.rds` files are exported through R once (`readRDS` needs about 2–3× the file size in RAM, e.g. ~10 GB for a
4 GB Signac object). Run that step in a batch job, not on a login node. The export is cached in
`<out-dir>/.cellqc-cache/` (or `--cache-dir`), keyed on the file's full path, size and modification time and on
the reductions asked for. Later runs with other options are fast, and a changed or different object is re-exported.

## Using the page

- **Sliders.** There is one card per metric, with a histogram of kept (blue) and removed (grey) nuclei.
  - Hovering a card highlights the nuclei that fail it, in every plot.
  - Type a value in the boxes to go beyond the slider range; leave a box empty for no limit.
  - Ticks on the histograms are the default thresholds. Dotted lines are the MAD marks (`--mad`, or the pipeline's own
    ±5 MAD bounds).
- **Filter applies** (both modalities only).
  - *RNA + ATAC*: a nucleus is kept if it passes both.
  - *RNA only* / *ATAC only*: only that modality's filters decide.
  - *Nuclei missing a modality*: keep or drop the nuclei that have only RNA or only ATAC.
- **Toggles** drop doublets (a categorical doublet call) or any boolean flag (`--flag`).
- **Spatial positioning.** Shown when the coords carry Trekker-style cluster counts: 0 = unpositioned, 1 = confident,
  2+ = ambiguous.
- **Export** (Thresholds card):
  - `sample.sh` lines (pipeline bundles), or a **preset JSON** that `--preset` reads back.
  - An **R filter** expression on your `meta.data` column names.
  - **Download kept barcodes** (CSV): barcode, kept, per-modality pass, and the criteria each nucleus failed.
- **Missing values.** A nucleus with a missing (NaN) value fails a metric only when that metric has a limit.
- **Embeddings** are fixed; removing nuclei does not re-embed.

## Builder options worth knowing

| Option | What it does |
|---|---|
| `--threshold key=lo,hi` | Default slider position (empty side = no limit), e.g. `--threshold percent.mt=,5`. |
| `--preset file.json` | Adds a preset button. The JSON format is the one the page's *Download preset* writes. |
| `--mad 5` | Draws ±5 scaled-MAD marks on every histogram (on log10 for count metrics). |
| `--metric [rna:\|atac:]col[:label][:log]` | A slider for a column the builder does not recognise. |
| `--group col[:label]` | A categorical column for *Colour by*. Common ones (seurat_clusters, leiden, Phase, CellTypist…) are found automatically. |
| `--flag col[:label]` | A boolean column becomes a "drop" toggle. |
| `--doublet-col col --doublet-levels doublet` | Doublet toggle. `doublet_class` / `scDblFinder.class` are found automatically. |
| `--reference col[:label]` | Your own QC verdict (TRUE = failed). The page says whether the sliders flag the same nuclei. |
| `--rna-umap NAME` / `--atac-umap NAME` | Reduction (`.rds`) or obsm key (`.h5ad`), or `COL1,COL2`, or `none`. |
| `--coords FILE` | Any barcode,x,y table, or a Trekker `coords_<S>.txt` (`cell_bc x_um y_um number_clusters`). |
| `--no-flip-y` | Keeps the y axis as is. By default y is negated, as the SPLONGGET stage-3 overlays do. |
| `--strip-suffix='-1$'` (with `=`), `--atac-barcode-map map.tsv` | Brings RNA and ATAC barcodes into one space. |
| `--rscript 'micromamba run -n r Rscript'` | How to call R (or set `CELLQC_RSCRIPT`). |

Recognised metric names are listed in `cellqc/catalog.py`. They cover:
- Seurat / Signac: `nCount_RNA`, `nFeature_RNA`, `percent.mt`, `TSS.enrichment`, `nucleosome_signal`,
  `pct_reads_in_peaks`, …;
- SPLONGGET extras: `fragments`, `top20_pct`, `percent.malat1`, `doublet_score`;
- scanpy: `total_counts`, `n_genes_by_counts`, `pct_counts_mt`;
- SnapATAC2: `n_fragment`, `tsse`, `frac_dup`, `frac_mito`;
- ArchR: `nFrags`, `TSSEnrichment`, `FRIP`;
- cellranger-arc per-barcode metrics.

## Gotchas

- **Barcode spaces.** RNA and ATAC are joined on barcode. In SPLONGGET's stage-4 Signac object the cell names are
  already RNA barcodes, so they join directly. Objects keyed on 10x ATAC whitelist barcodes do not join, and neither do
  objects carrying a `-1` suffix or a sample prefix on one side only. The builder warns when few or no barcodes are
  shared: fix it with `--strip-suffix` or `--atac-barcode-map`.
- **Unpositioned nuclei.** In SPLONGGET objects, `SPATIAL_X`/`SPATIAL_Y` are **0, not NA**, for unpositioned nuclei. The
  builder treats Trekker cluster count 0 (or x = y = 0 without counts) as unpositioned, so they are not piled up at the
  origin.
- **One sample per bundle.** Merged multi-sample objects have duplicated barcodes: subset per sample first.
- **Cell-type dependence.** TSS enrichment, FRiP and nucleosome signal depend on cell type in SPLONGGET's ATAC-like
  DNA reads. Colour by a cell-type group before tightening them.
- **Pipeline route.**
  - Defaults are parsed from `03_cdna/export/<S>_RNA_QC_summary.txt` and `04_atac/qc/atac_qc_summary.txt`.
  - `top20_pct` uses the exact ±5 scaled-MAD bound, recomputed from the data, because the summary rounds it.
  - The run's `QC_outlier` / `QC_outlier_step1` / `ATAC_QC_outlier` are the reference flags. At the defaults the page
    should report "same nuclei as pipeline".

## Bundle format (schema 2)

One JSON per sample:

```
schema: 2, sample, n, title, pipeline, note, builder, sources{}, modalities{rna, atac}, counts{}
barcodes: [n strings]
cols: {name: {t: "f32", b64} | {t: "cat", levels: [...], b64}}   # float32 little-endian / uint8 codes (255 = NA), base64
    has_rna, has_atac (0/1), spatial_x, spatial_y (NaN = unpositioned), n_sp_clusters (optional), metric and group columns
metrics:    [{key, src, mod, label, log, short?, knob?: [lo_name, hi_name], knobNote?}]
toggles:    [{key, mod, col, src, label, def, match: "flag" | {levels: [...]}}]
embeddings: [{title, sub, x, y, mod}]        qc_panels: [{title, sub, x, y, xlog, ylog, mod}]
groups:     [{col, src, label, mod}]         spatial: null | {title, sub, unit, has_clusters, src_clusters}
references: [{mod, col, src, label, when: {toggle: bool}, count}]
defaults:   {metric: [lo, hi]}               mad: {metric: [lo, hi]}
presets:    [{name, title?, thresholds: {metric: [lo, hi]}, toggles: {key: bool}, pos?, mode?, missing?}]
```

The page also reads the original schema-1 bundles of the first Cell QC Explorer (no `schema` field).

## Development

```bash
python tests/make_fixtures.py   # synthetic inputs of every shape -> bundles via the CLI + numpy verdicts
node tests/verify.js            # the page's own filter core (<script id="qc-core">) must reproduce them
node tests/verify.js some.json  # smoke-test any bundle
node tests/ui_smoke.js          # runs the UI script against a stub DOM: every sample, mode, toggle, preset, export
node tests/ui_smoke.js a.json b.json   # the same on your own bundles
```

The filter logic lives in `<script id="qc-core">` in `cellqc/viewer/index.html` and is pure JavaScript, so node
runs exactly the code the browser runs. `ui_smoke.js` drives the UI script with a stub DOM, so it catches exceptions
and wrong counts but not layout or drawing: open the page in a browser after any UI change.
