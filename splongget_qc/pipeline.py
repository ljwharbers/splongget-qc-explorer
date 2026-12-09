"""SPLONGGET pipeline run -> bundle (route a).

Inputs, all under the run's OUTPUT_ROOT (SPLONGGET_pipeline_runs/<S>/ by default):
  RNA     03_cdna/export/<S>_RNA_sobj_norm_CCreg_celltypist-input-ALLCELLS.h5ad   (stage 3; obs + obsm "UMAP")
          03_cdna/export/<S>_RNA_sobj_norm_CCreg_celltypist_<res>_labels-ALLCELLS-<model>.csv  (optional)
          03_cdna/export/<S>_RNA_QC_summary.txt                                       (thresholds the run used)
  ATAC    04_atac/qc/<S>_DNA_QC_atac_processed.rds                                    (stage 4.3; Signac, via R)
          04_atac/qc/atac_qc_summary.txt
  spatial 02_trekker/trekker_out/*/*/output/coords_<S>.txt                            (the file stage 3 reads)
Stage 4 absent -> RNA-only bundle. Stage 4.2/4.3 needs stage 3, so a pipeline run never gives ATAC only.

Defaults are the thresholds the run actually used (parsed from the QC summaries); the run's own QC_outlier,
QC_outlier_step1 and ATAC_QC_outlier ship as reference flags so the page can show "same nuclei as pipeline".
"""
import glob
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from . import bundle as B
from . import readers, spatial
from .readers import log

KNOBS = {
    "nCount_RNA": ["CDNA_QC_MIN_COUNTS", "CDNA_QC_MAX_COUNTS"],
    "nFeature_RNA": ["CDNA_QC_MIN_GENES", "CDNA_QC_MAX_GENES"],
    "percent.mt": [None, "CDNA_QC_MAX_PERCENT_MT"],
    "percent.ribo": [None, "CDNA_QC_MAX_PERCENT_RIBO"],
    "fragments": ["ATAC_QC_MIN_FRAGMENTS", None],
    "nCount_ATAC": ["ATAC_QC_MIN_COUNTS", "ATAC_QC_MAX_COUNTS"],
    "pct_reads_in_peaks": ["ATAC_QC_MIN_FRIP", None],
    "TSS.enrichment": ["ATAC_QC_MIN_TSS", None],
    "nucleosome_signal": [None, "ATAC_QC_MAX_NUCLEOSOME"],
}
NOTES = {"top20_pct": "±5 MAD in the pipeline, not a config knob"}


# ---------------------------------------------------------------- config
def load_cfg(config=None, run_dir=None, sample=None, pipeline_dir=None):
    """Resolved config as a dict. With --config, the pipeline's own loader (lib/splonget_config.py) is used when the
    pipeline scripts can be found; otherwise the standard layout under the run directory is assumed."""
    if config:
        config = Path(config).resolve()
        cands = [Path(pipeline_dir)] if pipeline_dir else []
        import os
        if os.environ.get("SPLONGGET_SCRIPTS"):
            cands.append(Path(os.environ["SPLONGGET_SCRIPTS"]))
        # SPLONGGET_pipeline_runs/<S>/sample.sh -> ../../scripts/SPLONGGET_pipeline (the lab layout)
        cands.append(config.parent.parent.parent / "scripts" / "SPLONGGET_pipeline")
        for c in cands:
            if (c / "lib" / "splonget_config.py").is_file():
                sys.path.insert(0, str(c / "lib"))
                from splonget_config import load_config  # noqa: E402
                cfg = load_config(str(config), quiet=True)
                log(f"config {config} resolved with {c}/lib/splonget_config.py")
                return cfg
        log(f"pipeline scripts not found (give --pipeline-dir or set SPLONGGET_SCRIPTS); reading SAMPLE from {config} "
            "and assuming the standard layout next to it")
        txt = config.read_text()
        m = re.search(r'^\s*SAMPLE\s*=\s*"?([^"\s#]+)"?', txt, re.M)
        if not m:
            raise SystemExit(f"{config}: no SAMPLE= line")
        cfg = {"SAMPLE": m.group(1), "OUTPUT_ROOT": str(config.parent)}
        for k, v in re.findall(r'^\s*([A-Z][A-Z0-9_]*)\s*=\s*"?([^"\n#]*?)"?\s*(?:#.*)?$', txt, re.M):
            cfg.setdefault(k, v)
        return cfg
    if not run_dir:
        raise SystemExit("give --config <run>/sample.sh or --run-dir <run> [--sample S]")
    run_dir = Path(run_dir).resolve()
    return {"SAMPLE": sample or run_dir.name, "OUTPUT_ROOT": str(run_dir)}


def paths(cfg):
    S, root = cfg["SAMPLE"], Path(cfg["OUTPUT_ROOT"])
    exp = root / "03_cdna" / "export"
    p = {
        "rna_h5ad": cfg.get("CDNA_CELLTYPIST_H5AD") or str(exp / f"{S}_RNA_sobj_norm_CCreg_celltypist-input-ALLCELLS.h5ad"),
        "rna_summary": str(exp / f"{S}_RNA_QC_summary.txt"),
        "labels": cfg.get("CELLTYPIST_LABELS_CSV") or "",
        "atac_rds": cfg.get("ATAC_QC_RDS") or str(root / "04_atac" / "qc" / f"{S}_DNA_QC_atac_processed.rds"),
        "atac_summary": str(root / "04_atac" / "qc" / "atac_qc_summary.txt"),
        "coords": cfg.get("TREKKER_COORDS_FILE") or "",
    }
    if not p["labels"] or not Path(p["labels"]).is_file():
        g = sorted(glob.glob(str(exp / f"{S}_RNA_sobj_norm_CCreg_celltypist_*_labels-ALLCELLS-*.csv")))
        p["labels"] = g[0] if len(g) == 1 else ""
    if not p["coords"] or not Path(p["coords"]).is_file():
        g = glob.glob(str(root / "02_trekker" / "trekker_out" / "*" / "*" / "output" / f"coords_{S}.txt"))
        p["coords"] = g[0] if len(g) == 1 else ""
        if len(g) > 1:
            log(f"several Trekker coords files ({len(g)}); set TREKKER_COORDS_FILE or pass --coords")
    return p


# ---------------------------------------------------------------- QC summaries
def _num(v):
    v = v.strip()
    return None if v.upper() in ("NA", "NONE", "", "INF", "-INF") else float(v)


def parse_rna_summary(path):
    txt = open(path).read()
    man, mad = {}, {}
    for key in ["nFeature_RNA", "nCount_RNA", "percent.mt", "percent.ribo"]:
        m = re.search(rf"^{re.escape(key)}\s*: lower=(\S+), upper=(\S+)\s*$", txt, re.M)
        if m:
            man[key] = [_num(m.group(1)), _num(m.group(2))]
    for key, pat in [("nFeature_RNA", r"nFeature_RNA \(orig scale\): lower=(\S+), upper=(\S+)"),
                     ("nCount_RNA", r"nCount_RNA\s+\(orig scale\): lower=(\S+), upper=(\S+)"),
                     ("top20_pct", r"top20_pct\s+\(±5 MAD\)\s*: lower=(\S+), upper=(\S+)")]:
        m = re.search(pat, txt)
        if m:
            mad[key] = [_num(m.group(1)), _num(m.group(2))]
    for key, pat, side in [("percent.mt", r"percent\.mt\s+\(>5 MAD\)\s*: upper=(\S+)", 1),
                           ("percent.ribo", r"percent\.ribo\s+\(>5 MAD\)\s*: upper=(\S+)", 1),
                           ("percent.malat1", r"percent\.malat1\s+\(<5 MAD\)\s*: lower=(\S+)", 0)]:
        m = re.search(pat, txt)
        if m:
            b = [None, None]
            b[side] = _num(m.group(1))
            mad[key] = b
    if not man:
        log(f"{path}: no manual thresholds parsed (summary format changed?)")
    return man, mad


def parse_atac_summary(path):
    txt = open(path).read()
    out = {}
    for key in ["fragments", "nCount_ATAC", "pct_reads_in_peaks", "nucleosome_signal", "TSS.enrichment"]:
        m = re.search(rf"^\s+{re.escape(key)}\s+lower=(\S+)\s+upper=(\S+)\s*$", txt, re.M)
        if m:
            out[key] = [_num(m.group(1)), _num(m.group(2))]
    if not out:
        log(f"{path}: no thresholds parsed (summary format changed?)")
    return out


# ---------------------------------------------------------------- build
def build(cfg, rscript="Rscript", cache_dir=None, coords=None, no_atac=False, atac_table=None, presets=(), note=None, flip_y=True):
    S = cfg["SAMPLE"]
    p = paths(cfg)
    res = cfg.get("CDNA_CLUSTER_RESOLUTION") or "SCT_snn_res.1.6"

    # --- RNA (stage 3)
    if not Path(p["rna_h5ad"]).is_file():
        raise SystemExit(f"stage-3 output missing: {p['rna_h5ad']} (run stage 3 first; the explorer needs at least the RNA arm)")
    rna = readers.read_h5ad(p["rna_h5ad"])
    if p["labels"]:
        lab = pd.read_csv(p["labels"], index_col=0)
        if "majority_voting" in lab.columns:
            rna["celltypist"] = lab.reindex(rna.index)["majority_voting"].values
    rna_emb = readers.pick_embedding(rna, "rna", "UMAP" if "emb:UMAP:1" in rna.columns else None)

    # --- ATAC (stage 4.3)
    atac = None
    if atac_table:
        atac = readers.read_table(atac_table, barcode_col="barcode")
    elif not no_atac and Path(p["atac_rds"]).is_file():
        atac = readers.read_rds(p["atac_rds"], rscript=rscript, cache_dir=cache_dir)
    elif not no_atac:
        log(f"no stage-4 object ({p['atac_rds']}); building an RNA-only bundle")
    atac_emb = readers.pick_embedding(atac, "atac") if atac is not None else None
    if atac is not None:
        n_in = int(atac.index.isin(rna.index).sum())
        log(f"ATAC nuclei in the RNA object's barcode space: {n_in} of {len(atac)} (the Signac rownames are RNA barcodes)")

    # --- defaults, MAD marks, knobs
    defaults, mad = {}, {}
    if Path(p["rna_summary"]).is_file():
        man, mad = parse_rna_summary(p["rna_summary"])
        defaults.update(man)
        if "top20_pct" in rna.columns:
            # outlier_top20 is a ±5 scaled-MAD flag; recompute the bound exactly (the summary rounds it)
            t20 = B.scaled_mad_bounds(rna["top20_pct"], 5)
            x = pd.to_numeric(rna["top20_pct"], errors="coerce")
            n_t20 = int(((x < t20[0]) | (x > t20[1])).sum())
            if "outlier_top20" in rna.columns and n_t20 != int(np.nansum(B.boolcol(rna["outlier_top20"]))):
                log("WARNING: the recomputed top20 MAD bound does not reproduce outlier_top20; using the summary's rounded bound")
                t20 = mad.get("top20_pct", [None, None])
            defaults["top20_pct"] = t20
    else:
        log(f"no {p['rna_summary']}: no RNA defaults")
    if atac is not None:
        if Path(p["atac_summary"]).is_file():
            defaults.update(parse_atac_summary(p["atac_summary"]))
        else:
            log(f"no {p['atac_summary']}: no ATAC defaults")
    overrides = {k: {"knob": v} for k, v in KNOBS.items()}
    for k, v in NOTES.items():
        overrides.setdefault(k, {})["knobNote"] = v

    # --- groups / toggles / references (same column names as the lab bundles)
    groups = [("celltypist", "rna", "celltypist", "CellTypist label"), ("rna_cluster", "rna", res, f"RNA cluster ({res})"),
              ("phase", "rna", "Phase", "Cell-cycle phase"), ("doublet_class", "rna", "doublet_class", "scDblFinder class")]
    if atac is not None:
        groups.insert(2, ("atac_cluster", "atac", "seurat_clusters", "ATAC cluster"))
        if "pseudobulk_group" in atac.columns:
            groups.append(("pseudobulk_group", "atac", "pseudobulk_group", "ATAC pseudobulk group"))
    toggles = [
        {"key": "malat1", "mod": "rna", "col": "outlier_malat1_sct", "bundle_col": "malat1_sct_flag", "match": "flag",
         "label": "Drop low-MALAT1 nuclei (SCT flag)", "def": True},
        {"key": "doublet", "mod": "rna", "col": "doublet_class", "bundle_col": "doublet_class", "match": {"levels": ["doublet"]},
         "label": "Drop scDblFinder doublets", "def": False},
    ]
    refs = [{"mod": "rna", "col": "QC_outlier", "bundle_col": "pipe_rna", "label": "QC_outlier", "when": {"malat1": True}},
            {"mod": "rna", "col": "QC_outlier_step1", "bundle_col": "pipe_rna_step1", "label": "QC_outlier_step1", "when": {"malat1": False}},
            {"mod": "atac", "col": "ATAC_QC_outlier", "bundle_col": "pipe_atac", "label": "ATAC_QC_outlier"}]

    # --- spatial: the Trekker coords file stage 3 reads (y negated as in the stage-3 overlays)
    sp = None
    cf = coords or p["coords"]
    if cf:
        sp = spatial.read_coords(cf, flip_y=flip_y)
        ok = rna.index.intersection(sp.index)
        if "SPATIAL_X" in rna.columns and len(ok):
            pos = sp.loc[ok, "n_clusters"] >= 1 if "n_clusters" in sp.columns else pd.Series(True, index=ok)
            ok = pos[pos].index
            if not np.allclose(sp.loc[ok, "x"].values, pd.to_numeric(rna.loc[ok, "SPATIAL_X"]).values, equal_nan=True):
                log("WARNING: the coords file's x differs from the RNA object's SPATIAL_X (another Trekker run?)")
    else:
        sp = spatial.from_metadata(rna, flip_y=flip_y)
        if sp is None:
            log("no Trekker coords file found; bundle without spatial positions")

    excl = []
    return B.make_bundle(
        S, rna, atac, rna_emb=rna_emb, atac_emb=atac_emb, spatial=sp,
        spatial_spec={"title": "Trekker tile", "sub": "µm, positioned nuclei" + (", y as in stage-3 overlays" if flip_y else ""),
                      "unit": "um", "src_clusters": "number_sp_clusters"},
        metric_overrides=overrides, groups=groups, toggles=toggles, refs=refs, defaults=defaults, mad=mad,
        presets=presets, pipeline=True, exclude_metrics=excl,
        note=note if note is not None else f"SPLONGGET pipeline run {cfg['OUTPUT_ROOT']}. Defaults are the thresholds this run used.",
        emb_subs={"rna": f"SCT, {res}", "atac": "Signac LSI"},
        sources={"RNA": str(p["rna_h5ad"]), "ATAC": str(atac_table or p["atac_rds"]) if atac is not None else "",
                 "positions": str(cf) if cf else ""},
    )
