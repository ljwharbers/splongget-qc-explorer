"""splongget-qc: build QC explorer bundles and pages.

  splongget-qc pipeline --config SPLONGGET_pipeline_runs/<S>/sample.sh [--out-dir D] [--html]
  splongget-qc build    --sample S [--rna X] [--atac Y] [--coords trekker.txt] [--html]   (X, Y: .rds / .h5ad / .tsv / .csv)
  splongget-qc html     [bundle.json ...] --out page.html     (no bundles = the data-free page)
  splongget-qc validate bundle.json ...
  splongget-qc inspect  X                                      (list columns / embeddings the builder sees)
"""
import argparse
import json
import re
import sys
from pathlib import Path

import pandas as pd

from . import __version__
from . import bundle as B
from . import catalog, readers, spatial
from .readers import log


def _bounds(s):
    """'lo,hi' with empty / NA / none = no limit."""
    parts = s.split(",")
    if len(parts) != 2:
        raise argparse.ArgumentTypeError(f"expected lo,hi (empty side = no limit), got '{s}'")
    f = lambda v: None if v.strip().lower() in ("", "na", "none", "null", "inf", "-inf") else float(v)  # noqa: E731
    return [f(parts[0]), f(parts[1])]


def _threshold(s):
    if "=" not in s:
        raise argparse.ArgumentTypeError(f"expected key=lo,hi, got '{s}'")
    k, v = s.split("=", 1)
    return k, _bounds(v)


def _load_presets(paths):
    out = []
    for p in paths or []:
        d = json.load(open(p))
        for q in (d if isinstance(d, list) else [d]):
            q.setdefault("name", Path(p).stem)
            out.append(q)
    return out


def _parse_metric(s, frames):
    # [rna:|atac:]col[:label][:log]
    parts = s.split(":")
    mod = None
    if parts[0] in ("rna", "atac"):
        mod, parts = parts[0], parts[1:]
    col, label, lg = parts[0], None, False
    for x in parts[1:]:
        if x == "log":
            lg = True
        elif x:
            label = x
    if mod is None:
        hits = [m for m, f in frames.items() if f is not None and col in f.columns]
        if not hits:
            raise SystemExit(f"--metric {col}: not in any input table")
        if len(hits) > 1 and frames["rna"] is not frames["atac"]:
            raise SystemExit(f"--metric {col}: in both the RNA and ATAC tables; write rna:{col} or atac:{col}")
        mod = hits[0]
    return mod, col, label, lg


def _parse_group(s, frames):
    parts = s.split(":")
    mod = None
    if parts[0] in ("rna", "atac"):
        mod, parts = parts[0], parts[1:]
    col, label = parts[0], (parts[1] if len(parts) > 1 and parts[1] else parts[0])
    if mod is None:
        mod = next((m for m in ("rna", "atac") if frames[m] is not None and col in frames[m].columns), None)
        if mod is None:
            raise SystemExit(f"--group {col}: not in any input table")
    return (col, mod, col, label)


def _strip(df, pat):
    if df is None or not pat:
        return df
    df = df.copy()
    df.index = df.index.str.replace(pat, "", regex=True)
    if df.index.has_duplicates:
        raise SystemExit(f"--strip-suffix '{pat}' made barcodes collide")
    return df


def _out_paths(args, sample):
    od = Path(args.out_dir)
    return od / f"{sample}.json", od / f"{sample}_qc_explorer.html"


def cmd_build(args):
    if not args.rna and not args.atac:
        raise SystemExit("give --rna and/or --atac")
    rs = readers.resolve_rscript(args.rscript)
    cache = args.cache_dir or str(Path(args.out_dir) / ".splongget-qc-cache")
    loaded = {}

    def load(p):
        if p not in loaded:
            loaded[p] = readers.read_any(p, rscript=rs, cache_dir=cache, barcode_col=args.barcode_col)
        return loaded[p]
    rna = load(args.rna) if args.rna else None
    atac = load(args.atac) if args.atac else None
    rna, atac = _strip(rna, args.strip_suffix), (_strip(atac, args.strip_suffix) if atac is not rna else None)
    if args.atac and atac is None:
        atac = rna
    if args.atac_barcode_map:
        m = pd.read_csv(args.atac_barcode_map, sep=None, engine="python", header=None, dtype=str)
        if m.iloc[0, 0].lower() in ("atac", "atac_barcode", "dna", "from"):
            m = m.iloc[1:]
        mp = dict(zip(m.iloc[:, 0], m.iloc[:, 1]))
        atac = atac.copy()
        new = atac.index.map(lambda b: mp.get(b, b))
        log(f"--atac-barcode-map: translated {int((new != atac.index).sum())} of {len(atac)} ATAC barcodes")
        atac.index = new
        if atac.index.has_duplicates:
            raise SystemExit(f"--atac-barcode-map maps {int(atac.index.duplicated().sum())} ATAC barcodes onto barcodes already used")
    frames = {"rna": rna, "atac": atac}
    rna_emb = readers.pick_embedding(rna, "rna", args.rna_umap) if rna is not None and args.rna_umap != "none" else None
    atac_emb = readers.pick_embedding(atac, "atac", args.atac_umap) if atac is not None and args.atac_umap != "none" else None
    if rna is not None and rna_emb is None and args.rna_umap != "none":
        log(f"no RNA embedding picked; available: {', '.join(readers.embeddings(rna)) or '(none)'} (use --rna-umap)")
    if atac is not None and atac_emb is None and args.atac_umap != "none":
        log(f"no ATAC embedding picked; available: {', '.join(readers.embeddings(atac)) or '(none)'} (use --atac-umap)")

    sp = None
    if args.coords:
        sp = spatial.read_coords(args.coords, flip_y=not args.no_flip_y)
    elif not args.no_spatial:
        sp = spatial.from_metadata(rna, flip_y=not args.no_flip_y) if rna is not None else None
        if sp is None and atac is not None:
            sp = spatial.from_metadata(atac, flip_y=not args.no_flip_y)

    extra = [_parse_metric(m, frames) for m in args.metric]
    groups = None
    extra_groups = [_parse_group(g, frames) for g in args.group]
    toggles = None
    tl = []
    for f in args.flag:
        mod, col, label, _ = _parse_metric(f, frames)
        tl.append({"key": re.sub(r"\W", "_", col), "mod": mod, "col": col, "label": label or f"Drop {col}", "def": False, "match": "flag"})
    if args.doublet_col:
        mod, col, _, _ = _parse_metric(args.doublet_col, frames)
        lv = args.doublet_levels.split(",")
        tl.append({"key": "doublet", "mod": mod, "col": col, "label": f"Drop doublets ({col})", "def": False, "match": {"levels": lv}})
    if tl or args.no_doublet_toggle:
        toggles = tl
    refs = []
    for r in args.reference:
        mod, col, label, _ = _parse_metric(r, frames)
        refs.append({"mod": mod, "col": col, "label": label or col})

    defaults = dict(args.threshold)
    b = B.make_bundle(
        args.sample, rna, atac, rna_emb=rna_emb, atac_emb=atac_emb, spatial=sp,
        spatial_spec={"title": args.spatial_title, "sub": "µm, positioned nuclei" if args.spatial_unit == "um" else "", "unit": args.spatial_unit,
                      "src_clusters": "number_clusters"},
        extra_metrics=extra, groups=groups, extra_groups=extra_groups, toggles=toggles, refs=refs, defaults=defaults,
        mad_n=args.mad, presets=_load_presets(args.preset), title=args.title, note=args.note or "",
        exclude_metrics=set(args.exclude_metric),
        sources={"RNA": args.rna or "", "ATAC": args.atac or "", "positions": args.coords or ""},
    )
    jp, hp = _out_paths(args, args.sample)
    B.write_bundle(b, jp)
    if args.html:
        B.write_html(hp, [b])


def cmd_pipeline(args):
    from . import pipeline
    cfg = pipeline.load_cfg(args.config, args.run_dir, args.sample, args.pipeline_dir)
    S = cfg["SAMPLE"]
    cache = args.cache_dir or str(Path(args.out_dir) / ".splongget-qc-cache")
    b = pipeline.build(cfg, rscript=readers.resolve_rscript(args.rscript), cache_dir=cache, coords=args.coords,
                       no_atac=args.no_atac, atac_table=args.atac_table, presets=_load_presets(args.preset),
                       note=args.note, flip_y=not args.no_flip_y)
    jp, hp = _out_paths(args, S)
    B.write_bundle(b, jp)
    if args.html:
        B.write_html(hp, [b])


def cmd_html(args):
    bs = [B.load_bundle(p) for p in args.bundles]
    B.write_html(args.out, bs, args.title)


def cmd_validate(args):
    bad = 0
    for p in args.bundles:
        try:
            b = B.load_bundle(p)
            mods = "+".join(m.upper() for m, v in (b.get("modalities") or {"rna": 1, "atac": 1}).items() if v)
            print(f"{p}: OK (schema {b.get('schema', 1)}, {b['sample']}, {b['n']} nuclei, {mods}, "
                  f"{len(b.get('metrics', []))} metrics, spatial {'yes' if b.get('spatial') or b.get('schema') is None else 'no'})")
        except SystemExit as e:
            bad += 1
            print(f"{p}: {e}")
    sys.exit(1 if bad else 0)


def cmd_inspect(args):
    df = readers.read_any(args.path, rscript=readers.resolve_rscript(args.rscript), cache_dir=args.cache_dir or ".splongget-qc-cache",
                          barcode_col=args.barcode_col)
    print(f"{args.path}: {len(df)} cells, {df.shape[1]} columns")
    known = [c for c in df.columns if c in catalog.METRICS]
    print("QC metrics recognised:", ", ".join(f"{c} ({catalog.METRICS[c][0]})" for c in known) or "(none)")
    print("embeddings:", ", ".join(readers.embeddings(df)) or "(none)")
    for mod in ("rna", "atac"):
        e = readers.pick_embedding(df, mod)
        print(f"  default {mod.upper()} embedding: {e[0] if e else '(none)'}")
    print("groups recognised:", ", ".join(c for c, _ in catalog.GROUPS if c in df.columns) or "(none)")
    sp = [c for c in ("SPATIAL_X", "SPATIAL_Y", "number_sp_clusters", "x_um", "y_um") if c in df.columns]
    print("spatial columns:", ", ".join(sp) or "(none)")
    print("other columns:", ", ".join(c for c in df.columns if c not in known and not str(c).startswith("emb:")))


def main(argv=None):
    ap = argparse.ArgumentParser(prog="splongget-qc", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--version", action="version", version=f"splongget-qc {__version__}")
    sub = ap.add_subparsers(dest="cmd", required=True)

    def common(p):
        p.add_argument("--out-dir", default=".", help="where <sample>.json (and the .html) go (default: .)")
        p.add_argument("--html", action="store_true", help="also write <sample>_qc_explorer.html with the data inlined")
        p.add_argument("--rscript", help="command that runs Rscript, e.g. 'micromamba run -n r Rscript' (env SPLONGGET_QC_RSCRIPT)")
        p.add_argument("--cache-dir", help="where .rds exports are cached (default: <out-dir>/.splongget-qc-cache)")
        p.add_argument("--coords", help="Trekker coords_<S>.txt (cell_bc x_um y_um number_clusters) or any barcode,x,y table")
        p.add_argument("--no-flip-y", action="store_true", help="keep the y axis as is (default negates it, as the stage-3 overlays do)")
        p.add_argument("--preset", action="append", default=[], help="preset JSON (as the page's 'Download preset' writes); repeatable")
        p.add_argument("--note", help="one line shown under the summary")

    p = sub.add_parser("pipeline", help="from a SPLONGGET pipeline run (stage 3, optionally stage 4)")
    p.add_argument("--config", help="the run's sample.sh")
    p.add_argument("--run-dir", help="the run's OUTPUT_ROOT (instead of --config)")
    p.add_argument("--sample", help="with --run-dir: sample name (default: the directory name)")
    p.add_argument("--pipeline-dir", help="SPLONGGET_pipeline scripts, to resolve sample.sh with its own loader")
    p.add_argument("--no-atac", action="store_true", help="RNA only, even if stage 4 exists")
    p.add_argument("--atac-table", help="per-cell ATAC table already exported from the stage-4 object (skips R)")
    common(p)
    p.set_defaults(fn=cmd_pipeline)

    p = sub.add_parser("build", help="from Seurat/Signac .rds, AnnData .h5ad or per-cell tables")
    p.add_argument("--sample", required=True)
    p.add_argument("--rna", help="RNA object/table (.rds Seurat, .h5ad, .tsv/.csv)")
    p.add_argument("--atac", help="ATAC object/table (.rds Signac, .h5ad SnapATAC2, .tsv/.csv); may be the same multiome file as --rna")
    p.add_argument("--rna-umap", help="RNA embedding: reduction / obsm name, or 'COL1,COL2', or 'none'")
    p.add_argument("--atac-umap", help="ATAC embedding: reduction / obsm name, or 'COL1,COL2', or 'none'")
    p.add_argument("--barcode-col", help="barcode column of .tsv/.csv inputs (default: barcode/cell/cell_bc/first column)")
    p.add_argument("--strip-suffix", help="regex removed from every barcode; write it with '=', e.g. --strip-suffix='-1$'")
    p.add_argument("--atac-barcode-map", help="two-column table: ATAC barcode -> RNA barcode")
    p.add_argument("--metric", action="append", default=[], help="[rna:|atac:]col[:label][:log]  extra QC metric slider; repeatable")
    p.add_argument("--exclude-metric", action="append", default=[], help="recognised metric to leave out; repeatable")
    p.add_argument("--group", action="append", default=[], help="[rna:|atac:]col[:label]  categorical column for colouring; repeatable")
    p.add_argument("--flag", action="append", default=[], help="[rna:|atac:]col[:label]  boolean column -> a 'drop' toggle; repeatable")
    p.add_argument("--doublet-col", help="categorical doublet call column (default: doublet_class / scDblFinder.class if present)")
    p.add_argument("--doublet-levels", default="doublet", help="levels of --doublet-col that mean doublet (comma-separated)")
    p.add_argument("--no-doublet-toggle", action="store_true", help="no automatic doublet toggle")
    p.add_argument("--reference", action="append", default=[], help="[rna:|atac:]col[:label]  your own QC flag (TRUE = failed); "
                   "the page then says whether the sliders flag the same nuclei")
    p.add_argument("--threshold", action="append", default=[], type=_threshold, help="metric=lo,hi default slider position; repeatable")
    p.add_argument("--mad", type=float, help="draw ±N scaled-MAD marks on every histogram (log10 for count metrics)")
    p.add_argument("--no-spatial", action="store_true", help="ignore SPATIAL_X/Y in the metadata")
    p.add_argument("--spatial-title", default="Trekker tile")
    p.add_argument("--spatial-unit", default="um", help="um (draws a scale bar) or anything else")
    p.add_argument("--title", help="page title (default: SPLONGGET QC Explorer)")
    common(p)
    p.set_defaults(fn=cmd_build)

    p = sub.add_parser("html", help="write the page; with bundles inlined, or data-free")
    p.add_argument("bundles", nargs="*")
    p.add_argument("--out", required=True)
    p.add_argument("--title")
    p.set_defaults(fn=cmd_html)

    p = sub.add_parser("validate", help="check bundle files")
    p.add_argument("bundles", nargs="+")
    p.set_defaults(fn=cmd_validate)

    p = sub.add_parser("inspect", help="show what the builder recognises in an object / table")
    p.add_argument("path")
    p.add_argument("--rscript")
    p.add_argument("--cache-dir")
    p.add_argument("--barcode-col")
    p.set_defaults(fn=cmd_inspect)

    args = ap.parse_args(argv)
    args.fn(args)


if __name__ == "__main__":
    main()
