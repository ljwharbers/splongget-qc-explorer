"""Per-cell tables -> QC explorer bundle (schema 2), and bundles -> standalone HTML.

A bundle is one JSON file per sample: barcodes, per-cell columns (float32 or uint8 category codes, base64), and the
description the page needs (metrics, toggles, panels, groups, spatial, reference flags, defaults, presets).
See README.md "Bundle format".
"""
import base64
import json
import math
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from . import __version__, catalog
from .readers import log

SCHEMA = 2
VIEWER = Path(__file__).resolve().parent / "viewer" / "index.html"


# ---------------------------------------------------------------- encoders
def f32(x):
    a = np.asarray(pd.to_numeric(pd.Series(x), errors="coerce"), dtype=np.float32)
    return {"t": "f32", "b64": base64.b64encode(a.tobytes()).decode()}


def _level_key(v):
    s = v.lstrip("-")
    return (not s.isdigit(), int(v) if s.isdigit() else 0, v)


def cat(x, name="?"):
    s = pd.Series(x, dtype=object)
    s = s.where(s.notna(), None).map(lambda v: None if v is None or str(v) in ("", "nan", "NA", "None", "<NA>") else _fmt_level(v))
    lv = sorted({v for v in s.dropna()}, key=_level_key)
    if len(lv) >= 255:
        return None
    idx = {v: i for i, v in enumerate(lv)}
    codes = np.array([255 if v is None else idx[v] for v in s], dtype=np.uint8)
    return {"t": "cat", "levels": lv, "b64": base64.b64encode(codes.tobytes()).decode()}


def _fmt_level(v):
    if isinstance(v, (float, np.floating)) and float(v).is_integer():
        return str(int(v))
    return str(v)


def boolcol(x):
    s = pd.Series(x).astype(str).str.strip().str.upper()
    return np.where(s.isin(["TRUE", "T", "1", "1.0", "YES"]), 1.0, np.where(s.isin(["FALSE", "F", "0", "0.0", "NO"]), 0.0, np.nan))


def scaled_mad_bounds(x, nmads=5, log10=False):
    x = np.asarray(pd.to_numeric(pd.Series(x), errors="coerce"), dtype=float)
    x = x[np.isfinite(x)]
    if log10:
        x = np.log10(x[x > 0])
    if not len(x):
        return [None, None]
    med = np.median(x)
    mad = 1.4826 * np.median(np.abs(x - med))
    lo, hi = med - nmads * mad, med + nmads * mad
    if log10:
        lo, hi = 10 ** lo, 10 ** hi
    return [float(lo), float(hi)]


def _num(v):
    return None if v is None or (isinstance(v, float) and math.isnan(v)) else float(v)


# ---------------------------------------------------------------- builder
def make_bundle(sample, rna=None, atac=None, *, rna_emb=None, atac_emb=None, spatial=None, spatial_spec=None,
                extra_metrics=(), metric_overrides=None, groups=None, extra_groups=(), toggles=None, refs=(),
                defaults=None, mad=None, mad_n=None, presets=(), pipeline=False, title=None, note="", sources=None,
                emb_subs=None, exclude_metrics=()):
    """Build a schema-2 bundle dict.

    rna / atac: DataFrames indexed by barcode (either may be None; the same frame may be passed for both).
    rna_emb / atac_emb: (name, col1, col2) or None.
    spatial: DataFrame indexed by barcode with x, y and optionally n_clusters (NaN = unpositioned).
    extra_metrics: [(mod, col, label, log)]. groups: None = auto, else [(key, mod, col, label)]; extra_groups appended.
    toggles: None = auto doublet toggle, else [dict(key, mod, col, label, def, match, bundle_col)].
    refs: [dict(mod, col, label, when, bundle_col)] reference flag columns (1 = flagged).
    """
    frames = {"rna": rna, "atac": atac}
    mods = {m: f is not None for m, f in frames.items()}
    if not any(mods.values()):
        raise SystemExit("need RNA and/or ATAC input")
    bcs = list(rna.index) if rna is not None else []
    if atac is not None:
        seen = set(bcs)
        bcs += [b for b in atac.index if b not in seen]
    n = len(bcs)
    R = rna.reindex(bcs) if rna is not None else None
    A = atac.reindex(bcs) if atac is not None else None
    F = {"rna": R, "atac": A}
    has_rna = pd.Index(bcs).isin(rna.index) if rna is not None else np.zeros(n, bool)  # hash lookup; np.isin on strings is ~quadratic
    has_atac = pd.Index(bcs).isin(atac.index) if atac is not None else np.zeros(n, bool)
    if mods["rna"] and mods["atac"]:
        both = int((has_rna & has_atac).sum())
        log(f"{sample}: {n} nuclei; RNA {has_rna.sum()}, ATAC {has_atac.sum()}, both {both}")
        if both == 0:
            log("WARNING: no barcode is in both the RNA and the ATAC table. The two are probably in different barcode spaces "
                "(10x multiome GEX vs ATAC whitelists, a '-1' suffix, or a sample prefix). See --atac-barcode-map / --strip-suffix.")
        elif both < 0.2 * min(has_rna.sum(), has_atac.sum()):
            log(f"WARNING: only {both} barcodes are shared between RNA and ATAC; check the barcode spaces.")
    else:
        log(f"{sample}: {n} nuclei, {'RNA' if mods['rna'] else 'ATAC'} only")

    cols, metrics = {}, []
    cols["has_rna"] = f32(has_rna.astype(float)) if mods["rna"] else None
    cols["has_atac"] = f32(has_atac.astype(float)) if mods["atac"] else None
    cols = {k: v for k, v in cols.items() if v is not None}
    over = metric_overrides or {}

    # --- metrics: catalog names present in that modality's frame, plus --metric
    def add_metric(mod, col, label, logscale, short=None, key=None):
        key = key or col
        if key in cols:
            return
        v = pd.to_numeric(F[mod][col], errors="coerce")
        if v[np.asarray(has_rna if mod == "rna" else has_atac)].notna().sum() == 0:
            log(f"skipping metric {col}: no numeric values")
            return
        cols[key] = f32(v.values)
        o = over.get(key, {})
        m = {"key": key, "src": col, "mod": mod, "label": o.get("label", label), "log": bool(o.get("log", logscale))}
        if short or o.get("short"):
            m["short"] = o.get("short", short)
        for k in ("knob", "knobNote"):
            if o.get(k) is not None:
                m[k] = o[k]
        metrics.append(m)

    for mod in ("rna", "atac"):
        if not mods[mod]:
            continue
        for name, (cm, label, lg, short) in catalog.METRICS.items():
            if cm == mod and name in F[mod].columns and name not in exclude_metrics:
                add_metric(mod, name, label, lg, short)
    for mod, col, label, lg in extra_metrics:
        if not mods.get(mod):
            raise SystemExit(f"--metric {col}: no {mod.upper()} input")
        if col not in F[mod].columns:
            raise SystemExit(f"--metric {col}: column not in the {mod.upper()} table")
        add_metric(mod, col, label or col, lg)
    found = {m: [x["key"] for x in metrics if x["mod"] == m] for m in ("rna", "atac") if mods[m]}
    for m, ks in found.items():
        log(f"{m.upper()} metrics: {', '.join(ks) or '(none: pass --metric col)'}")

    # --- embeddings
    embs = []
    if rna_emb and atac_emb and rna is atac and tuple(rna_emb[1:]) == tuple(atac_emb[1:]):
        # one joint embedding (e.g. wnn.umap) picked for both modalities: show it once
        name, a, b = rna_emb
        cols["joint_umap_1"], cols["joint_umap_2"] = f32(R[a].values), f32(R[b].values)
        embs.append({"title": "Joint UMAP", "sub": name, "x": "joint_umap_1", "y": "joint_umap_2", "mod": "rna"})
        log(f"joint embedding for both modalities: {name}")
        rna_emb = atac_emb = None
    for mod, emb in (("rna", rna_emb), ("atac", atac_emb)):
        if not mods[mod] or not emb:
            continue
        name, a, b = emb
        cols[f"{mod}_umap_1"], cols[f"{mod}_umap_2"] = f32(F[mod][a].values), f32(F[mod][b].values)
        embs.append({"title": f"{mod.upper()} UMAP" if "umap" in name.lower() or "," in name else f"{mod.upper()} {name}",
                     "sub": (emb_subs or {}).get(mod, name), "x": f"{mod}_umap_1", "y": f"{mod}_umap_2", "mod": mod})
        log(f"{mod.upper()} embedding: {name}")

    # --- groups
    gl = []
    if groups is None:
        groups = []
        for mod in ("rna", "atac"):
            if not mods[mod]:
                continue
            for col, label in catalog.GROUPS:
                if col in F[mod].columns:
                    groups.append((col if not any(g[0] == col for g in groups) else f"{mod}_{col}", mod, col,
                                   label + (f" ({mod.upper()})" if mods["rna"] and mods["atac"] and rna is not atac else "")))
            if rna is atac:
                break
    for key, mod, col, label in list(groups) + list(extra_groups):
        if not mods.get(mod) or col not in F[mod].columns or key in cols:
            if mods.get(mod) and col not in F[mod].columns:
                log(f"group column {col} not in the {mod.upper()} table; skipped")
            continue
        c = cat(F[mod][col].values, col)
        if c is None:
            log(f"group {col}: 255 or more levels, skipped")
            continue
        cols[key] = c
        gl.append({"col": key, "src": col, "label": label, "mod": mod})

    # --- toggles
    tl = []
    if toggles is None:
        toggles = []
        if mods["rna"]:
            for col, levels in catalog.DOUBLET_CLASS:
                if col in R.columns:
                    toggles.append({"key": "doublet", "mod": "rna", "col": col, "label": f"Drop doublets ({col})", "def": False,
                                    "match": {"levels": levels}})
                    break
    for t in toggles:
        mod, src = t["mod"], t["col"]
        if not mods.get(mod) or src not in F[mod].columns:
            log(f"toggle {t['key']}: column {src} not in the {mod.upper()} table; skipped")
            continue
        bc = t.get("bundle_col") or (src if src not in cols else f"tog_{t['key']}")
        if t.get("match", "flag") == "flag":
            cols[bc] = f32(boolcol(F[mod][src].values))
        else:
            c = cat(F[mod][src].values, src)
            if c is None:
                continue
            cols[bc] = c
            lv = set(c["levels"])
            if not lv & set(t["match"]["levels"]):
                log(f"toggle {t['key']}: none of {t['match']['levels']} occur in {src} (levels: {', '.join(c['levels'][:8])})")
        tl.append({"key": t["key"], "mod": mod, "col": bc, "src": src, "label": t["label"], "def": bool(t.get("def", False)),
                   "match": t.get("match", "flag")})

    # --- reference flags
    rl = []
    for r in refs:
        mod, src = r["mod"], r["col"]
        if not mods.get(mod) or src not in F[mod].columns:
            continue
        bc = r.get("bundle_col") or f"ref_{mod}_{len(rl)}"
        v = boolcol(F[mod][src].values)
        cols[bc] = f32(v)
        hv = has_rna if mod == "rna" else has_atac
        rl.append({"mod": mod, "col": bc, "src": src, "label": r.get("label", src), "when": r.get("when", {}),
                   "count": int(np.nansum(v[hv]))})

    # --- spatial
    sp = None
    if spatial is not None:
        S = spatial.reindex(bcs)
        x, y = S["x"].astype(float).values, S["y"].astype(float).values
        if "n_clusters" in S.columns:
            nc = S["n_clusters"].astype(float).values
            nc = np.where(np.isnan(nc), 0, nc)
            pos = nc >= 1
            cols["n_sp_clusters"] = f32(nc)
        else:
            pos = np.isfinite(x) & np.isfinite(y)
        cols["spatial_x"], cols["spatial_y"] = f32(np.where(pos, x, np.nan)), f32(np.where(pos, y, np.nan))
        sp = dict(spatial_spec or {})
        sp.setdefault("title", "Spatial")
        sp["has_clusters"] = "n_sp_clusters" in cols
        log(f"spatial: {int(pos.sum())} of {n} nuclei positioned" +
            (f", {int((S['n_clusters'] == 1).sum())} confidently (1 Trekker cluster)" if sp["has_clusters"] else ""))

    # --- QC scatter panels from the metric roles
    keys = set(cols)

    def role(r):
        return next((k for k in catalog.ROLES[r] if k in keys and any(m["key"] == k for m in metrics)), None)
    qcp = []
    for title_, sub, rx, ry, xlog, ylog, mod in [
            ("RNA depth", "UMIs × genes", "rna_counts", "rna_genes", True, True, "rna"),
            ("RNA mitochondrial", "UMIs × % mito", "rna_counts", "rna_mito", True, False, "rna"),
            ("ATAC signal", "fragments × TSS enrichment", "atac_frags", "atac_tss", True, False, "atac"),
            ("ATAC peaks", "in-peak fragments × FRiP", "atac_peaks", "atac_frip", True, False, "atac")]:
        x_, y_ = role(rx), role(ry)
        if mods[mod] and x_ and y_ and x_ != y_:
            qcp.append({"title": title_, "sub": sub, "x": x_, "y": y_, "xlog": xlog, "ylog": ylog, "mod": mod})

    # --- defaults / MAD marks / presets
    mkeys = {m["key"]: m for m in metrics}
    dfl = {}
    for k, v in (defaults or {}).items():
        if k not in mkeys:
            log(f"default threshold for {k}: no such metric; ignored")
            continue
        dfl[k] = [_num(v[0]), _num(v[1])]
    madd = {k: v for k, v in (mad or {}).items() if k in mkeys}
    if mad_n:
        for k, m in mkeys.items():
            if k not in madd:
                hv = has_rna if m["mod"] == "rna" else has_atac
                madd[k] = scaled_mad_bounds(pd.to_numeric(F[m["mod"]][m["src"]], errors="coerce").values[hv], mad_n, log10=m["log"])
    pl = []
    for p in presets:
        th = {k: [_num(v[0]), _num(v[1])] for k, v in (p.get("thresholds") or {}).items() if k in mkeys}
        bad = [k for k in (p.get("thresholds") or {}) if k not in mkeys]
        if bad:
            log(f"preset {p.get('name')}: no metric {', '.join(bad)}; ignored")
        q = {k: p[k] for k in ("name", "title", "description", "toggles", "pos", "mode", "missing") if k in p}
        q["thresholds"] = th
        q.setdefault("name", f"preset{len(pl) + 1}")
        pl.append(q)

    bundle = {
        "schema": SCHEMA, "sample": str(sample), "n": n, "title": title or "SPLONGGET QC Explorer", "pipeline": bool(pipeline),
        "note": note, "builder": f"splongget-qc {__version__}",
        "sources": sources or {}, "modalities": mods,
        "counts": {"rna": int(has_rna.sum()), "atac": int(has_atac.sum()), "both": int((has_rna & has_atac).sum())},
        "metrics": metrics, "toggles": tl, "embeddings": embs, "qc_panels": qcp, "groups": gl, "spatial": sp,
        "references": rl, "defaults": dfl, "mad": madd, "presets": pl,
        "barcodes": [str(b) for b in bcs], "cols": cols,
    }
    validate(bundle)
    return bundle


# ---------------------------------------------------------------- validation / IO
def validate(b):
    errs = []
    n = b.get("n")
    if b.get("schema") != SCHEMA:
        errs.append(f"schema {b.get('schema')} != {SCHEMA}")
    if not isinstance(b.get("barcodes"), list) or len(b["barcodes"]) != n:
        errs.append("barcodes length != n")
    for k, c in b.get("cols", {}).items():
        raw = base64.b64decode(c["b64"])
        ln = len(raw) // 4 if c["t"] == "f32" else len(raw)
        if ln != n:
            errs.append(f"column {k}: {ln} values, expected {n}")
        if c["t"] == "cat" and len(c["levels"]) >= 255:
            errs.append(f"column {k}: too many levels")
    cols = b.get("cols", {})
    for m in b.get("metrics", []):
        if m["key"] not in cols:
            errs.append(f"metric {m['key']}: no column")
    for t in b.get("toggles", []):
        if t["col"] not in cols:
            errs.append(f"toggle {t['key']}: no column {t['col']}")
    for e in b.get("embeddings", []) + b.get("qc_panels", []):
        for a in ("x", "y"):
            if e[a] not in cols:
                errs.append(f"panel {e.get('title')}: no column {e[a]}")
    if b.get("spatial") and not ("spatial_x" in cols and "spatial_y" in cols):
        errs.append("spatial set but spatial_x/spatial_y missing")
    if errs:
        raise SystemExit("invalid bundle:\n  " + "\n  ".join(errs))
    return True


def write_bundle(b, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with open(tmp, "w") as fh:
        json.dump(b, fh, separators=(",", ":"), allow_nan=False)
    tmp.replace(path)
    log(f"wrote {path} ({path.stat().st_size / 1e6:.2f} MB)")
    return path


def page_html(bundles=(), title=None):
    """The viewer as a complete HTML document; bundles (dicts) are inlined when given."""
    page = VIEWER.read_text()
    if bundles:
        emb = ('<script id="embedded-bundles" type="application/json">' +
               json.dumps(list(bundles), separators=(",", ":"), allow_nan=False).replace("</", "<\\/") + "</script>\n")
        marker = "<!-- ===================== core"
        assert page.count(marker) == 1
        page = page.replace(marker, emb + marker, 1)
    if title:
        page = re.sub(r"<title>.*?</title>", f"<title>{title}</title>", page, count=1)
    head = ('<!doctype html>\n<html lang="en"><head><meta charset="utf-8">'
            '<meta name="viewport" content="width=device-width,initial-scale=1,viewport-fit=cover"></head><body>\n')
    return head + page + "\n</body></html>\n"


def write_html(path, bundles=(), title=None):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(page_html(bundles, title))
    log(f"wrote {path} ({path.stat().st_size / 1e6:.2f} MB{', data-free' if not bundles else ', ' + str(len(bundles)) + ' sample(s) inlined'})")
    return path


def load_bundle(path):
    with open(path) as fh:
        b = json.load(fh)
    if b.get("schema") == SCHEMA:
        validate(b)
    return b
