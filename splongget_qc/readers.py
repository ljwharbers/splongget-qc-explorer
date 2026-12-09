"""Read per-cell tables from .tsv/.csv, AnnData .h5ad (h5py, obs + obsm only) and Seurat/Signac .rds (via Rscript).

Every reader returns a pandas DataFrame indexed by barcode (str). 2-D embeddings are columns named
"emb:<name>:1" and "emb:<name>:2" (an .rds reduction name or an .h5ad obsm key).
"""
import gzip
import hashlib
import os
import re
import shlex
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from . import catalog

HERE = Path(__file__).resolve().parent
EXPORTER = HERE / "R" / "export_seurat.R"
BARCODE_COLS = ["barcode", "barcodes", "cell", "cell_id", "cell_bc", "cellbarcode", "obs_names", "index", "Unnamed: 0", ""]


def log(msg):
    print(f"[splongget-qc] {msg}", file=sys.stderr, flush=True)


def read_any(path, rscript="Rscript", cache_dir=None, barcode_col=None):
    p = Path(path)
    name = p.name.lower()
    if name.endswith(".h5ad"):
        return read_h5ad(p)
    if name.endswith(".rds"):
        return read_rds(p, rscript=rscript, cache_dir=cache_dir)
    if re.search(r"\.(tsv|txt|csv)(\.gz)?$", name):
        return read_table(p, barcode_col=barcode_col)
    raise SystemExit(f"{path}: unknown file type (use .rds, .h5ad, .tsv, .csv, optionally .gz)")


# ---------------------------------------------------------------- tables
def read_table(path, barcode_col=None):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        head = fh.readline()
    sep = "\t" if head.count("\t") >= head.count(",") else ","
    df = pd.read_csv(path, sep=sep, low_memory=False, keep_default_na=True, na_values=["NA", "NaN", ""])
    bc = barcode_col
    if bc is None:
        bc = next((c for c in BARCODE_COLS if c in df.columns), None)
        if bc is None:
            bc = df.columns[0]
            log(f"{path}: no barcode column found by name; using the first column '{bc}' (set --barcode-col to override)")
    if bc not in df.columns:
        raise SystemExit(f"{path}: barcode column '{bc}' not found; columns: {', '.join(map(str, df.columns[:20]))}")
    df[bc] = df[bc].astype(str)
    df = df.set_index(bc)
    df.index.name = "barcode"
    _check_unique(df, path)
    return df


def _check_unique(df, path):
    if df.index.has_duplicates:
        d = df.index[df.index.duplicated()].unique()
        raise SystemExit(f"{path}: {len(d)} duplicated barcodes (e.g. {', '.join(d[:3])}). "
                         "Merged multi-sample objects need one bundle per sample: subset first.")


# ---------------------------------------------------------------- h5ad
def _h5_col(g, n=None):
    import h5py
    if isinstance(g, h5py.Group):
        if "codes" in g and "categories" in g:  # categorical
            codes = g["codes"][:]
            cats = np.array([c.decode() if isinstance(c, bytes) else c for c in g["categories"][:]], dtype=object)
            out = np.empty(len(codes), dtype=object)
            ok = codes >= 0
            out[ok] = cats[codes[ok]]
            out[~ok] = None
            return out
        if "values" in g and "mask" in g:  # nullable integer / boolean
            v = g["values"][:].astype(object)
            v[g["mask"][:].astype(bool)] = None
            return v
        raise ValueError(f"unsupported obs column encoding {dict(g.attrs)}")
    v = g[:]
    if v.dtype.kind in "SO":
        v = np.array([x.decode() if isinstance(x, bytes) else x for x in v], dtype=object)
    return v


def read_h5ad(path):
    try:
        import h5py
    except ImportError:
        raise SystemExit("reading .h5ad needs h5py (pip install h5py)")
    with h5py.File(path, "r") as f:
        o = f["obs"]
        if not isinstance(o, h5py.Group):
            raise SystemExit(f"{path}: old AnnData layout (obs is a structured array); re-save it with anndata >= 0.7")
        bc = _h5_col(o[o.attrs["_index"]])
        df = pd.DataFrame(index=pd.Index([str(b) for b in bc], name="barcode"))
        order = list(o.attrs.get("column-order", [k for k in o.keys() if k != o.attrs["_index"]]))
        skipped = []
        for c in order:
            if c == "__categories":
                continue
            try:
                df[c] = _h5_col(o[c])
            except Exception as e:  # noqa: BLE001 - report and continue
                skipped.append(f"{c} ({e})")
        if skipped:
            log(f"{path}: skipped obs columns: {'; '.join(skipped)}")
        if "obsm" in f:
            for k in f["obsm"].keys():
                m = f["obsm"][k]
                if isinstance(m, h5py.Group):  # dataframe-style obsm (zellkonverter)
                    cols = list(m.attrs.get("column-order", []))
                    if len(cols) >= 2:
                        df[f"emb:{k}:1"], df[f"emb:{k}:2"] = m[cols[0]][:], m[cols[1]][:]
                elif m.ndim == 2 and m.shape[1] >= 2 and m.shape[0] == len(df):
                    df[f"emb:{k}:1"], df[f"emb:{k}:2"] = m[:, 0], m[:, 1]
    _check_unique(df, path)
    return df


# ---------------------------------------------------------------- rds
def cache_name(path, reductions=None):
    """Export file name keyed on the full path, size and mtime: two samples' "seurat.rds" never share an export."""
    path = Path(path).resolve()
    st = path.stat()
    key = hashlib.sha1(f"{path}|{st.st_size}|{st.st_mtime_ns}|{','.join(reductions or [])}".encode()).hexdigest()[:12]
    return re.sub(r"\.rds$", "", path.name, flags=re.I) + f".{key}.cells.tsv.gz"


def read_rds(path, rscript="Rscript", cache_dir=None, reductions=None):
    """Export meta.data + embeddings with export_seurat.R once, then read the TSV (cached next to the bundle)."""
    path = Path(path).resolve()
    cache_dir = Path(cache_dir or ".splongget-qc-cache")
    cache_dir.mkdir(parents=True, exist_ok=True)
    out = cache_dir / cache_name(path, reductions)
    if out.exists():
        log(f"{path.name}: using the cached export {out}")
    else:
        cmd = shlex.split(rscript) + [str(EXPORTER), "--rds", str(path), "--out", str(out)]
        if reductions:
            cmd += ["--reductions", ",".join(reductions)]
        log(f"exporting {path} with R (readRDS needs ~2-3x the file size in memory): {' '.join(cmd)}")
        r = subprocess.run(cmd)
        if r.returncode != 0:
            raise SystemExit(f"R export of {path} failed (exit {r.returncode}). Check that Rscript and SeuratObject are "
                             "available (--rscript sets the command, e.g. --rscript 'micromamba run -n r Rscript').")
    return read_table(out, barcode_col="barcode")


# ---------------------------------------------------------------- embeddings
def embeddings(df):
    """{name: (col1, col2)} for every embedding in the frame."""
    out = {}
    for c in df.columns:
        m = re.match(r"^emb:(.+):1$", str(c))
        if m and f"emb:{m.group(1)}:2" in df.columns:
            out[m.group(1)] = (c, f"emb:{m.group(1)}:2")
    for a, b in [("UMAP_1", "UMAP_2"), ("umap_1", "umap_2"), ("UMAP1", "UMAP2"), ("umap1", "umap2"), ("rna_umap_1", "rna_umap_2"),
                 ("atac_umap_1", "atac_umap_2"), ("wnnUMAP_1", "wnnUMAP_2")]:
        if a in df.columns and b in df.columns:
            out.setdefault(a[:-2] if a.endswith("_1") else a[:-1], (a, b))
    return out


def pick_embedding(df, mod, want=None):
    """Return (name, col1, col2) or None. want = a reduction/obsm name or 'COL1,COL2'."""
    embs = embeddings(df)
    if want:
        if "," in want:
            a, b = [w.strip() for w in want.split(",", 1)]
            for c in (a, b):
                if c not in df.columns:
                    raise SystemExit(f"embedding column '{c}' not found")
            return (f"{a},{b}", a, b)
        hit = [k for k in embs if k.lower() == want.lower()]
        if not hit:
            raise SystemExit(f"{mod.upper()} embedding '{want}' not found; available: {', '.join(embs) or '(none)'}")
        return (hit[0], *embs[hit[0]])
    low = {k.lower(): k for k in embs}
    for cand in catalog.EMBEDDINGS[mod]:
        if cand in low:
            k = low[cand]
            return (k, *embs[k])
    umapish = [k for k in embs if "umap" in k.lower()]
    if len(umapish) == 1:
        return (umapish[0], *embs[umapish[0]])
    return None


def resolve_rscript(arg=None):
    return arg or os.environ.get("SPLONGGET_QC_RSCRIPT") or "Rscript"
