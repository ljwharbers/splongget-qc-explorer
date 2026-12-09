"""Spatial positions: a Trekker coords file, or columns in the RNA/ATAC metadata.

Gotcha: in SPLONGGET stage 3/4 objects SPATIAL_X / SPATIAL_Y are 0 (not NA) for unpositioned nuclei, and
number_sp_clusters is 0 / NA for them. Trekker: 0 clusters = unpositioned, 1 = confident, >= 2 = ambiguous
(still has coordinates). Unpositioned nuclei get NaN coordinates here so they are not drawn at the origin.
"""
import numpy as np
import pandas as pd

from .readers import log

X_NAMES = ["x_um", "x", "X", "spatial_x", "SPATIAL_X", "x_centroid"]
Y_NAMES = ["y_um", "y", "Y", "spatial_y", "SPATIAL_Y", "y_centroid"]
N_NAMES = ["number_clusters", "number_sp_clusters", "n_clusters"]
BC_NAMES = ["cell_bc", "barcode", "barcodes", "cell", "cell_id"]


def _pick(cols, names):
    return next((c for c in names if c in cols), None)


def read_coords(path, flip_y=True):
    import gzip
    with (gzip.open if str(path).endswith(".gz") else open)(path, "rt") as fh:
        head = fh.readline()
    sep = "\t" if "\t" in head else "," if "," in head else r"\s+"
    df = pd.read_csv(path, sep=sep)
    bc, x, y = _pick(df.columns, BC_NAMES), _pick(df.columns, X_NAMES), _pick(df.columns, Y_NAMES)
    if not (bc and x and y):
        raise SystemExit(f"{path}: need a barcode column ({'/'.join(BC_NAMES)}) and x/y columns ({'/'.join(X_NAMES[:2])}, ...); "
                         f"found {', '.join(map(str, df.columns))}")
    nc = _pick(df.columns, N_NAMES)
    if df[bc].duplicated().any():
        raise SystemExit(f"{path}: duplicated barcodes in the coords file")
    out = pd.DataFrame({"x": df[x].astype(float).values, "y": df[y].astype(float).values}, index=df[bc].astype(str).values)
    if nc:
        out["n_clusters"] = df[nc].astype(float).values
    if flip_y:
        out["y"] = -out["y"]
    out.index.name = "barcode"
    log(f"coords {path}: {len(out)} barcodes" + (f", cluster counts from '{nc}'" if nc else ""))
    return out


def from_metadata(frame, flip_y=True, xcol=None, ycol=None, ncol=None):
    """Positions stored in an object's metadata (e.g. SPLONGGET SPATIAL_X/SPATIAL_Y/number_sp_clusters). None if absent."""
    if frame is None:
        return None
    x = xcol or _pick(frame.columns, ["SPATIAL_X", "spatial_x", "x_um"])
    y = ycol or _pick(frame.columns, ["SPATIAL_Y", "spatial_y", "y_um"])
    if not (x and y):
        return None
    out = pd.DataFrame({"x": pd.to_numeric(frame[x], errors="coerce").values, "y": pd.to_numeric(frame[y], errors="coerce").values},
                       index=frame.index)
    nc = ncol or _pick(frame.columns, ["number_sp_clusters", "number_clusters"])
    if nc:
        out["n_clusters"] = pd.to_numeric(frame[nc], errors="coerce").values
    else:  # 0/0 means unpositioned in SPLONGGET objects
        zero = (out["x"] == 0) & (out["y"] == 0)
        out.loc[zero, ["x", "y"]] = np.nan
    if flip_y:
        out["y"] = -out["y"]
    log(f"spatial from metadata columns {x}/{y}" + (f" + {nc}" if nc else " (x = y = 0 treated as unpositioned)"))
    return out
