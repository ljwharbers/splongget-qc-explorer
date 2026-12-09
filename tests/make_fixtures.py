#!/usr/bin/env python
"""Synthetic inputs of every shape -> bundles via the CLI -> expected per-nucleus verdicts (numpy, independent of the page).

Usage (from the repo root): python tests/make_fixtures.py   -> tests/out/{inputs,bundles}/..., tests/out/expected.json
Then: node tests/verify.js
No real data: barcodes and values are random.
"""
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
OUT = ROOT / "tests" / "out"
INP, BUN = OUT / "inputs", OUT / "bundles"
for d in (INP, BUN):
    d.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(7)
ACGT = np.array(list("ACGT"))


def barcodes(n):
    return ["".join(rng.choice(ACGT, 16)) + "-1" for _ in range(n)]


def rna_table(bcs, names="seurat"):
    n = len(bcs)
    cnt = np.round(10 ** rng.normal(3.8, 0.4, n))
    gen = np.round(cnt ** 0.85 * rng.uniform(0.7, 1.1, n))
    mt = np.abs(rng.normal(3, 3, n))
    df = pd.DataFrame({"barcode": bcs})
    if names == "seurat":
        df["nCount_RNA"], df["nFeature_RNA"], df["percent.mt"] = cnt, gen, mt
        df["percent.ribo"] = np.abs(rng.normal(5, 2, n))
        df["doublet_score"] = rng.uniform(0, 1, n)
        df["doublet_class"] = np.where(df["doublet_score"] > 0.8, "doublet", "singlet")
        df["seurat_clusters"] = rng.integers(0, 9, n)
        df["my_flag"] = rng.uniform(0, 1, n) < 0.05
        df["UMAP_1"], df["UMAP_2"] = rng.normal(0, 3, n), rng.normal(0, 3, n)
        df.loc[df.index[:3], "percent.mt"] = np.nan  # NaN metric -> fails when limited
    else:  # scanpy
        df["total_counts"], df["n_genes_by_counts"], df["pct_counts_mt"] = cnt, gen, mt
        df["leiden"] = rng.integers(0, 5, n).astype(str)
    return df


def atac_table(bcs, names="signac"):
    n = len(bcs)
    fr = np.round(10 ** rng.normal(4.3, 0.4, n))
    df = pd.DataFrame({"barcode": bcs})
    if names == "signac":
        df["fragments"] = fr
        df["nCount_ATAC"] = np.round(fr * rng.uniform(0.2, 0.6, n))
        df["pct_reads_in_peaks"] = 100 * df["nCount_ATAC"] / fr
        df["TSS.enrichment"] = np.abs(rng.normal(3, 1, n))
        df["nucleosome_signal"] = np.abs(rng.normal(1.2, 0.5, n))
        df["UMAP_1"], df["UMAP_2"] = rng.normal(0, 3, n), rng.normal(0, 3, n)
    else:  # snapatac2
        df["n_fragment"], df["tsse"], df["frac_dup"] = fr, np.abs(rng.normal(8, 3, n)), rng.uniform(0.2, 0.6, n)
    return df


def write_h5ad(df, path, emb=None):
    import h5py
    with h5py.File(path, "w") as f:
        o = f.create_group("obs")
        o.attrs["_index"] = "_index"
        o.attrs["encoding-type"], o.attrs["encoding-version"] = "dataframe", "0.2.0"
        cols = [c for c in df.columns if c != "barcode"]
        o.attrs["column-order"] = cols
        o.create_dataset("_index", data=np.array(df["barcode"], dtype="S"))
        for c in cols:
            v = df[c]
            if v.dtype == object:
                cats = sorted(v.unique())
                g = o.create_group(c)
                g.attrs["encoding-type"] = "categorical"
                g.create_dataset("categories", data=np.array(cats, dtype="S"))
                g.create_dataset("codes", data=np.array([cats.index(x) for x in v], dtype=np.int8))
            else:
                o.create_dataset(c, data=v.values)
        if emb is not None:
            f.create_group("obsm").create_dataset("X_umap", data=emb)


def cli(*a):
    cmd = [sys.executable, "-m", "splongget_qc", *map(str, a)]
    r = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
    if r.returncode:
        sys.exit(f"FAILED: {' '.join(cmd)}\n{r.stderr}")
    return r.stderr


def passes(df, th, mod_cols, toggles=()):
    """1 = passes every limit of this modality (NaN fails a limited metric)."""
    ok = np.ones(len(df), bool)
    for k, (lo, hi) in th.items():
        if k not in mod_cols:
            continue
        v = df[k].astype(float).values
        bad = np.isnan(v) | ((v < lo) if lo is not None else False) | ((v > hi) if hi is not None else False)
        ok &= ~bad
    for col, lv in toggles:
        ok &= ~df[col].astype(str).isin(lv).values
    return ok


expected = {}

# ---- 1. full: Seurat-style RNA + Signac-style ATAC TSVs, partial overlap, Trekker coords with cluster counts
b_both = barcodes(900)
r = rna_table(b_both[:700])
a = atac_table(b_both[200:])
r.to_csv(INP / "full_rna.tsv.gz", sep="\t", index=False)
a.to_csv(INP / "full_atac.tsv.gz", sep="\t", index=False)
nc = rng.choice([0, 1, 1, 1, 2, 3], len(b_both))
co = pd.DataFrame({"cell_bc": b_both, "x_um": rng.uniform(0, 3000, len(b_both)), "y_um": rng.uniform(0, 3000, len(b_both)), "number_clusters": nc})
co.loc[nc == 0, ["x_um", "y_um"]] = 0
co.iloc[:-50].to_csv(INP / "full_coords.txt", sep=" ", index=False)  # 50 nuclei absent from the file = unpositioned
TH = {"nCount_RNA": [2000, 50000], "percent.mt": [None, 5], "fragments": [5000, None], "TSS.enrichment": [2, None]}
preset = {"name": "strict", "thresholds": {"nCount_RNA": [4000, None], "TSS.enrichment": [3, None]}, "toggles": {"doublet": True}, "pos": "noamb"}
json.dump(preset, open(INP / "strict.json", "w"))
cli("build", "--sample", "full", "--rna", INP / "full_rna.tsv.gz", "--atac", INP / "full_atac.tsv.gz", "--coords", INP / "full_coords.txt",
    *sum([["--threshold", f"{k}={'' if v[0] is None else v[0]},{'' if v[1] is None else v[1]}"] for k, v in TH.items()], []),
    "--flag", "rna:my_flag:Drop my flag", "--doublet-col", "doublet_class", "--preset", INP / "strict.json", "--mad", "5", "--out-dir", BUN, "--html")
R = r.set_index("barcode").reindex(b_both)
A = a.set_index("barcode").reindex(b_both)
hr, ha = R["nCount_RNA"].notna().values, A["fragments"].notna().values
rna_cols, atac_cols = set(r.columns), set(a.columns)
rp = np.where(hr, passes(R, TH, rna_cols), True)     # missing modality: keep (default)
ap = np.where(ha, passes(A, TH, atac_cols), True)
ncf = co.iloc[:-50].set_index("cell_bc")["number_clusters"].reindex(b_both).fillna(0).values  # absent from the file = 0
expected["full"] = {"default": {"kept": (rp & ap).astype(int).tolist()}}
TP = preset["thresholds"]
rp2 = np.where(hr, passes(R, TP, rna_cols, [("doublet_class", ["doublet"])]), True)
ap2 = np.where(ha, passes(A, TP, atac_cols), True)
expected["full"]["strict"] = {"kept": (rp2 & ap2 & (ncf <= 1)).astype(int).tolist()}
# drop-missing, joint
expected["full"]["drop_missing"] = {"kept": (np.where(hr, passes(R, TH, rna_cols), False) & np.where(ha, passes(A, TH, atac_cols), False)).astype(int).tolist()}

# ---- 2. RNA only, scanpy names, .h5ad with obsm X_umap, no spatial
b2 = barcodes(500)
r2 = rna_table(b2, "scanpy")
write_h5ad(r2, INP / "rna_only.h5ad", emb=rng.normal(0, 2, (500, 2)))
TH2 = {"total_counts": [3000, None], "pct_counts_mt": [None, 4]}
cli("build", "--sample", "rna_only", "--rna", INP / "rna_only.h5ad", "--threshold", "total_counts=3000,", "--threshold", "pct_counts_mt=,4",
    "--out-dir", BUN)
expected["rna_only"] = {"default": {"kept": passes(r2, TH2, set(r2.columns)).astype(int).tolist()}}

# ---- 3. ATAC only, SnapATAC2 names, TSV, no spatial
b3 = barcodes(400)
a3 = atac_table(b3, "snap")
a3.to_csv(INP / "atac_only.csv", index=False)
TH3 = {"n_fragment": [10000, None], "tsse": [6, None], "frac_dup": [None, 0.5]}
cli("build", "--sample", "atac_only", "--atac", INP / "atac_only.csv", "--threshold", "n_fragment=10000,", "--threshold", "tsse=6,",
    "--threshold", "frac_dup=,0.5", "--out-dir", BUN)
expected["atac_only"] = {"default": {"kept": passes(a3, TH3, set(a3.columns)).astype(int).tolist()}}

# ---- 4. multiome: one table passed as --rna and --atac; two embeddings by column; spatial from x,y without cluster counts
b4 = barcodes(600)
m4 = rna_table(b4).merge(atac_table(b4).rename(columns={"UMAP_1": "aU1", "UMAP_2": "aU2"}), on="barcode")
m4.to_csv(INP / "multiome.tsv", sep="\t", index=False)
c4 = pd.DataFrame({"barcode": b4, "x": rng.uniform(0, 2000, 600), "y": rng.uniform(0, 2000, 600)})
c4.loc[c4.index[:100], ["x", "y"]] = np.nan
c4.to_csv(INP / "multiome_xy.csv", index=False)
TH4 = {"nFeature_RNA": [1000, None], "nucleosome_signal": [None, 2]}
cli("build", "--sample", "multiome", "--rna", INP / "multiome.tsv", "--atac", INP / "multiome.tsv", "--rna-umap", "UMAP_1,UMAP_2",
    "--atac-umap", "aU1,aU2", "--coords", INP / "multiome_xy.csv", "--threshold", "nFeature_RNA=1000,", "--threshold", "nucleosome_signal=,2",
    "--no-doublet-toggle", "--reference", "rna:my_flag:my QC flag", "--out-dir", BUN)
expected["multiome"] = {"default": {"kept": (passes(m4, TH4, set(rna_table(b4[:1]).columns)) & passes(m4, TH4, set(atac_table(b4[:1]).columns))).astype(int).tolist()},
                        "rna_mode": {"kept": passes(m4, TH4, {"nFeature_RNA"}).astype(int).tolist()}}

# .rds export cache: same basename in two folders -> two cache files
from splongget_qc.readers import cache_name  # noqa: E402
for d in ("s1", "s2"):
    (INP / d).mkdir(exist_ok=True)
    (INP / d / "seurat.rds").write_bytes(d.encode())
assert cache_name(INP / "s1" / "seurat.rds") != cache_name(INP / "s2" / "seurat.rds"), "rds cache collides across folders"

# data-free page
cli("html", "--out", OUT / "viewer.html")
json.dump(expected, open(OUT / "expected.json", "w"))
print("fixtures + bundles written to", OUT)
