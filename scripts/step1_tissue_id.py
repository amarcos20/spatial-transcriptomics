"""Passo 1 — QC e identificação do tecido das 37 amostras do GSE294385 (o GEO não tem estes metadados).

Para cada spot: score = média de log1p(CP10k) de um painel de marcadores por compartimento.
Para cada amostra: fração de spots dominados por cada compartimento → regra de classificação.
Saídas: results/step1_samples.csv, results/step1_compartments_grid.png, data/processed/<sample>.h5ad (contagens + scores).
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

sys.path.insert(0, str(Path(__file__).parent))
from visium_io import read_visium_mtx  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
RAW, PROC, RES = ROOT / "data/raw", ROOT / "data/processed", ROOT / "results"
PROC.mkdir(parents=True, exist_ok=True); RES.mkdir(exist_ok=True)

SIGS = {
    "liver": ["ALB", "APOA1", "APOC3", "FGB", "HP", "SERPINA1", "TF", "CYP2E1"],
    "lung": ["SFTPC", "SFTPB", "SFTPA1", "SFTPA2", "NAPSA", "AGER", "SCGB1A1"],
    "colon_normal": ["CA1", "AQP8", "GUCA2A", "GUCA2B", "SLC26A3", "CLCA4"],
    "muscularis": ["DES", "MYH11", "ACTG2", "CNN1"],
    "tumor": ["CEACAM5", "CEACAM6", "EPCAM", "KRT20", "CDX2", "OLFM4"],
    "stroma": ["COL1A1", "COL1A2", "COL3A1", "SPARC", "POSTN"],
}
COLORS = {"liver": "#8C564B", "lung": "#17BECF", "colon_normal": "#2CA02C", "muscularis": "#BCBD22",
          "tumor": "#D62728", "stroma": "#1F77B4", "low": "#DDDDDD"}

rows, thumbs = [], {}
for d in sorted(p for p in RAW.glob("GSM*/*") if (p / "filtered_feature_bc_matrix").is_dir()):
    name, gsm = d.name, d.parent.name
    out = PROC / f"{name}.h5ad"
    if out.exists():  # retomar: amostra já processada numa corrida anterior
        a = sc.read_h5ad(out)
        a.layers["counts"] = a.X
        dom = a.obs["compartment"].astype(str).to_numpy()
    else:
        a = read_visium_mtx(d, name)
        a.layers["counts"] = a.X.copy()
        sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
        for k, genes in SIGS.items():
            g = [x for x in genes if x in a.var_names]
            a.obs[f"sig_{k}"] = np.asarray(a[:, g].X.mean(1)).ravel()
        S = a.obs[[f"sig_{k}" for k in SIGS]].to_numpy()
        dom = np.array(list(SIGS))[S.argmax(1)]
        dom[S.max(1) < 0.5] = "low"
        a.obs["compartment"] = pd.Categorical(dom, categories=list(COLORS))
    umi = np.asarray(a.layers["counts"].sum(1)).ravel()
    frac = a.obs["compartment"].value_counts(normalize=True)
    rows.append({"sample": name, "gsm": gsm, "n_spots": a.n_obs, "median_umi": int(np.median(umi)),
                 "median_genes": int(np.median(np.asarray((a.layers["counts"] > 0).sum(1)).ravel())),
                 "probe_genes": a.n_vars, "cytassist": (d / "spatial/cytassist_image.tiff").exists(),
                 **{f"frac_{k}": round(frac.get(k, 0), 3) for k in COLORS}})
    thumbs[name] = (a.obsm["spatial"].copy(), dom)
    if not out.exists():
        a.X = a.layers.pop("counts")  # guardar contagens brutas; scores ficam em obs
        a.write_h5ad(out, compression="gzip")
    print(f"{name:10s} spots={a.n_obs:5d} medUMI={rows[-1]['median_umi']:6d} "
          + " ".join(f"{k}={frac.get(k, 0):.2f}" for k in COLORS), flush=True)
    del a

df = pd.DataFrame(rows).set_index("sample")


def classify(r):
    if r.median_umi < 1500:
        q = "low_depth"
    else:
        q = "ok"
    if r.frac_liver >= 0.05:
        site = "liver_met"
    elif r.frac_lung >= 0.05:
        site = "lung_met"
    elif (r.frac_colon_normal + r.frac_muscularis) >= 0.05:
        site = "primary_CRC"
    else:
        site = "unclear"
    return pd.Series({"site": site, "qc": q})


df = df.join(df.apply(classify, axis=1))
df.to_csv(RES / "step1_samples.csv")
print(df[["n_spots", "median_umi", "frac_liver", "frac_lung", "frac_colon_normal", "frac_muscularis", "frac_tumor", "site", "qc"]].to_string())
print(df.groupby(["site", "qc"]).size())

# grelha de miniaturas
n = len(thumbs); nc = 8; nr = int(np.ceil(n / nc))
fig, axes = plt.subplots(nr, nc, figsize=(nc * 2.6, nr * 2.6))
for ax in axes.ravel(): ax.axis("off")
for ax, (name, (xy, dom)) in zip(axes.ravel(), thumbs.items()):
    ax.scatter(xy[:, 0], -xy[:, 1], s=1.2, c=[COLORS[x] for x in dom], linewidths=0)
    ax.set_aspect("equal"); ax.set_title(f"{name}\n{df.loc[name, 'site']} · {df.loc[name, 'median_umi']} UMI", fontsize=8)
handles = [plt.Line2D([], [], marker="o", ls="", color=c, label=k) for k, c in COLORS.items()]
fig.legend(handles=handles, loc="lower center", ncol=len(COLORS), fontsize=9, frameon=False)
plt.tight_layout(rect=(0, 0.03, 1, 1))
plt.savefig(RES / "step1_compartments_grid.png", dpi=130)
print("ok")
