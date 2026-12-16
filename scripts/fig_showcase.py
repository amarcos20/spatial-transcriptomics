"""Figura-montra: uma metástase hepática (M-ST-12) com H&E, anotação do patologista e as pontuações de marcadores.

Entrada: data/processed/M-ST-12.h5ad e data/derived/spot_scores.csv.gz. Saída: results/fig_showcase_M-ST-12.png
Uso: python scripts/fig_showcase.py [amostra]
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import scanpy as sc

ROOT = Path(__file__).resolve().parents[1]
s = sys.argv[1] if len(sys.argv) > 1 else "M-ST-12"
a = sc.read_h5ad(ROOT / f"data/processed/{s}.h5ad")
d = pd.read_csv(ROOT / "data/derived/spot_scores.csv.gz").query("`sample` == @s").set_index("barcode")
a = a[a.obs_names.isin(d.index)].copy()
d = d.loc[a.obs_names]
for c in ["tumor", "myCAF", "SPP1_mac", "T_citotoxica"]:
    a.obs[c] = d[c].to_numpy()
tum = d.Layer3.str.contains("metastasis tumor").map({True: "tumor", False: "outro"})
a.obs["tumor_anotado"] = pd.Categorical(tum.to_numpy())
a.obs["tumor_anotado"] = a.obs["tumor_anotado"].cat.rename_categories({"outro": "resto", "tumor": "tumor (patologista)"}) if "outro" in a.obs["tumor_anotado"].cat.categories else a.obs["tumor_anotado"]

fig, axes = plt.subplots(1, 5, figsize=(18, 3.9))
sc.pl.spatial(a, img_key="hires", color=None, ax=axes[0], show=False, title="H&E", frameon=False)
sc.pl.spatial(a, img_key="hires", color="tumor_anotado", ax=axes[1], show=False, title="Tumor anotado", frameon=False, palette=["#BBBBBB", "#D62728"], legend_loc=None)
for ax, (c, t, cm) in zip(axes[2:], [("myCAF", "myCAF", "Blues"), ("SPP1_mac", "Macrófagos SPP1⁺", "Oranges"), ("T_citotoxica", "T citotóxicas / NK", "Greens")]):
    sc.pl.spatial(a, img_key="hires", color=c, ax=ax, show=False, title=t, frameon=False, cmap=cm, vmin=0, vmax=float(a.obs[c].quantile(0.99)), size=1.3)
fig.suptitle(f"{s}: metástase hepática de cancro colorretal (Visium, {a.n_obs:,} spots)", y=1.02)
fig.tight_layout()
fig.savefig(ROOT / f"results/fig_showcase_{s}.png", dpi=130, bbox_inches="tight")
