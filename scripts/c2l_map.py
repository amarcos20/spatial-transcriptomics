"""Passo 2b — deconvolução espacial com cell2location.

Para cada amostra: carrega data/processed/<sample>.h5ad (contagens brutas), cruza genes com as assinaturas,
treina o modelo Cell2location e guarda a abundância estimada de cada tipo celular por spot.

Saída: data/c2l/<sample>_c2l.h5ad  (obsm['q05_cell_abundance_w_sf'] etc.; sem a matriz, para ser leve)
       data/c2l/<sample>_abundance.csv (q05 por spot × tipo celular — estimativa conservadora)
       results/c2l_<sample>_history.png

Hiperparâmetros (justificação no notebook 02):
  N_cells_per_location = 10  — spot de 55 µm em fígado/estroma; tumor denso pode ter mais, mas 10 é o valor típico.
  detection_alpha      = 20  — recomendado para Visium com variação técnica moderada entre spots.

Uso:  python scripts/c2l_map.py M-ST-12 M-ST-36 [--epochs 30000] [--accelerator cpu]
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from cell2location.models import Cell2location

ROOT = Path(__file__).resolve().parents[1]
C2L, RES = ROOT / "data/c2l", ROOT / "results"

ap = argparse.ArgumentParser()
ap.add_argument("samples", nargs="+")
ap.add_argument("--epochs", type=int, default=30000)
ap.add_argument("--accelerator", default="cpu")
ap.add_argument("--n-cells", type=float, default=10)
ap.add_argument("--alpha", type=float, default=20)
args = ap.parse_args()

sig = pd.read_csv(C2L / "ref_signatures.csv", index_col=0)

for s in args.samples:
    out = C2L / f"{s}_c2l.h5ad"
    if out.exists():
        print(f"{s}: já existe, a saltar"); continue
    a = sc.read_h5ad(ROOT / f"data/processed/{s}.h5ad")
    a = a[:, ~a.var_names.str.startswith("MT-")].copy()
    genes = sig.index.intersection(a.var_names)
    a = a[:, genes].copy()
    print(f"{s}: {a.n_obs} spots × {len(genes)} genes partilhados com a referência", flush=True)

    Cell2location.setup_anndata(a)
    mod = Cell2location(a, cell_state_df=sig.loc[genes], N_cells_per_location=args.n_cells, detection_alpha=args.alpha)
    mod.train(max_epochs=args.epochs, batch_size=None, train_size=1, accelerator=args.accelerator)
    mod.plot_history(1000); plt.savefig(RES / f"c2l_{s}_history.png", dpi=110); plt.close("all")

    a = mod.export_posterior(a, sample_kwargs={"num_samples": 1000, "batch_size": mod.adata.n_obs})
    ab = a.obsm["q05_cell_abundance_w_sf"].copy()
    ab.columns = a.uns["mod"]["factor_names"]
    ab.to_csv(C2L / f"{s}_abundance.csv")

    # o h5ad não aceita "/" nos nomes das colunas (ex.: "Pericytes/SMC"); o CSV acima mantém os nomes originais
    obsm = {}
    for k, v in a.obsm.items():
        if hasattr(v, "columns"):
            v = v.copy()
            v.columns = [str(c).replace("/", "_") for c in v.columns]
        obsm[k] = v
    lite = sc.AnnData(obs=a.obs.copy(), obsm=obsm, uns={"spatial": a.uns["spatial"]})
    lite.write_h5ad(out, compression="gzip")
    print(f"{s}: ok → {out}", flush=True)
