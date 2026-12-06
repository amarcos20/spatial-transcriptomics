"""Passo 2b — deconvolução espacial com cell2location.

Para cada amostra: carrega data/processed/<sample>.h5ad (contagens brutas), cruza genes com as assinaturas,
treina o modelo Cell2location e guarda a abundância estimada de cada tipo celular por spot.

Saída: data/c2l/<sample>_c2l.h5ad  (obsm q05/q50/q95_cell_abundance_w_sf; sem a matriz, para ser leve)
       data/c2l/<sample>_abundance.csv (q05 por spot × tipo celular — estimativa conservadora)
       results/c2l_<sample>_history.png

Hiperparâmetros (justificação no notebook 02):
  N_cells_per_location = 10  — spot de 55 µm em fígado/estroma; tumor denso pode ter mais, mas 10 é o valor típico.
  detection_alpha      = 20  — recomendado para Visium com variação técnica moderada entre spots.

Memória (RTX 3070 Laptop, 8 GB): o treino com o conjunto inteiro gasta ~0,7 MB de VRAM por spot (8,2 mil spots ≈ 5,8 GB),
por isso acima de --max-spots treina em minilotes de spots (cada época percorre todos os spots uma vez).
Cada passo custa ~0,25-0,3 s quase independentemente do tamanho do lote, por isso usar o menor número de lotes que caiba:
conjunto inteiro ≈ 0,26 s/época (8,2-8,5 mil spots); 2 minilotes ≈ 0,55-0,8 s/época.
Com 8,8 mil spots em conjunto inteiro a VRAM chega a 7,6/8 GB e o driver do Windows passa a usar a RAM partilhada:
1-1,7 s/época, mais lento que os minilotes. Daí o limite de 8500.
Os quantis do posterior saem directamente do guia (use_quantiles): sem as 1000 amostras, que chegavam a 10 GB de RAM.

Uso:  python scripts/c2l_map.py M-ST-12 M-ST-36 [--epochs 30000] [--accelerator auto|gpu|cpu] [--max-spots 8500]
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
ap.add_argument("--accelerator", default="auto")
ap.add_argument("--n-cells", type=float, default=10)
ap.add_argument("--alpha", type=float, default=20)
ap.add_argument("--max-spots", type=int, default=8500, help="acima disto treina em minilotes (0 = sempre o conjunto inteiro)")
ap.add_argument("--post-batch", type=int, default=2048, help="spots por lote no cálculo dos quantis do posterior")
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
    if hasattr(a.X, "toarray"):
        a.X = a.X.toarray().astype(np.float32)  # densa: os minilotes de matriz esparsa eram ~6x mais lentos
    print(f"{s}: {a.n_obs} spots × {len(genes)} genes partilhados com a referência", flush=True)

    Cell2location.setup_anndata(a)
    mod = Cell2location(a, cell_state_df=sig.loc[genes], N_cells_per_location=args.n_cells, detection_alpha=args.alpha)
    n_batches = int(np.ceil(a.n_obs / args.max_spots)) if args.max_spots else 1
    bs = None if n_batches == 1 else int(np.ceil(a.n_obs / n_batches))
    print(f"{s}: {'conjunto inteiro' if bs is None else f'{n_batches} minilotes de {bs} spots'}, {args.epochs} épocas", flush=True)
    mod.train(max_epochs=args.epochs, batch_size=bs, train_size=1, accelerator=args.accelerator)
    mod.plot_history(1000); plt.savefig(RES / f"c2l_{s}_history.png", dpi=110); plt.close("all")

    a = mod.export_posterior(a, use_quantiles=True, add_to_obsm=["q05", "q50", "q95"],
                             sample_kwargs={"batch_size": args.post_batch})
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
