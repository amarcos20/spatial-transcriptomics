"""Passo 2a — assinaturas de expressão por tipo celular (cell2location RegressionModel).

Entrada: data/ref/reference.h5ad (layers['counts'] = UMIs inteiras, obs['cell_type'], obs['source']).
Saída:   data/c2l/ref_signatures.csv  (genes × tipos celulares, contagens esperadas por célula)
         data/c2l/ref_model/          (modelo treinado) e results/c2l_ref_*.png (diagnóstico)

O efeito de lote entre atlas (Lee 2020 vs MacParland 2018) entra como batch_key='source';
o dador entra como covariável categórica.

Uso:  python scripts/c2l_reference.py [--epochs 250] [--accelerator auto]
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scanpy as sc
from cell2location.models import RegressionModel
from cell2location.utils.filtering import filter_genes

ROOT = Path(__file__).resolve().parents[1]
OUT, RES = ROOT / "data/c2l", ROOT / "results"
OUT.mkdir(parents=True, exist_ok=True)

ap = argparse.ArgumentParser()
ap.add_argument("--epochs", type=int, default=250)
ap.add_argument("--accelerator", default="auto")  # "gpu" no Deucalion, "cpu" aqui
ap.add_argument("--batch-size", type=int, default=2500)
args = ap.parse_args()

ref = sc.read_h5ad(ROOT / "data/ref/reference.h5ad")
ref.X = ref.layers.pop("counts")
ref.obs["donor"] = ref.obs["donor"].astype(str)
print(ref)

# genes informativos (critérios por omissão do tutorial do cell2location)
keep = filter_genes(ref, cell_count_cutoff=5, cell_percentage_cutoff2=0.03, nonz_mean_cutoff=1.12)
plt.savefig(RES / "c2l_ref_gene_filter.png", dpi=110); plt.close("all")
ref = ref[:, keep].copy()
print(f"genes após filtro: {ref.n_vars}")

RegressionModel.setup_anndata(ref, batch_key="source", labels_key="cell_type", categorical_covariate_keys=["donor"])
mod = RegressionModel(ref)
mod.train(max_epochs=args.epochs, batch_size=args.batch_size, train_size=1, lr=0.002, accelerator=args.accelerator)

mod.plot_history(20); plt.savefig(RES / "c2l_ref_history.png", dpi=110); plt.close("all")
ref = mod.export_posterior(ref, sample_kwargs={"num_samples": 1000, "batch_size": args.batch_size})
mod.plot_QC(); plt.savefig(RES / "c2l_ref_QC.png", dpi=110); plt.close("all")
mod.save(str(OUT / "ref_model"), overwrite=True)

cols = [f"means_per_cluster_mu_fg_{c}" for c in ref.uns["mod"]["factor_names"]]
sig = ref.varm["means_per_cluster_mu_fg"][cols].copy()
sig.columns = ref.uns["mod"]["factor_names"]
sig.to_csv(OUT / "ref_signatures.csv")
print("assinaturas:", sig.shape, "→", OUT / "ref_signatures.csv")
# verificação rápida: o marcador esperado deve ser máximo no seu tipo
for g, ct in [("CD8A", "CD8+ T cells"), ("SPP1", "SPP1+ macrophages"), ("ACTA2", "Myofibroblasts (myCAF)"), ("ALB", "Hepatocytes")]:
    if g in sig.index:
        print(f"  {g:6s} máximo em: {sig.loc[g].idxmax():28s} (esperado {ct})")
