"""Controlo de qualidade da deconvolução cell2location (passo 2c).

Para cada amostra em data/c2l/<amostra>_abundance.csv (q05 por spot × tipo celular):
  - concordância com a anotação do patologista: composição média por região (Layer3);
  - concordância com as assinaturas de marcadores do passo 1 (sig_tumor, sig_liver, sig_stroma), correlação de Spearman;
  - nitidez: fração do tipo dominante por spot e "fundo" (fração mediana dos 11 tipos menos abundantes do spot).
    Um modelo pouco treinado fica perto do prior e espalha ~1/22 ≈ 4,5 % por todos os tipos.
  - mapas espaciais dos tipos celulares principais.

Uso: python scripts/c2l_qc.py [amostras...] [--extra data/c2l/colab_3k]   (sem amostras: todas)
Saídas: results/c2l_qc_summary.csv, results/c2l_qc_pathology.csv, results/fig_c2l_qc_pathology.png,
        results/fig_c2l_maps_<amostra>.png
"""
import argparse
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
MAP_TYPES = ["Tumor epithelial", "Hepatocytes", "Myofibroblasts (myCAF)", "SPP1+ macrophages", "CD8+ T cells", "Kupffer cells"]
SIG = {"sig_tumor": "Tumor epithelial", "sig_liver": "Hepatocytes", "sig_stroma": "Myofibroblasts (myCAF)"}

ap = argparse.ArgumentParser()
ap.add_argument("samples", nargs="*")
ap.add_argument("--extra", nargs="*", default=[], help="outras pastas com <amostra>_abundance.csv (ex.: corridas antigas)")
args = ap.parse_args()

ann = pd.read_csv(ROOT / "data/annotations/authors_pathology_spots.csv.gz")
files = [(f, "") for f in sorted((ROOT / "data/c2l").glob("*_abundance.csv"))]
for d in args.extra:
    files += [(f, Path(d).name) for f in sorted((ROOT / d).glob("*_abundance.csv"))]


def load_obs(s, run):
    """obs com coordenadas e assinaturas do passo 1: do processed, ou do h5ad do c2l (corridas antigas)."""
    for p in [ROOT / f"data/processed/{s}.h5ad", ROOT / "data/c2l" / run / f"{s}_c2l.h5ad"]:
        if p.exists():
            import h5py
            with h5py.File(p) as f:
                return ad.io.read_elem(f["obs"])
    return None


summary, path_rows = [], []
for f, run in files:
    s = f.name.replace("_abundance.csv", "")
    if args.samples and s not in args.samples:
        continue
    label = f"{s}{' (' + run + ')' if run else ''}"
    ab = pd.read_csv(f, index_col=0)
    frac = ab.div(ab.sum(axis=1), axis=0)
    obs = load_obs(s, run)
    srt = np.sort(frac.to_numpy(), axis=1)
    row = dict(sample=s, run=run or "atual", n_spots=len(ab), cells_per_spot=ab.sum(axis=1).median(),
               top_fraction=srt[:, -1].mean(), background=np.median(srt[:, :11], axis=1).mean())
    if obs is not None:
        o = obs.reindex(ab.index)
        for sig, ct in SIG.items():
            if sig in o:
                row[f"rho_{sig}"] = spearmanr(o[sig], ab[ct], nan_policy="omit")[0]
    meta = ann[ann["sample"] == s].set_index("barcode").reindex(ab.index)
    for l3, g in frac.groupby(meta["Layer3"]):
        if len(g) >= 20:
            r = g.mean().to_dict()
            r.update(sample=label, Layer3=l3, n=len(g))
            path_rows.append(r)
    # tumor bem anotado: fração de tumor nos spots do patologista vs fora
    tum = meta["Layer3"].astype(str).str.contains("metastasis tumor")
    if tum.any():
        row["tumor_frac_in_tumor"] = frac.loc[tum.to_numpy(), "Tumor epithelial"].mean()
        row["tumor_frac_elsewhere"] = frac.loc[~tum.to_numpy(), "Tumor epithelial"].mean()
    summary.append(row)

    if obs is not None and not run:
        o = obs.reindex(ab.index)
        fig, axes = plt.subplots(1, len(MAP_TYPES), figsize=(3 * len(MAP_TYPES), 3.2))
        for ax, ct in zip(axes, MAP_TYPES):
            v = ab[ct].to_numpy()
            ax.scatter(o["array_col"], -o["array_row"], c=v, s=2.2, cmap="magma", vmin=0, vmax=np.quantile(v, .99), linewidths=0)
            ax.set_title(ct, fontsize=8); ax.set_aspect("equal"); ax.axis("off")
        fig.suptitle(f"{s}: abundância estimada (q05, células por spot)", fontsize=9)
        plt.tight_layout(); plt.savefig(RES / f"fig_c2l_maps_{s}.png", dpi=120); plt.close()
    print(label, {k: round(v, 3) if isinstance(v, float) else v for k, v in row.items()}, flush=True)

S = pd.DataFrame(summary)
S.to_csv(RES / "c2l_qc_summary.csv", index=False)
P = pd.DataFrame(path_rows)
P.to_csv(RES / "c2l_qc_pathology.csv", index=False)

# heatmap: composição média por região do patologista (média entre amostras, só corridas atuais)
cur = P[~P["sample"].str.contains(r"\(")]
if len(cur):
    cell_types = [c for c in P.columns if c not in ("sample", "Layer3", "n")]
    H = cur.groupby("Layer3")[cell_types].mean()
    H = H.loc[H.index[np.argsort(-H["Tumor epithelial"].to_numpy())]]
    fig, ax = plt.subplots(figsize=(0.38 * len(cell_types) + 3, 0.38 * len(H) + 1.8))
    im = ax.imshow(H.to_numpy(), cmap="viridis", aspect="auto")
    ax.set_xticks(range(len(cell_types))); ax.set_xticklabels(cell_types, rotation=60, ha="right", fontsize=7)
    ax.set_yticks(range(len(H))); ax.set_yticklabels(H.index, fontsize=7)
    plt.colorbar(im, ax=ax, label="fração média do spot", shrink=.7)
    ax.set_title(f"Composição por região do patologista ({cur['sample'].nunique()} amostras)", fontsize=9)
    plt.tight_layout(); plt.savefig(RES / "fig_c2l_qc_pathology.png", dpi=130); plt.close()
print(S.round(3).to_string(index=False))
