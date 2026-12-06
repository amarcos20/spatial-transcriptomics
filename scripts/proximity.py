"""Passo 3 — vizinhança e proximidade em torno do tumor: macro vs micrometástases (Fig. 6A-D do artigo).

Para cada amostra com abundâncias cell2location (data/c2l/<amostra>_abundance.csv):
  1. regiões tumorais pela anotação do patologista (Layer3): '... macrometastasis tumor' e '... micrometastasis tumor';
  2. grafo da grelha hexagonal Visium (vizinhos a (0,±2) e (±1,±1) em array_row/array_col);
  3. anéis de 1 a 3 camadas de spots à volta de cada região (o artigo estende o tumor 3 camadas);
  4. composição celular = abundância do tipo / abundância total do spot (remove o efeito da densidade celular);
  5. pontuação de proximidade = log2 (média no anel 1-3 / média no fundo do mesmo tecido, a >3 camadas de qualquer tumor).

Comparação macro vs micro: Mann-Whitney entre amostras (cada amostra = 1 observação) e, nas amostras
que têm as duas regiões, Wilcoxon emparelhado.

Saídas: results/proximity_scores.csv, results/proximity_rings.csv, results/proximity_tests.csv, results/fig_proximity_*.png
Uso: python scripts/proximity.py [--min-spots 10]
"""
import argparse
from collections import deque
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, wilcoxon

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
STEPS = [(0, 2), (0, -2), (1, 1), (1, -1), (-1, 1), (-1, -1)]
EXCLUDE = {"Necrosis", "Other"}

ap = argparse.ArgumentParser()
ap.add_argument("--min-spots", type=int, default=10, help="mínimo de spots tumorais e de spots no anel")
ap.add_argument("--maxd", type=int, default=3)
args = ap.parse_args()

ann = pd.read_csv(ROOT / "data/annotations/authors_pathology_spots.csv.gz")


def layers_from(seed_idx, adj, n):
    """distância (nº de camadas) de cada spot ao conjunto de sementes, por BFS no grafo da grelha."""
    d = np.full(n, -1)
    q = deque()
    for i in seed_idx:
        d[i] = 0
        q.append(i)
    while q:
        i = q.popleft()
        for j in adj[i]:
            if d[j] < 0:
                d[j] = d[i] + 1
                q.append(j)
    return d


rows, ring_rows = [], []
files = sorted((ROOT / "data/c2l").glob("*_abundance.csv"))
for f in files:
    s = f.name.replace("_abundance.csv", "")
    ab = pd.read_csv(f, index_col=0)
    meta = ann[ann["sample"] == s].set_index("barcode")
    obs = pd.read_csv(ROOT / f"data/c2l/{s}_coords.csv", index_col=0) if (ROOT / f"data/c2l/{s}_coords.csv").exists() else None
    if obs is None:
        import scanpy as sc
        a = sc.read_h5ad(ROOT / f"data/processed/{s}.h5ad", backed="r")
        obs = a.obs[["array_row", "array_col"]].copy()
        a.file.close()
    idx = ab.index.intersection(meta.index).intersection(obs.index)
    ab, meta, obs = ab.loc[idx], meta.loc[idx], obs.loc[idx]
    n = len(idx)
    pos = {(r, c): i for i, (r, c) in enumerate(zip(obs.array_row, obs.array_col))}
    adj = [[pos[(r + dr, c + dc)] for dr, dc in STEPS if (r + dr, c + dc) in pos] for r, c in zip(obs.array_row, obs.array_col)]

    comp = ab.div(ab.sum(axis=1).replace(0, np.nan), axis=0).fillna(0)
    l3 = meta["Layer3"].to_numpy()
    tissue = meta["Layer1"].to_numpy()
    usable = ~np.isin(l3, list(EXCLUDE))
    is_macro = np.char.endswith(l3.astype(str), "macrometastasis tumor")
    is_micro = np.char.endswith(l3.astype(str), "micrometastasis tumor")
    any_tumor = is_macro | is_micro | np.char.endswith(l3.astype(str), "Tumor cells in mucosa and submucosa")

    d_any = layers_from(np.flatnonzero(any_tumor), adj, n)
    for region, mask in [("macro", is_macro), ("micro", is_micro)]:
        if mask.sum() < args.min_spots:
            continue
        d = layers_from(np.flatnonzero(mask), adj, n)
        near = (d >= 1) & (d <= args.maxd) & ~any_tumor & usable
        far = ((d_any > args.maxd) | (d_any < 0)) & usable & (tissue == tissue[mask][0])
        if near.sum() < args.min_spots or far.sum() < args.min_spots:
            continue
        for ct in comp.columns:
            p_near, p_far = comp[ct].to_numpy()[near].mean(), comp[ct].to_numpy()[far].mean()
            rows.append(dict(sample=s, region=region, cell_type=ct, n_tumor=int(mask.sum()), n_near=int(near.sum()), n_far=int(far.sum()),
                             tumor=comp[ct].to_numpy()[mask].mean(), near=p_near, far=p_far,
                             proximity=np.log2((p_near + 1e-3) / (p_far + 1e-3))))
            for k in range(1, args.maxd + 1):
                m = (d == k) & ~any_tumor & usable
                if m.sum() >= 3:
                    ring_rows.append(dict(sample=s, region=region, cell_type=ct, layer=k, mean=comp[ct].to_numpy()[m].mean(), n=int(m.sum())))
    print(f"{s}: {n} spots, macro={int(is_macro.sum())} micro={int(is_micro.sum())}", flush=True)

sc_ = pd.DataFrame(rows)
sc_.to_csv(RES / "proximity_scores.csv", index=False)
pd.DataFrame(ring_rows).to_csv(RES / "proximity_rings.csv", index=False)

# --- testes macro vs micro por tipo celular (só amostras de fígado: pulmão tem poucas micro)
tests = []
liver = sc_[sc_["sample"].map(lambda x: ann.loc[ann["sample"] == x, "Layer1"].iloc[0] == "Liver")]
for ct, g in liver.groupby("cell_type"):
    a_ = g[g.region == "macro"].set_index("sample")["proximity"]
    b_ = g[g.region == "micro"].set_index("sample")["proximity"]
    if len(a_) < 3 or len(b_) < 3:
        continue
    both = a_.index.intersection(b_.index)
    pw = wilcoxon(a_[both], b_[both]).pvalue if len(both) >= 5 else np.nan
    tests.append(dict(cell_type=ct, n_macro=len(a_), n_micro=len(b_), n_paired=len(both), median_macro=a_.median(), median_micro=b_.median(),
                      delta=b_.median() - a_.median(), p_mwu=mannwhitneyu(a_, b_).pvalue, p_paired=pw))
T = pd.DataFrame(tests, columns=["cell_type", "n_macro", "n_micro", "n_paired", "median_macro", "median_micro", "delta", "p_mwu", "p_paired"]).sort_values("p_mwu")
T.to_csv(RES / "proximity_tests.csv", index=False)
print(T.round(3).to_string(index=False))

# --- figura: proximidade por tipo celular, macro vs micro
if len(T):
    order = T.sort_values("delta").cell_type.tolist()
    fig, ax = plt.subplots(figsize=(7, 0.32 * len(order) + 1.5))
    for i, ct in enumerate(order):
        for region, col, off in [("macro", "#E31A1C", -0.18), ("micro", "#6A3D9A", 0.18)]:
            v = liver[(liver.cell_type == ct) & (liver.region == region)]["proximity"]
            ax.scatter(v, np.full(len(v), i + off), s=14, color=col, alpha=.7, label=region if i == 0 else None)
            ax.plot([v.median()] * 2, [i + off - .15, i + off + .15], color=col, lw=2)
    ax.axvline(0, color="grey", lw=.6)
    ax.set_yticks(range(len(order))); ax.set_yticklabels(order)
    ax.set_xlabel("proximidade ao tumor (log2 anel 1-3 / fundo)"); ax.legend(frameon=False, title="região")
    plt.tight_layout(); plt.savefig(RES / "fig_proximity_macro_vs_micro.png", dpi=130); plt.close()

# --- figura: perfil por camada para a "barreira" myCAF / SPP1+ vs CD8
R = pd.DataFrame(ring_rows)
focus = [c for c in ["Myofibroblasts (myCAF)", "SPP1+ macrophages", "CD8+ T cells", "B cells"] if c in R.cell_type.unique()]
if focus:
    fig, axes = plt.subplots(1, len(focus), figsize=(3.2 * len(focus), 3), sharex=True)
    for ax, ct in zip(np.atleast_1d(axes), focus):
        for region, col in [("macro", "#E31A1C"), ("micro", "#6A3D9A")]:
            g = R[(R.cell_type == ct) & (R.region == region)].pivot(index="sample", columns="layer", values="mean")
            ax.errorbar(g.columns, g.mean(), yerr=g.sem(), color=col, marker="o", ms=3, label=f"{region} (n={len(g)})")
        ax.set_title(ct, fontsize=9); ax.set_xlabel("camadas a partir do tumor"); ax.set_xticks(range(1, args.maxd + 1))
    np.atleast_1d(axes)[0].set_ylabel("fração da composição do spot"); np.atleast_1d(axes)[0].legend(frameon=False, fontsize=7)
    plt.tight_layout(); plt.savefig(RES / "fig_proximity_rings.png", dpi=130); plt.close()
