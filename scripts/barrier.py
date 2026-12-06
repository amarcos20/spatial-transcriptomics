"""Passo 4 — a barreira myCAF/SPP1⁺ exclui os linfócitos T CD8⁺ do tumor?

Para cada metástase hepática com abundâncias cell2location (data/c2l/<amostra>_abundance.csv):
  1. tumor = spots com Layer3 '... macrometastasis tumor' ou '... micrometastasis tumor' (anotação do patologista);
  2. distância com sinal à fronteira, em camadas de spots da grelha hexagonal:
       0 = spot tumoral na fronteira, -1, -2, … = para dentro do tumor; 1, 2, … = para fora (tecido não tumoral);
  3. perfil da composição (fração do spot) ao longo dessa distância, separado por macro e micrometástases;
  4. por foco tumoral (componente conexa de spots tumorais), compara a barreira no anel 1-2 com os CD8⁺ dentro do foco:
       barreira  = fração média de myCAF + macrófagos SPP1⁺ no anel 1-2 (spots não tumorais mais próximos desse foco);
       CD8 dentro = fração média de CD8⁺ nos spots tumorais do foco;
     modelo misto CD8_dentro ~ barreira + tipo (macro/micro) + log(tamanho), com intercepto aleatório por amostra.
     Hipótese da barreira: coeficiente da barreira negativo.

Nota sobre composição: as frações somam 1, por isso no anel mais myCAF implica menos CD8 por construção.
Por isso o teste principal usa os CD8⁺ *dentro* do tumor (outros spots) e não a razão dentro/anel.

Saídas: results/barrier_profile.csv, results/barrier_foci.csv, results/barrier_model.txt,
        results/fig_barrier_profile.png, results/fig_barrier_profile_cells.png, results/fig_barrier_foci.png
Uso: python scripts/barrier.py [--min-foci-spots 3] [--ring 2]
"""
import argparse
from collections import deque
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
STEPS = [(0, 2), (0, -2), (1, 1), (1, -1), (-1, 1), (-1, -1)]
EXCLUDE = {"Necrosis", "Other"}
MYCAF, SPP1, CD8 = "Myofibroblasts (myCAF)", "SPP1+ macrophages", "CD8+ T cells"
FOCUS = [MYCAF, SPP1, CD8, "CD4+ T cells", "Tregs", "Kupffer cells", "Hepatocytes", "Tumor epithelial"]

ap = argparse.ArgumentParser()
ap.add_argument("--min-foci-spots", type=int, default=3, help="tamanho mínimo de um foco tumoral (spots)")
ap.add_argument("--min-ring-spots", type=int, default=5)
ap.add_argument("--ring", type=int, default=2, help="camadas do anel à volta de cada foco")
ap.add_argument("--inside", type=int, default=4, help="camadas para dentro do tumor no perfil")
ap.add_argument("--outside", type=int, default=8, help="camadas para fora do tumor no perfil")
args = ap.parse_args()

ann = pd.read_csv(ROOT / "data/annotations/authors_pathology_spots.csv.gz")


def bfs(seeds, adj, n, labels=None):
    """distância em camadas ao conjunto de sementes; com labels, devolve também a semente mais próxima (rótulo)."""
    d = np.full(n, -1)
    lab = np.full(n, -1) if labels is not None else None
    q = deque()
    for i in seeds:
        d[i] = 0
        if lab is not None:
            lab[i] = labels[i]
        q.append(i)
    while q:
        i = q.popleft()
        for j in adj[i]:
            if d[j] < 0:
                d[j] = d[i] + 1
                if lab is not None:
                    lab[j] = lab[i]
                q.append(j)
    return d, lab


def components(mask, adj):
    """componentes conexas dos spots em mask (rótulo -1 fora)."""
    comp = np.full(len(mask), -1)
    k = 0
    for s in np.flatnonzero(mask):
        if comp[s] >= 0:
            continue
        comp[s] = k
        q = deque([s])
        while q:
            i = q.popleft()
            for j in adj[i]:
                if mask[j] and comp[j] < 0:
                    comp[j] = k
                    q.append(j)
        k += 1
    return comp


prof_rows, foci_rows = [], []
for f in sorted((ROOT / "data/c2l").glob("*_abundance.csv")):
    s = f.name.replace("_abundance.csv", "")
    meta = ann[ann["sample"] == s].set_index("barcode")
    if meta.empty or (meta["Layer1"] != "Liver").mean() > 0.5:
        continue
    ab = pd.read_csv(f, index_col=0)
    coords = ROOT / f"data/c2l/{s}_coords.csv"
    if coords.exists():
        obs = pd.read_csv(coords, index_col=0)
    else:
        import anndata as ad
        a = ad.read_h5ad(ROOT / f"data/processed/{s}.h5ad", backed="r")
        obs = a.obs[["array_row", "array_col"]].copy()
        a.file.close()
        obs.to_csv(coords)
    idx = ab.index.intersection(meta.index).intersection(obs.index)
    ab, meta, obs = ab.loc[idx], meta.loc[idx], obs.loc[idx]
    n = len(idx)
    pos = {(r, c): i for i, (r, c) in enumerate(zip(obs.array_row, obs.array_col))}
    adj = [[pos[(r + dr, c + dc)] for dr, dc in STEPS if (r + dr, c + dc) in pos] for r, c in zip(obs.array_row, obs.array_col)]

    frac = ab.div(ab.sum(axis=1).replace(0, np.nan), axis=0).fillna(0)
    l3 = meta["Layer3"].astype(str)
    usable = ~l3.isin(EXCLUDE).to_numpy()
    is_macro = l3.str.endswith("macrometastasis tumor").to_numpy()
    is_micro = l3.str.endswith("micrometastasis tumor").to_numpy()
    tumor = is_macro | is_micro
    if tumor.sum() == 0:
        continue

    # distância com sinal: fora = distância ao tumor; dentro = -(distância ao não-tumor - 1)
    d_out, _ = bfs(np.flatnonzero(tumor), adj, n)
    d_in, _ = bfs(np.flatnonzero(~tumor), adj, n)
    signed = np.where(tumor, -(d_in - 1), d_out)
    signed = np.where(tumor & (d_in < 0), -99, signed)  # tumor sem vizinhos não tumorais na secção

    # focos tumorais, rotulados macro/micro pela maioria; anel = spots não tumorais cujo foco mais próximo é este
    comp = components(tumor, adj)
    nearest_d, nearest_c = bfs(np.flatnonzero(tumor), adj, n, labels=comp)
    for c in range(comp.max() + 1):
        m = comp == c
        kind = "micro" if is_micro[m].mean() > 0.5 else "macro"
        ring = ~tumor & usable & (nearest_c == c) & (nearest_d >= 1) & (nearest_d <= args.ring)
        if m.sum() < args.min_foci_spots or ring.sum() < args.min_ring_spots:
            continue
        foci_rows.append(dict(sample=s, focus=c, kind=kind, n_tumor=int(m.sum()), n_ring=int(ring.sum()),
                              barrier=frac.loc[ring, [MYCAF, SPP1]].sum(axis=1).mean(),
                              mycaf_ring=frac.loc[ring, MYCAF].mean(), spp1_ring=frac.loc[ring, SPP1].mean(),
                              cd8_ring=frac.loc[ring, CD8].mean(), cd8_in=frac.loc[m, CD8].mean(),
                              cd8_in_cells=ab.loc[m, CD8].mean()))

    # perfil por camada, para cada tipo de região: usa só os spots cujo foco mais próximo é desse tipo
    kind_of_comp = {c: ("micro" if is_micro[comp == c].mean() > 0.5 else "macro") for c in range(comp.max() + 1)}
    kind = np.array([kind_of_comp.get(c, "") for c in nearest_c])
    keep = usable & (signed >= -args.inside) & (signed <= args.outside)
    for region in ["macro", "micro"]:
        for k in range(-args.inside, args.outside + 1):
            m = keep & (signed == k) & (kind == region)
            if m.sum() < 3:
                continue
            row = dict(sample=s, region=region, layer=k, n=int(m.sum()))
            row.update(frac.loc[m, FOCUS].mean().to_dict())
            row.update({f"cells::{ct}": v for ct, v in ab.loc[m, FOCUS].mean().items()})
            prof_rows.append(row)
    print(f"{s}: {n} spots, {comp.max() + 1} focos tumorais "
          f"({sum(1 for r in foci_rows if r['sample'] == s)} com anel suficiente)", flush=True)

P, F = pd.DataFrame(prof_rows), pd.DataFrame(foci_rows)
P.to_csv(RES / "barrier_profile.csv", index=False)
F.to_csv(RES / "barrier_foci.csv", index=False)

# --- modelo misto por foco
lines = [f"{len(F)} focos em {F['sample'].nunique()} amostras ({(F.kind == 'macro').sum()} macro, {(F.kind == 'micro').sum()} micro)\n"]
F["log_size"] = np.log10(F.n_tumor)
F["z_barrier"] = (F.barrier - F.barrier.mean()) / F.barrier.std()
for formula in ["cd8_in ~ z_barrier + kind + log_size", "cd8_in ~ z_barrier * kind + log_size", "cd8_ring ~ z_barrier + kind + log_size"]:
    try:
        fit = smf.mixedlm(formula, F, groups=F["sample"]).fit(reml=True)
        lines += [f"== {formula}  (intercepto aleatório por amostra)", fit.summary().as_text(), ""]
    except Exception as e:  # poucos grupos ou matriz singular
        lines += [f"== {formula}: falhou ({e})", ""]
lines.append("Spearman por amostra (CD8 dentro vs barreira):")
for s, g in F.groupby("sample"):
    if len(g) >= 5:
        r, p = spearmanr(g.barrier, g.cd8_in)
        lines.append(f"  {s}: rho={r:+.2f} p={p:.3g} (n={len(g)})")
(RES / "barrier_model.txt").write_text("\n".join(lines))
print("\n".join(lines))

# --- figura 1: perfil ao longo da distância à fronteira (frações; e, como controlo, células por spot)
show = [MYCAF, SPP1, CD8, "Tumor epithelial"]
for prefix, ylabel, fname in [("", "fração da composição do spot", "fig_barrier_profile.png"),
                              ("cells::", "células por spot (q05)", "fig_barrier_profile_cells.png")]:
    fig, axes = plt.subplots(1, len(show), figsize=(3.3 * len(show), 3.1), sharex=True)
    for ax, ct in zip(axes, show):
        for region, col in [("macro", "#E31A1C"), ("micro", "#6A3D9A")]:
            g = P[P.region == region].pivot_table(index="sample", columns="layer", values=prefix + ct)
            if g.empty:
                continue
            ax.errorbar(g.columns, g.mean(), yerr=g.sem(), color=col, marker="o", ms=3, lw=1.2, label=f"{region} (n={len(g)})")
        ax.axvspan(-args.inside - 0.5, 0.5, color="grey", alpha=.12, lw=0)
        ax.set_title(ct, fontsize=9); ax.set_xlabel("camadas à fronteira (≤0 = tumor)")
        ax.set_xticks(range(-args.inside, args.outside + 1, 2))
    axes[0].set_ylabel(ylabel); axes[0].legend(frameon=False, fontsize=7)
    plt.tight_layout(); plt.savefig(RES / fname, dpi=130); plt.close()

# --- figura 2: barreira no anel vs CD8 dentro de cada foco
fig, ax = plt.subplots(figsize=(4.4, 3.8))
for kind, col in [("macro", "#E31A1C"), ("micro", "#6A3D9A")]:
    g = F[F.kind == kind]
    ax.scatter(g.barrier, g.cd8_in, s=8 + 4 * np.sqrt(g.n_tumor), color=col, alpha=.6, label=f"{kind} (n={len(g)})")
ax.set_xlabel("barreira no anel 1-%d (fração myCAF + SPP1⁺)" % args.ring); ax.set_ylabel("CD8⁺ dentro do foco (fração)")
ax.legend(frameon=False, fontsize=8)
plt.tight_layout(); plt.savefig(RES / "fig_barrier_foci.png", dpi=130); plt.close()
