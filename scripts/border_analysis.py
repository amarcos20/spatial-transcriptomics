"""Passo 3 — exploração da fronteira tumor-estroma nas metástases hepáticas, com pontuações de marcadores.

Pergunta exploratória: ao longo da fronteira do tumor, o programa myCAF e o dos macrófagos SPP1+ sobem enquanto o
dos linfócitos T citotóxicos desce? E isto difere entre macro e micrometástases (Fig. 6 do artigo)?

Não é um teste de hipótese confirmatório: os conjuntos de marcadores são indicadores de programa, não contagens de
células, e há poucas micrometástases. A unidade estatística é a amostra (cada amostra conta uma vez por camada).

  1. validação: cada pontuação é mais alta nas regiões anotadas onde devia (fig_markers_validation.png)
  2. perfil por camada de spots à fronteira do tumor, macro vs micro (fig_border_profile.png)
  3. coexistência no anel 1-3: correlação parcial (controlando n.º de genes) por amostra (fig_ring_colocalisation.png)
  4. macro vs micro nas amostras que têm as duas (fig_macro_vs_micro.png)

Entrada: data/derived/spot_scores.csv.gz (score_markers.py)
Saída:   results/explore_*.csv e results/fig_*.png
Uso:     python scripts/border_analysis.py
"""
import os
from collections import deque
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr, wilcoxon

ROOT = Path(__file__).resolve().parents[1]
EN = os.environ.get("FIG_LANG") == "en"  # FIG_LANG=en escreve as figuras em inglês em results/en/
RES = ROOT / "results" / ("en" if EN else "")
RES.mkdir(exist_ok=True)
T = lambda pt, en: en if EN else pt  # noqa: E731
STEPS = [(0, 2), (0, -2), (1, 1), (1, -1), (-1, 1), (-1, -1)]  # vizinhança hexagonal do Visium
SETS = ["tumor", "myCAF", "SPP1_mac", "macrofago", "T_citotoxica", "T_geral", "hepatocito"]
LABEL = {"tumor": T("Tumor", "Tumour"), "myCAF": "myCAF", "SPP1_mac": T("Macrófagos SPP1⁺", "SPP1⁺ macrophages"),
         "macrofago": T("Macrófagos (geral)", "Macrophages (all)"), "T_citotoxica": T("T citotóxicas / NK", "Cytotoxic T / NK"),
         "T_geral": T("T (geral)", "T cells (all)"), "hepatocito": T("Hepatócitos", "Hepatocytes")}
COL = {"tumor": "#D62728", "myCAF": "#1F77B4", "SPP1_mac": "#FF7F0E", "T_citotoxica": "#2CA02C", "T_geral": "#7F7F7F"}
EXCLUDE = {"Necrosis", "Other"}
INSIDE, OUTSIDE, RING = 4, 8, (1, 3)
rng = np.random.default_rng(0)

plt.rcParams.update({"figure.dpi": 130, "axes.spines.top": False, "axes.spines.right": False, "font.size": 9})
df = pd.read_csv(ROOT / "data/derived/spot_scores.csv.gz")


def bfs(seeds, adj, n, labels=None):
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


def boot_ci(x, n=2000):
    x = np.asarray(x, float)
    if len(x) < 3:
        return np.nan, np.nan
    m = rng.choice(x, (n, len(x))).mean(1)
    return np.percentile(m, 2.5), np.percentile(m, 97.5)


def partial_rho(x, y, z):
    """Spearman parcial: correlação de Pearson dos resíduos dos ranks depois de retirar o rank de z."""
    rx, ry, rz = rankdata(x), rankdata(y), rankdata(z)
    A = np.c_[np.ones_like(rz), rz]
    ex = rx - A @ np.linalg.lstsq(A, rx, rcond=None)[0]
    ey = ry - A @ np.linalg.lstsq(A, ry, rcond=None)[0]
    return np.corrcoef(ex, ey)[0, 1]


# ---------------------------------------------------------------- 1. validação por região anotada
grp = df[~df.Layer3.isin(EXCLUDE)].copy()
z = grp.groupby("sample")[SETS].transform(lambda c: (c - c.mean()) / c.std())
grp[SETS] = z
val = grp.groupby("Layer3")[SETS].mean()
n_spots = grp.groupby("Layer3").size()
val = val[n_spots >= 200].sort_values("tumor", ascending=False)
val.to_csv(RES / "explore_validation.csv")
fig, ax = plt.subplots(figsize=(8.5, 6))
im = ax.imshow(val.to_numpy(), cmap="RdBu_r", vmin=-1.5, vmax=1.5, aspect="auto")
ax.set_xticks(range(len(SETS)), [LABEL[s] for s in SETS], rotation=35, ha="right")
ax.set_yticks(range(len(val)), [f"{i}  (n={n_spots[i]:,})" for i in val.index])
for i in range(val.shape[0]):
    for j in range(val.shape[1]):
        ax.text(j, i, f"{val.iat[i, j]:.1f}", ha="center", va="center", fontsize=7)
ax.set_title(T("Pontuação média (z por amostra) por região anotada", "Mean score (z per sample) by annotated region"), fontsize=10)
fig.colorbar(im, ax=ax, shrink=0.6, label=T("z médio", "mean z"))
fig.tight_layout()
fig.savefig(RES / "fig_markers_validation.png")
plt.close(fig)

# ---------------------------------------------------------------- 2-4. fronteira, só metástases hepáticas
prof_rows, ring_rows, foc_rows = [], [], []
for s, g in df[df.Layer1 == "Liver"].groupby("sample"):
    g = g.reset_index(drop=True)
    l3 = g.Layer3.astype(str)
    macro = l3.str.endswith("macrometastasis tumor").to_numpy()
    micro = l3.str.endswith("micrometastasis tumor").to_numpy()
    tumor = macro | micro
    usable = ~l3.isin(EXCLUDE).to_numpy()
    if tumor.sum() < 3 or s.startswith("IX_"):  # IX_*: Visium FFPE antigo, profundidade muito baixa
        continue
    n = len(g)
    pos = {(r, c): i for i, (r, c) in enumerate(zip(g.array_row, g.array_col))}
    adj = [[pos[(r + dr, c + dc)] for dr, dc in STEPS if (r + dr, c + dc) in pos] for r, c in zip(g.array_row, g.array_col)]
    d_out, _ = bfs(np.flatnonzero(tumor), adj, n)
    d_in, _ = bfs(np.flatnonzero(~tumor), adj, n)
    signed = np.where(tumor, -(d_in - 1), d_out)
    comp = components(tumor, adj)
    nd, nc = bfs(np.flatnonzero(tumor), adj, n, labels=comp)
    kind_c = {c: ("micro" if micro[comp == c].mean() > 0.5 else "macro") for c in range(comp.max() + 1)}
    kind = np.array([kind_c.get(c, "") for c in nc])
    Z = g[SETS].apply(lambda c: (c - c[usable].mean()) / c[usable].std())
    for region in ["macro", "micro"]:
        for k in range(-INSIDE, OUTSIDE + 1):
            m = usable & (signed == k) & (kind == region)
            if m.sum() >= 3:
                prof_rows.append(dict(sample=s, region=region, layer=k, n_spots=int(m.sum()), **Z[m].mean().to_dict()))
        ring = usable & ~tumor & (nd >= RING[0]) & (nd <= RING[1]) & (kind == region)
        if ring.sum() >= 5:
            r = dict(sample=s, region=region, n_ring=int(ring.sum()), **{f"mean_{c}": Z.loc[ring, c].mean() for c in SETS})
            for a_, b_ in [("myCAF", "T_citotoxica"), ("SPP1_mac", "T_citotoxica"), ("myCAF", "SPP1_mac"), ("T_geral", "T_citotoxica")]:
                if ring.sum() >= 20:
                    r[f"rho_{a_}_{b_}"] = partial_rho(g.loc[ring, a_], g.loc[ring, b_], g.loc[ring, "n_genes"])
            ring_rows.append(r)

prof = pd.DataFrame(prof_rows)
ring = pd.DataFrame(ring_rows)
prof.to_csv(RES / "explore_border_profile_by_sample.csv", index=False)
ring.to_csv(RES / "explore_ring_by_sample.csv", index=False)

# ---- perfil por camada (média das amostras, IC por bootstrap sobre amostras)
fig, axes = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
summ = []
for ax, region in zip(axes, ["macro", "micro"]):
    p = prof[prof.region == region]
    for c in ["tumor", "myCAF", "SPP1_mac", "T_citotoxica", "T_geral"]:
        xs, ms, lo, hi = [], [], [], []
        for k, gk in p.groupby("layer"):
            if gk["sample"].nunique() < 3:
                continue
            l, h = boot_ci(gk[c])
            xs.append(k); ms.append(gk[c].mean()); lo.append(l); hi.append(h)
            summ.append(dict(region=region, score=c, layer=k, n_samples=gk["sample"].nunique(), mean_z=gk[c].mean(), ci_lo=l, ci_hi=h))
        ax.plot(xs, ms, "-o", ms=3, color=COL[c], label=LABEL[c], lw=1.6)
        ax.fill_between(xs, lo, hi, color=COL[c], alpha=0.15, lw=0)
    ax.axvline(-0.5, color="k", lw=0.8, ls="--")
    ax.axhline(0, color="#999", lw=0.5)
    ns = p["sample"].nunique()
    ax.set_title(f"{T('Macrometástases' if region == 'macro' else 'Micrometástases', 'Macrometastases' if region == 'macro' else 'Micrometastases')} ({ns} {T('amostras', 'samples')})")
    ax.set_xlabel(T("camadas de spots à fronteira  (< 0 dentro do tumor, > 0 fora)", "spot layers from the tumour border  (< 0 inside, > 0 outside)"))
axes[0].set_ylabel(T("pontuação (z por amostra)", "score (z per sample)"))
axes[0].legend(frameon=False, fontsize=8, loc="upper right")
fig.suptitle(T("Perfil da fronteira tumor-estroma em metástases hepáticas (média das amostras, IC 95% por bootstrap)", "Tumour-stroma border profile in liver metastases (mean of samples, 95% bootstrap CI)"), y=1.0)
fig.tight_layout()
fig.savefig(RES / "fig_border_profile.png")
plt.close(fig)
pd.DataFrame(summ).to_csv(RES / "explore_border_profile.csv", index=False)

# ---- coexistência no anel 1-3, por amostra
tests = []
fig, axes = plt.subplots(1, 3, figsize=(10, 3.6), sharey=True)
for ax, (a_, b_) in zip(axes, [("myCAF", "T_citotoxica"), ("SPP1_mac", "T_citotoxica"), ("myCAF", "SPP1_mac")]):
    col = f"rho_{a_}_{b_}"
    for j, region in enumerate(["macro", "micro"]):
        v = ring.loc[ring.region == region, col].dropna()
        ax.scatter(np.full(len(v), j) + rng.uniform(-0.12, 0.12, len(v)), v, s=22, color="#1F77B4" if j == 0 else "#D62728", alpha=0.8)
        if len(v):
            ax.hlines(v.median(), j - 0.25, j + 0.25, color="k", lw=1.5)
        p = wilcoxon(v).pvalue if len(v) >= 6 else np.nan
        tests.append(dict(pair=f"{a_} vs {b_}", region=region, n_samples=len(v), median_rho=v.median() if len(v) else np.nan, wilcoxon_p=p))
    ax.axhline(0, color="#999", lw=0.6)
    ax.set_xticks([0, 1], ["macro", "micro"])
    ax.set_title(f"{LABEL[a_]} × {LABEL[b_]}", fontsize=9)
axes[0].set_ylabel("Spearman parcial por amostra\n(controlado por n.º de genes)")
fig.suptitle("Coexistência dentro do anel 1-3 à volta do tumor (cada ponto é uma amostra)", y=1.0)
fig.tight_layout()
fig.savefig(RES / "fig_ring_colocalisation.png")
plt.close(fig)
pd.DataFrame(tests).to_csv(RES / "explore_ring_tests.csv", index=False)

# ---- macro vs micro, nas amostras que têm as duas
wide = ring.pivot(index="sample", columns="region", values=[f"mean_{c}" for c in SETS]).dropna()
pair_tests = []
fig, axes = plt.subplots(1, 4, figsize=(11, 3.4))
for ax, c in zip(axes, ["myCAF", "SPP1_mac", "T_citotoxica", "T_geral"]):
    a_, b_ = wide[(f"mean_{c}", "macro")], wide[(f"mean_{c}", "micro")]
    for x, y in zip(a_, b_):
        ax.plot([0, 1], [x, y], "-o", color=COL[c], alpha=0.6, ms=3)
    p = wilcoxon(a_, b_).pvalue if len(a_) >= 6 else np.nan
    pair_tests.append(dict(score=c, n_samples=len(a_), median_macro=a_.median(), median_micro=b_.median(), wilcoxon_p=p))
    ax.set_xticks([0, 1], ["macro", "micro"])
    ax.set_title(f"{LABEL[c]}\np = {p:.2g} (n = {len(a_)})", fontsize=9)
    ax.axhline(0, color="#999", lw=0.5)
axes[0].set_ylabel("média no anel 1-3 (z por amostra)")
fig.suptitle("Anel à volta de macro e de micrometástases na mesma amostra (Wilcoxon emparelhado)", y=1.02)
fig.tight_layout()
fig.savefig(RES / "fig_macro_vs_micro.png")
plt.close(fig)
pd.DataFrame(pair_tests).to_csv(RES / "explore_macro_vs_micro.csv", index=False)

print(pd.DataFrame(tests).round(3).to_string())
print(pd.DataFrame(pair_tests).round(3).to_string())
print("amostras com fronteira:", prof["sample"].nunique(), " com macro:", prof[prof.region == "macro"]["sample"].nunique(),
      " com micro:", prof[prof.region == "micro"]["sample"].nunique())
