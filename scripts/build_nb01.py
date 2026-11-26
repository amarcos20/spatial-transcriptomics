"""Gera notebooks/01_explorar_dados_espaciais.ipynb (exploração visual de amostras Visium do GSE294385)."""
import sys
from pathlib import Path

import nbformat as nbf

ROOT = Path(__file__).resolve().parents[1]
nb = nbf.v4.new_notebook()
C = []


def md(s):
    C.append(nbf.v4.new_markdown_cell(s.strip()))


def code(s):
    C.append(nbf.v4.new_code_cell(s.strip()))


md("""
# 01 — O que é, afinal, um dado de transcriptómica espacial?

**Dados:** GSE294385 — Liu *et al.*, *Spatial multi-omics landscape of colorectal cancer macro- and micrometastases*, Cancer Cell (2026).
**Plataforma:** 10x Visium (spots de 55 µm; ~1–10 células por spot).

**Pergunta biológica (para os notebooks seguintes):** no CRC, CAFs e macrófagos na fronteira do tumor
formam uma barreira que exclui os linfócitos T CD8⁺?

Este notebook só olha para os dados em várias "dimensões":

| Dimensão | O que é | Secção |
|---|---|---|
| Matriz | spots × genes (contagens) | 1 |
| Grelha física | cada spot tem `array_row/array_col` e coordenadas em píxeis | 2 |
| Imagem | H&E alinhada com os spots | 3 |
| Expressão no espaço | um gene = uma imagem | 4–5 |
| Espaço de expressão | PCA → UMAP → clusters | 6 |
| Ponte expressão ↔ espaço | clusters de volta ao tecido | 7 |
| Grafo espacial | vizinhos, autocorrelação (Moran's I), vizinhança entre clusters | 8 |
| 3D | x, y e expressão como altura | 9 |
""")

code("""
from pathlib import Path
import warnings; warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, scipy.sparse as sp
import matplotlib.pyplot as plt
import scanpy as sc, squidpy as sq

sc.settings.set_figure_params(dpi=90, frameon=False, facecolor="white")
RAW = Path("../data/raw")
SAMPLES = {"IX_56688": RAW / "GSM8903657/IX_56688", "M-ST-12": RAW / "GSM8903667/M-ST-12"}
for k, v in SAMPLES.items():
    print(k, sorted(p.name for p in v.rglob("*") if p.is_file()))
""")

md("""
## 1. A matriz: spots × genes

Um ensaio Visium dá uma matriz de contagens, igual a scRNA-seq, mas cada linha é um **spot** (não uma célula)
e cada spot tem uma posição. Estas amostras são FFPE com sondas (*probe-based*), por isso o painel tem ~18 000 genes.
""")

code('''
import json
from matplotlib.image import imread

def read_visium_mtx(path, library_id):
    """Lê um output Space Ranger com filtered_feature_bc_matrix/ (mtx) em vez de .h5."""
    a = sc.read_10x_mtx(path / "filtered_feature_bc_matrix", var_names="gene_symbols")
    pos = pd.read_csv(path / "spatial/tissue_positions.csv", index_col=0)
    a.obs = a.obs.join(pos)
    a.obsm["spatial"] = a.obs[["pxl_col_in_fullres", "pxl_row_in_fullres"]].to_numpy()
    sf = json.loads((path / "spatial/scalefactors_json.json").read_text())
    imgs = {k: imread(path / f"spatial/tissue_{k}_image.png") for k in ("hires", "lowres")}
    a.uns["spatial"] = {library_id: {"images": imgs, "scalefactors": sf}}
    return a
''')

code("""
ads = {}
for name, path in SAMPLES.items():
    a = read_visium_mtx(path, library_id=name)
    a.var_names_make_unique()
    a.obs["sample"] = name
    ads[name] = a
    X = a.X
    print(f"{name}: {a.n_obs} spots × {a.n_vars} genes | esparsidade = {1 - X.nnz / np.prod(X.shape):.1%} | "
          f"mediana UMIs/spot = {np.median(np.asarray(X.sum(1)).ravel()):.0f}")
ads["M-ST-12"]
""")

md("O objeto `AnnData` guarda tudo: `X` (contagens), `obs` (metadados por spot), `obsm['spatial']` (coordenadas) e `uns['spatial']` (imagens + fatores de escala).")

code("""
a = ads["M-ST-12"]
print(a.obs.head())
print("\\nobsm['spatial'] (x, y em píxeis da imagem full-res):\\n", a.obsm["spatial"][:5])
print("\\nuns['spatial'] keys:", list(a.uns["spatial"]["M-ST-12"].keys()))
print("scalefactors:", a.uns["spatial"]["M-ST-12"]["scalefactors"])
""")

code("""
fig, ax = plt.subplots(1, 3, figsize=(15, 3.6))
a = ads["M-ST-12"]
tc = np.asarray(a.X.sum(1)).ravel(); ng = np.asarray((a.X > 0).sum(1)).ravel()
ax[0].hist(np.log10(tc + 1), bins=60, color="#4C72B0"); ax[0].set(title="log10 UMIs por spot", xlabel="log10(UMI+1)")
ax[1].hist(ng, bins=60, color="#55A868"); ax[1].set(title="genes detetados por spot")
dense = a.X[:300, :300].toarray()
ax[2].imshow(np.log1p(dense), aspect="auto", cmap="magma"); ax[2].set(title="pedaço da matriz (300 spots × 300 genes)", xlabel="genes", ylabel="spots")
plt.tight_layout()
""")

md("""
## 2. A grelha física

O chip Visium tem uma grelha **hexagonal** de ~5 000 spots (cada linha desfasada da seguinte).
`tissue_positions.csv` lista *todos* os spots do chip, incluindo os que ficam fora do tecido (`in_tissue = 0`).
""")

code("""
fig, axes = plt.subplots(1, 2, figsize=(13, 6))
for ax, (name, path) in zip(axes, SAMPLES.items()):
    pos = pd.read_csv(path / "spatial/tissue_positions.csv")
    ax.scatter(pos.array_col, -pos.array_row, s=4, c=np.where(pos.in_tissue == 1, "#C44E52", "#D0D0D0"))
    ax.set(title=f"{name}: {pos.in_tissue.sum()} / {len(pos)} spots no tecido", xlabel="array_col", ylabel="−array_row")
    ax.set_aspect(np.sqrt(3))  # passo entre linhas = 86.6 µm, entre colunas = 50 µm
plt.tight_layout()

# zoom para ver o padrão hexagonal: centros a 100 µm, spots com 55 µm de diâmetro
pos = pd.read_csv(SAMPLES["M-ST-12"] / "spatial/tissue_positions.csv")
z = pos.query("array_row < 6 and array_col < 16")
x_um, y_um = z.array_col * 50, z.array_row * 50 * np.sqrt(3)
fig, ax = plt.subplots(figsize=(8, 3.5))
for xi, yi in zip(x_um, y_um): ax.add_patch(plt.Circle((xi, -yi), 27.5, color="#8172B2"))
for (_, r), xi, yi in zip(z.iterrows(), x_um, y_um):
    ax.annotate(f"{r.array_row},{r.array_col}", (xi, -yi), fontsize=6, ha="center", va="center", color="white")
ax.set(xlim=(-50, 800), ylim=(-5.5 * 86.6 - 50, 50), xlabel="µm", ylabel="µm", title="zoom: spots de 55 µm, centros a 100 µm (labels = row,col)")
ax.set_aspect("equal")
""")

md("""
## 3. A imagem H&E e o alinhamento

Os spots são sobrepostos à imagem através de `obsm['spatial']` × `tissue_hires_scalef`.
Cada círculo tem 55 µm — o diâmetro em píxeis está em `spot_diameter_fullres`.
""")

code("""
fig, axes = plt.subplots(1, 4, figsize=(20, 5))
for i, (name, a) in enumerate(ads.items()):
    img = a.uns["spatial"][name]["images"]["hires"]
    axes[2 * i].imshow(img); axes[2 * i].set_title(f"{name}: H&E (hires)"); axes[2 * i].axis("off")
    sc.pl.spatial(a, img_key="hires", library_id=name, alpha=0.4, ax=axes[2 * i + 1], show=False, title=f"{name}: spots sobre H&E")
plt.tight_layout()
""")

md("""
## 4. Controlo de qualidade no espaço

Métricas por spot mostradas **no tecido**: zonas com poucas UMIs costumam ser necrose, gordura, muco ou bordos rasgados.
""")

code("""
for name, a in ads.items():
    a.var["mt"] = a.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], inplace=True, percent_top=None)
    print(name, "| genes MT- no painel:", int(a.var.mt.sum()))
    sc.pl.spatial(a, library_id=name, color=["total_counts", "n_genes_by_counts"], cmap="viridis", size=1.4, ncols=2, alpha_img=0.5)
""")

md("""
## 5. Um gene = uma imagem

**Primeiro: que tecido é cada amostra?** O GEO não diz se a amostra é tumor primário, metástase hepática ou pulmonar.
Os genes do tecido hospedeiro mostram-no:
- fígado: `ALB`, `APOA1`
- pulmão: `SFTPC`, `SFTPB`
- cólon normal: `CA1`, `MUC2`
- células epiteliais tumorais de CRC: `CEACAM5`, `EPCAM`
""")

code("""
TISSUE = ["ALB", "APOA1", "SFTPC", "SFTPB", "CA1", "MUC2", "CEACAM5", "EPCAM"]
for name, a in ads.items():
    a.layers["counts"] = a.X.copy()
    sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)  # a.X passa a log-normalizado; contagens em a.layers['counts']
    g = [x for x in TISSUE if x in a.var_names]
    means = pd.Series(np.asarray(a[:, g].X.mean(0)).ravel(), index=g).round(2)
    print(name, means.to_dict())
    sc.pl.spatial(a, library_id=name, color=g, cmap="Reds", size=1.4, ncols=4, alpha_img=0.3)
""")

md("""
**Genes da pergunta biológica** (fronteira tumor–estroma):
- CAF / miofibroblastos: `COL1A1`, `ACTA2`, `POSTN`
- macrófagos: `CD68`, `SPP1`
- linfócitos T CD8⁺ e citotoxicidade: `CD8A`, `GZMB`
- exaustão: `PDCD1`
""")

code("""
GENES_Q = ["CEACAM5", "COL1A1", "ACTA2", "POSTN", "CD68", "SPP1", "CD8A", "GZMB", "PDCD1"]
for name, a in ads.items():
    sc.pl.spatial(a, library_id=name, color=[x for x in GENES_Q if x in a.var_names], cmap="magma", size=1.4, ncols=5, alpha_img=0.0)
""")

md("""
## 6. O espaço de expressão: PCA → UMAP → clusters

Aqui **esquecemos as coordenadas**. Cada spot é um ponto num espaço com ~18 000 dimensões (genes).
- **PCA** reduz para ~30 eixos de variação.
- **UMAP** projeta esses eixos em 2D, preservando vizinhanças.
- **Leiden** agrupa os spots com perfis semelhantes.
""")

code("""
for name, a in ads.items():
    sc.pp.highly_variable_genes(a, n_top_genes=3000, flavor="seurat_v3", layer="counts")
    sc.tl.pca(a, n_comps=30)
    sc.pp.neighbors(a, n_pcs=20)
    sc.tl.umap(a)
    sc.tl.leiden(a, resolution=0.6, key_added="cluster", flavor="igraph", n_iterations=2)
    print(name, "| clusters:", a.obs.cluster.nunique())

a = ads["M-ST-12"]
fig, ax = plt.subplots(1, 3, figsize=(16, 4.5))
ax[0].plot(np.arange(1, 31), a.uns["pca"]["variance_ratio"], "o-"); ax[0].set(title="variância explicada por PC", xlabel="PC")
sc.pl.pca(a, color="cluster", ax=ax[1], show=False, title="PC1 × PC2")
sc.pl.umap(a, color="cluster", ax=ax[2], show=False, title="UMAP")
plt.tight_layout()
""")

md("""
## 7. A ponte: o mesmo cluster na UMAP e no tecido

É aqui que a transcriptómica espacial se distingue de scRNA-seq.
Os clusters foram encontrados **sem usar as coordenadas**, mas no tecido formam regiões contíguas: as zonas anatómicas.
""")

code("""
for name, a in ads.items():
    fig, ax = plt.subplots(1, 3, figsize=(18, 5.5))
    sc.pl.umap(a, color="cluster", ax=ax[0], show=False, title=f"{name}: espaço de expressão (UMAP)", legend_loc="on data")
    sc.pl.spatial(a, library_id=name, color="cluster", ax=ax[1], show=False, size=1.4, alpha_img=0, title="mesmos clusters no espaço físico")
    sc.pl.spatial(a, library_id=name, ax=ax[2], show=False, title="H&E")
    plt.tight_layout()
""")

code("""
for name, a in ads.items():
    sc.tl.rank_genes_groups(a, "cluster", method="wilcoxon")
    sc.pl.rank_genes_groups_dotplot(a, n_genes=4, title=f"{name}: marcadores por cluster", standard_scale="var")
""")

md("""
## 8. O grafo espacial

Para fazer estatística espacial, ligamos cada spot aos seus **6 vizinhos hexagonais**.
- **Moran's I**: um gene está espacialmente agrupado (I → 1) ou espalhado ao acaso (I ≈ 0)?
- **Enriquecimento de vizinhança**: que clusters são vizinhos com mais (ou menos) frequência do que ao acaso?
  Este teste antecipa a pergunta da barreira.
""")

code("""
a = ads["M-ST-12"]
sq.gr.spatial_neighbors(a, coord_type="grid", n_neighs=6)
xy = a.obsm["spatial"]; A = a.obsp["spatial_connectivities"].tocoo()
fig, ax = plt.subplots(1, 2, figsize=(13, 6))
for i, j in zip(A.row, A.col):
    if i < j: ax[0].plot(xy[[i, j], 0], xy[[i, j], 1], c="#999", lw=0.3)
ax[0].scatter(xy[:, 0], xy[:, 1], s=2, c="k"); ax[0].invert_yaxis(); ax[0].set_aspect("equal"); ax[0].set_title("grafo de vizinhança (6 vizinhos)")
c = xy.mean(0); m = np.linalg.norm(xy - c, axis=1) < 1200
idx = np.where(m)[0]; sub = set(idx)
for i, j in zip(A.row, A.col):
    if i in sub and j in sub and i < j: ax[1].plot(xy[[i, j], 0], xy[[i, j], 1], c="#4C72B0", lw=1)
ax[1].scatter(xy[idx, 0], xy[idx, 1], s=40, c="#C44E52", zorder=3); ax[1].invert_yaxis(); ax[1].set_aspect("equal"); ax[1].set_title("zoom no centro")
""")

code("""
for name, a in ads.items():
    sq.gr.spatial_neighbors(a, coord_type="grid", n_neighs=6)
    sq.gr.spatial_autocorr(a, mode="moran", genes=a.var_names[a.var.highly_variable].tolist(), n_perms=100, n_jobs=8)
    top = a.uns["moranI"].head(8)
    print(name, "| top genes espacialmente variáveis:\\n", top[["I", "pval_norm_fdr_bh"]].round(3), "\\n")
    sc.pl.spatial(a, library_id=name, color=top.index[:4].tolist(), cmap="magma", size=1.4, ncols=4, alpha_img=0)
""")

code("""
for name, a in ads.items():
    sq.gr.nhood_enrichment(a, cluster_key="cluster", n_perms=500, seed=0)
    sq.pl.nhood_enrichment(a, cluster_key="cluster", method="average", cmap="RdBu_r", vmin=-30, vmax=30, figsize=(5, 4.5), title=f"{name}: z-score de vizinhança")
""")

md("""
## 9. Terceira dimensão: a expressão como relevo

A expressão de um gene funciona como uma **altura** sobre o plano (x, y) do tecido.
Abaixo, `CEACAM5` (tumor) e `COL1A1` (estroma) aparecem como dois relevos complementares.
""")

code('''
from scipy.interpolate import griddata
from scipy.spatial import cKDTree

a = ads["M-ST-12"]
px2um = 55 / a.uns["spatial"]["M-ST-12"]["scalefactors"]["spot_diameter_fullres"]  # diâmetro do spot = 55 µm
xy = a.obsm["spatial"] * px2um / 1000  # mm
A = a.obsp["spatial_connectivities"]

def smooth(g):
    """média de cada spot com os 6 vizinhos (remove ruído de contagem, mantém a forma)."""
    v = np.asarray(a[:, g].X.todense()).ravel()
    W = A + sp.eye(A.shape[0]); return np.asarray(W @ v).ravel() / np.asarray(W.sum(1)).ravel()

gx, gy = np.meshgrid(np.linspace(xy[:, 0].min(), xy[:, 0].max(), 220), np.linspace(xy[:, 1].min(), xy[:, 1].max(), 120))
far = cKDTree(xy).query(np.c_[gx.ravel(), gy.ravel()])[0].reshape(gx.shape) > 0.12  # fora do tecido
surf = {}
for g in ["CEACAM5", "COL1A1", "SPP1"]:
    s = griddata(xy, smooth(g), (gx, gy), method="linear"); s[far] = np.nan; surf[g] = s

fig = plt.figure(figsize=(18, 6))
for k, (g, cm) in enumerate([("CEACAM5", "Reds"), ("COL1A1", "Blues"), ("SPP1", "Purples")]):
    ax = fig.add_subplot(1, 3, k + 1, projection="3d")
    ax.plot_surface(gx, -gy, surf[g], cmap=cm, linewidth=0, antialiased=True, rstride=1, cstride=1, vmin=0)
    ax.set(title=f"{g} (média com vizinhos)", xlabel="x (mm)", ylabel="y (mm)", zlabel="log-expr")
    ax.view_init(elev=40, azim=-70); ax.set_box_aspect((np.ptp(xy[:, 0]), np.ptp(xy[:, 1]), 2.5))
plt.tight_layout()
''')

md("""
**Versão interativa (roda com o rato):** relevo = `CEACAM5` (tumor), cor = `COL1A1` (colagénio/CAF).
Os vales do tumor coincidem com os cumes de colagénio: os septos fibrosos que separam os ninhos tumorais.
Também fica gravada em `results/01_relevo_3d_M-ST-12.html`.
""")

code("""
import plotly.graph_objects as go
fig = go.Figure(go.Surface(x=gx, y=-gy, z=surf["CEACAM5"], surfacecolor=surf["COL1A1"], colorscale="Viridis",
                           colorbar=dict(title="COL1A1"), hovertemplate="x=%{x:.2f} mm<br>y=%{y:.2f} mm<br>CEACAM5=%{z:.2f}<extra></extra>"))
fig.update_layout(title="M-ST-12 — relevo: CEACAM5 (tumor) · cor: COL1A1 (estroma)", height=650,
                  scene=dict(xaxis_title="x (mm)", yaxis_title="y (mm)", zaxis_title="CEACAM5", aspectmode="manual",
                             aspectratio=dict(x=np.ptp(xy[:, 0]) / np.ptp(xy[:, 1]), y=1, z=0.6)))
Path("../results").mkdir(exist_ok=True); fig.write_html("../results/01_relevo_3d_M-ST-12.html", include_plotlyjs="cdn")
fig.show()
""")

code("""
out = Path("../data/processed"); out.mkdir(parents=True, exist_ok=True)
for name, a in ads.items():
    a.write_h5ad(out / f"{name}_explore.h5ad")
print("gravado em", out.resolve())
""")

md("""
## Resumo

- Cada amostra é uma **matriz spots × genes**, mais coordenadas, mais imagem.
- Os clusters de expressão, encontrados sem coordenadas, voltam ao tecido como **regiões anatómicas contíguas**.
- O **grafo espacial** dá os testes certos para a pergunta: os spots ricos em CAF ficam *entre* o tumor e os CD8⁺?

**O que estes dados já mostram:**
- `M-ST-12` é uma **metástase hepática** de CRC: ninhos tumorais (`CEACAM5`, `EPCAM`) separados por septos de colagénio (`COL1A1`, `ACTA2`, `POSTN`),
  com parênquima hepático (`ALB`, `FGG`) num dos bordos. `SPP1` acompanha o estroma peritumoral.
- `IX_56688` é Visium FFPE de 1.ª geração, tem pouca profundidade (mediana ~600 UMIs/spot) e é sobretudo fígado. Serve como contraste, não para a pergunta.
- Há clusters dominados por genes `MT-` (5, 10, 4): podem ser necrose ou tecido de pior qualidade. É preciso olhar para eles antes de interpretar.
- `CD8A` quase não aparece em spots isolados: um spot de 55 µm mistura várias células e os linfócitos T são raros.
  Para medir exclusão de CD8⁺ é preciso **deconvolução** com referência scRNA-seq (ou um score de vários genes), não um gene só.

**Próximo notebook (02):** descarregar mais amostras (primário, fígado, pulmão), fazer a deconvolução com uma referência de scRNA-seq de CRC
e definir a fronteira tumor–estroma para medir gradientes de CAF, macrófagos SPP1⁺ e CD8⁺.
""")

nb["cells"] = C
nb["metadata"]["kernelspec"] = {"name": "spatial", "display_name": "Python (spatial)", "language": "python"}
out = ROOT / "notebooks/01_explorar_dados_espaciais.ipynb"
out.parent.mkdir(exist_ok=True)
nbf.write(nb, out)
print("escrito:", out, file=sys.stderr)
