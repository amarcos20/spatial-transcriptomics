"""Constrói a referência scRNA-seq para deconvolução.

Fontes:
  - Lee et al. 2020 Nat Genet (GSE132465): CRC primário, 63k células, contagens UMI brutas, anotação Cell_subtype.
  - MacParland et al. 2018 Nat Commun (GSE115469): fígado humano normal, 8.4k células, matriz log-normalizada.

Saída: data/ref/reference.h5ad
  X = contagens "linearizadas" em escala CP10k (Lee: normalizado a partir de UMIs; MacParland: expm1 do log-normalizado),
  layers['counts'] = contagens UMI inteiras (necessárias para o modelo NB do cell2location),
  obs['cell_type'] = tipo celular harmonizado, obs['source'].
Lê as matrizes densas em blocos e converte logo para esparso (a matriz de Lee em denso ocuparia ~8 GB).
"""
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

ROOT = Path(__file__).resolve().parents[1]
REF = ROOT / "data/ref"
MAX_CELLS_PER_TYPE = 1500
rng = np.random.default_rng(0)

LEE_MAP = {
    "CMS1": "Tumor epithelial", "CMS2": "Tumor epithelial", "CMS3": "Tumor epithelial", "CMS4": "Tumor epithelial",
    "Stem-like/TA": "Colon epithelial (normal)", "Mature Enterocytes type 1": "Colon epithelial (normal)",
    "Mature Enterocytes type 2": "Colon epithelial (normal)", "Goblet cells": "Colon epithelial (normal)",
    "Intermediate": "Colon epithelial (normal)",
    "Myofibroblasts": "Myofibroblasts (myCAF)",
    "Stromal 1": "Fibroblasts", "Stromal 2": "Fibroblasts", "Stromal 3": "Fibroblasts",
    "Pericytes": "Pericytes/SMC", "Smooth muscle cells": "Pericytes/SMC",
    "Tip-like ECs": "Endothelial", "Stalk-like ECs": "Endothelial", "Proliferative ECs": "Endothelial",
    "Lymphatic ECs": "Endothelial",
    "Enteric glial cells": "Enteric glia",
    "SPP1+": "SPP1+ macrophages", "Pro-inflammatory": "Inflammatory macrophages", "cDC": "cDC",
    "CD8+ T cells": "CD8+ T cells",
    "CD4+ T cells": "CD4+ T cells", "Regulatory T cells": "Tregs", "T helper 17 cells": "CD4+ T cells",
    "T follicular helper cells": "CD4+ T cells",
    "NK cells": "NK cells",
    "CD19+CD20+ B": "B cells", "IgA+ Plasma": "Plasma cells", "IgG+ Plasma": "Plasma cells",
    "Mast cells": "Mast cells",
}
# do fígado só entram os tipos parenquimatosos/residentes que não existem na referência de CRC
MAC_MAP = {
    **{f"Hepatocyte_{i}": "Hepatocytes" for i in range(1, 7)},
    "Cholangiocytes": "Cholangiocytes",
    "Central_venous_LSECs": "LSECs", "Periportal_LSECs": "LSECs",
    "Non-inflammatory_Macrophage": "Kupffer cells",
    "Hepatic_Stellate_Cells": "Hepatic stellate",
}


def read_dense_chunks(path, sep, keep_cols, chunksize=1000):
    """Lê matriz genes × células densa em blocos de linhas; devolve (genes, células, CSR células × genes)."""
    header = pd.read_csv(path, sep=sep, nrows=0, index_col=0).columns
    col_idx = np.flatnonzero(header.isin(keep_cols))
    usecols = [0] + list(col_idx + 1)
    genes, blocks = [], []
    for ch in pd.read_csv(path, sep=sep, index_col=0, usecols=usecols, chunksize=chunksize):
        genes.extend(ch.index.astype(str))
        blocks.append(sp.csr_matrix(ch.to_numpy(dtype=np.float32)))
        print(f"  {path.name}: {len(genes)} genes", end="\r", flush=True)
    print()
    M = sp.vstack(blocks).T.tocsr()  # células × genes
    return pd.Index(genes), header[col_idx], M


def subsample(obs, key):
    keep = []
    for _, idx in obs.groupby(key, observed=True).groups.items():
        idx = np.asarray(idx)
        keep.extend(rng.choice(idx, size=min(len(idx), MAX_CELLS_PER_TYPE), replace=False))
    return obs.loc[keep]


# ---------- Lee 2020 ----------
ann = pd.read_csv(REF / "GSE132465/GSE132465_GEO_processed_CRC_10X_cell_annotation.txt.gz", sep="\t", index_col=0)
ann["cell_type"] = ann["Cell_subtype"].map(LEE_MAP)
ann = ann.dropna(subset=["cell_type"])
# células epiteliais tumorais só de amostras tumorais; normais só de amostras normais
ann = ann[~((ann.cell_type == "Tumor epithelial") & (ann.Class != "Tumor"))]
ann = ann[~((ann.cell_type == "Colon epithelial (normal)") & (ann.Class != "Normal"))]
ann = subsample(ann, "cell_type")
genes, cells, M = read_dense_chunks(REF / "GSE132465/GSE132465_GEO_processed_CRC_10X_raw_UMI_count_matrix.txt.gz", "\t", ann.index)
lee = ad.AnnData(M, obs=ann.loc[cells, ["Patient", "cell_type"]].rename(columns={"Patient": "donor"}), var=pd.DataFrame(index=genes))
lee.layers["counts"] = lee.X.copy()
lib = np.asarray(lee.X.sum(1)).ravel()
lee.X = sp.diags(1e4 / lib) @ lee.X
lee.obs["source"] = "Lee2020_CRC"

# ---------- MacParland 2018 ----------
cl = pd.read_csv(REF / "GSE115469/GSE115469_CellClusterType.txt.gz", sep="\t", index_col=0)
cl["cell_type"] = cl["CellType"].map(MAC_MAP)
cl = subsample(cl.dropna(subset=["cell_type"]), "cell_type")
genes2, cells2, M2 = read_dense_chunks(REF / "GSE115469/GSE115469_Data.csv.gz", ",", cl.index)
# A matriz publicada é log2(1 + s·UMI). Verificado: (2^v − 1) / min(2^v − 1) dá inteiros 1, 2, 3…
# Por isso recuperamos as contagens UMI exatas por célula e normalizamos como em Lee.
M2 = M2.tocsr()
M2.data = np.exp2(M2.data) - 1
mins = np.array([M2.data[M2.indptr[i]:M2.indptr[i + 1]].min() for i in range(M2.shape[0])])
M2 = (sp.diags(1 / mins) @ M2).tocsr()
M2.data = np.round(M2.data)
M2_counts = M2.copy()
tot = np.asarray(M2.sum(1)).ravel()
print(f"MacParland: UMIs recuperadas por célula — mediana {np.median(tot):.0f}")
M2 = sp.diags(1e4 / tot) @ M2
mac = ad.AnnData(M2.tocsr(), obs=cl.loc[cells2, ["Sample", "cell_type"]].rename(columns={"Sample": "donor"}), var=pd.DataFrame(index=genes2))
mac.layers["counts"] = M2_counts.astype(np.float32)
mac.obs["source"] = "MacParland2018_liver"

# ---------- juntar ----------
lee.var_names_make_unique(); mac.var_names_make_unique()
refa = ad.concat([lee, mac], join="inner")
refa.obs["cell_type"] = refa.obs["cell_type"].astype("category")
print(refa)
print(refa.obs.groupby(["source", "cell_type"], observed=True).size().to_string())
refa.write_h5ad(REF / "reference.h5ad")
print("gravado:", REF / "reference.h5ad")
