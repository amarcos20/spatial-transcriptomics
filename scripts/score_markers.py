"""Passo 2 — pontuação por spot de programas de marcadores, nas 37 amostras (só CPU, ~minutos).

Para cada spot calcula-se a pontuação de cada conjunto de genes com scanpy.tl.score_genes: média da expressão
(log1p CP10k) do conjunto menos a média de genes de controlo com expressão comparável. Isto corrige em parte a
profundidade de cada spot, mas não a elimina: a pontuação é um indicador de programa, não uma contagem de células.

Entrada: data/processed/<amostra>.h5ad (passo 1) e data/annotations/authors_pathology_spots.csv.gz
Saída:   data/derived/spot_scores.csv.gz (uma linha por spot: coordenadas da grelha, anotação do patologista, pontuações)
Uso:     python scripts/score_markers.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data/derived"
OUT.mkdir(parents=True, exist_ok=True)

# Conjuntos de marcadores (símbolos HGNC). Escolhidos a partir da literatura de CAF, macrófagos associados a tumor e
# linfócitos T; ficam fixos antes de olhar para qualquer resultado espacial.
SETS = {
    "tumor": ["CEACAM5", "CEACAM6", "EPCAM", "KRT20", "CDX2", "OLFM4", "KRT8", "KRT18"],
    "myCAF": ["ACTA2", "TAGLN", "MYL9", "TPM2", "MMP11", "POSTN", "CTHRC1", "COL12A1", "INHBA"],
    "SPP1_mac": ["SPP1", "TREM2", "GPNMB", "CD68", "MMP9", "CD163"],
    "macrofago": ["C1QA", "C1QB", "C1QC", "CD68", "CD163", "MS4A7"],
    "T_citotoxica": ["CD8A", "CD8B", "GZMK", "GZMA", "NKG7", "CCL5", "PRF1"],
    "T_geral": ["CD3D", "CD3E", "CD2", "TRAC"],
    "hepatocito": ["ALB", "APOA1", "APOC3", "FGB", "HP", "SERPINA1", "TF", "CYP2E1"],
}

ann = pd.read_csv(ROOT / "data/annotations/authors_pathology_spots.csv.gz")
rows = []
for f in sorted((ROOT / "data/processed").glob("*.h5ad")):
    s = f.stem
    if s.endswith("_explore") or s not in set(ann["sample"]):
        continue
    a = sc.read_h5ad(f)
    meta = ann[ann["sample"] == s].set_index("barcode")
    a = a[a.obs_names.isin(meta.index)].copy()
    # os h5ad do passo 1 guardam contagens brutas em X: normalizar (CP10k) e log1p antes de pontuar
    assert a.X.max() > 50, "X já parece normalizado"
    n_genes = np.asarray((a.X > 0).sum(1)).ravel()
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    for name, genes in SETS.items():
        g = [x for x in genes if x in a.var_names]
        sc.tl.score_genes(a, g, score_name=name, ctrl_size=50, n_bins=25, random_state=0)
        print(f"{s} {name}: {len(g)}/{len(genes)} genes", flush=True) if s == "M-ST-12" else None
    df = a.obs[["array_row", "array_col"]].copy()
    for name in SETS:
        df[name] = a.obs[name].to_numpy()
    df["n_genes"] = n_genes
    df = df.join(meta[["Layer1", "Layer2", "Layer3"]])
    df.insert(0, "sample", s)
    rows.append(df.reset_index(names="barcode"))
    print(s, len(df), flush=True)
    del a

pd.concat(rows).to_csv(OUT / "spot_scores.csv.gz", index=False)
print("escrito", OUT / "spot_scores.csv.gz")
