"""Anotação do patologista, spot a spot, a partir dos metadados dos autores (Liu et al. 2026).

Entrada: Meta_data/visium_meta_after_qc.rds do repositório yliuup/CRC_micromets_ST (descarregado se faltar)
Saída:   data/annotations/authors_pathology_spots.csv.gz com sample, barcode, Layer1, Layer2, Layer3
         (o barcode fica no formato do Space Ranger, igual aos obs_names de data/processed/<amostra>.h5ad)

Uso: python scripts/authors_annotation.py   (precisa de pyreadr; está no ambiente c2l)
"""
import urllib.request
from pathlib import Path

import pyreadr

ROOT = Path(__file__).resolve().parents[1]
URL = "https://raw.githubusercontent.com/yliuup/CRC_micromets_ST/main/Meta_data/visium_meta_after_qc.rds"
RDS = ROOT / "data/external/authors/visium_meta_after_qc.rds"
OUT = ROOT / "data/annotations/authors_pathology_spots.csv.gz"

if not RDS.exists():
    RDS.parent.mkdir(parents=True, exist_ok=True)
    urllib.request.urlretrieve(URL, RDS)

df = pyreadr.read_r(str(RDS))[None]
# Barcode = "M-ST-21~AACAATCCGAGTGGAC-1"
parts = df["Barcode"].str.split("~", n=1, expand=True)
out = df[["Layer1", "Layer2", "Layer3"]].copy()
out.insert(0, "barcode", parts[1].to_numpy())
out.insert(0, "sample", parts[0].to_numpy())
assert out["barcode"].notna().all() and not out.duplicated(["sample", "barcode"]).any()

OUT.parent.mkdir(parents=True, exist_ok=True)
out.to_csv(OUT, index=False)
print(f"{len(out)} spots, {out['sample'].nunique()} amostras → {OUT}")
print(out.groupby("sample")["Layer3"].apply(lambda x: x.str.endswith("micrometastasis tumor").sum()).loc[lambda x: x > 0].to_string())
