"""Leitura de outputs Space Ranger que só trazem filtered_feature_bc_matrix/ (mtx), sem .h5."""
import json
from pathlib import Path

import pandas as pd
import scanpy as sc
from matplotlib.image import imread


def read_visium_mtx(path: Path, library_id: str, images: bool = True):
    path = Path(path)
    a = sc.read_10x_mtx(path / "filtered_feature_bc_matrix", var_names="gene_symbols")
    a.var_names_make_unique()
    pos = pd.read_csv(path / "spatial/tissue_positions.csv", index_col=0)
    a.obs = a.obs.join(pos)
    a.obs["sample"] = library_id
    a.obsm["spatial"] = a.obs[["pxl_col_in_fullres", "pxl_row_in_fullres"]].to_numpy()
    sf = json.loads((path / "spatial/scalefactors_json.json").read_text())
    imgs = {"hires": imread(path / "spatial/tissue_hires_image.png")} if images else {}
    a.uns["spatial"] = {library_id: {"images": imgs, "scalefactors": sf}}
    return a
