# Transcriptómica espacial do cancro colorretal metastático

Replicação e extensão da análise Visium de **Liu *et al.*, *Spatial multi-omics landscape of colorectal cancer macro- and micrometastases*, Cancer Cell (2026)** — [doi:10.1016/j.ccell.2026.06.009](https://doi.org/10.1016/j.ccell.2026.06.009) · manuscrito em acesso aberto: [PMC13390483](https://pmc.ncbi.nlm.nih.gov/articles/PMC13390483/) · código dos autores: [yliuup/CRC_micromets_ST](https://github.com/yliuup/CRC_micromets_ST).

## Pergunta

Na fronteira tumor–estroma, os fibroblastos associados ao cancro (myCAF) e os macrófagos SPP1⁺ formam uma barreira que exclui os linfócitos T CD8⁺?
O artigo mostra que os myCAF envolvem as macrometástases hepáticas e que os linfócitos rodeiam as micrometástases (Fig. 6). Aqui reproduz-se esse resultado e testa-se com deconvolução por tipo celular, não só com metaprogramas.

## Dados

| Fonte | Conteúdo |
|---|---|
| GEO [GSE294385](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE294385) | 37 amostras Visium FFPE: 24 metástases hepáticas, 5 pulmonares, 8 tumores primários (~14 GB) |
| `Meta_data/visium_meta_after_qc.rds` (repositório dos autores) | anotação do patologista spot a spot: tecido, tumor/estroma, macro/micrometástase |
| Lee *et al.* 2020 (GSE132465) + MacParland *et al.* 2018 (GSE115469) | referência scRNA-seq para deconvolução (CRC + fígado normal) |

Os dados não estão no repositório. Para os obter: `bash scripts/download_gse294385.sh`.

## Estrutura

```
notebooks/01_explorar_dados_espaciais.ipynb   matriz, grelha, H&E, QC, UMAP↔tecido, grafo espacial, relevo 3D
scripts/visium_io.py                          leitura de Space Ranger em mtx (o GEO não traz .h5)
scripts/step1_tissue_id.py                    QC e tecido de origem de cada amostra por marcadores
scripts/build_reference.py                    referência scRNA-seq harmonizada (22 tipos celulares)
scripts/c2l_reference.py, c2l_map.py          deconvolução com cell2location (CPU ou GPU)
hpc/                                          job SLURM e ambiente para o Deucalion (A100)
results/                                      tabelas e figuras pequenas
```

## Estado

- [x] Download e leitura das 37 amostras
- [x] Exploração de uma metástase hepática (M-ST-12), notebook 01
- [x] Tecido de origem inferido por marcadores: coincide com a anotação dos autores em 36/37 amostras
- [ ] Deconvolução cell2location (notebook 02)
- [ ] Vizinhança e proximidade em torno do tumor: macro vs micrometástases (Fig. 6 do artigo)
- [ ] Barreira myCAF/SPP1⁺ vs CD8⁺ em função da distância à fronteira

## Ambientes

```bash
conda env create -f environment.yml          # exploração (scanpy, squidpy)
conda env create -f hpc/environment_c2l.yml  # deconvolução (cell2location)
```
