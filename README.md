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

Os dados não estão no repositório. Para os obter: `bash scripts/download_gse294385.sh` e `python scripts/authors_annotation.py`.

## Ordem de execução (ambiente `c2l`)

```bash
python scripts/authors_annotation.py
python scripts/c2l_reference.py --epochs 250            # ou usar data/c2l/ref_signatures.csv do Colab
python scripts/c2l_map.py M-ST-07 M-ST-24 ... --epochs 10000
python scripts/c2l_qc.py
python scripts/proximity.py
python scripts/barrier.py
```

Na RTX 3070 Laptop (8 GB): ~0,26 s/época com o conjunto inteiro (até 8,5 mil spots), ~0,55-0,8 s/época em 2 minilotes acima disso.
10 000 épocas ≈ 45 min numa amostra de 8 mil spots.

A arquitetura do fluxo (diagrama a preto e branco e a justificação de cada etapa) está em [`ARCHITECTURE.pdf`](ARCHITECTURE.pdf).

## Estrutura

```
notebooks/01_explorar_dados_espaciais.ipynb   matriz, grelha, H&E, QC, UMAP↔tecido, grafo espacial, relevo 3D
scripts/visium_io.py                          leitura de Space Ranger em mtx (o GEO não traz .h5)
scripts/step1_tissue_id.py                    QC e tecido de origem de cada amostra por marcadores
scripts/build_reference.py                    referência scRNA-seq harmonizada (22 tipos celulares)
scripts/authors_annotation.py                 anotação do patologista (RDS dos autores) → data/annotations/*.csv.gz
scripts/c2l_reference.py, c2l_map.py          deconvolução com cell2location (GPU local ou Colab)
scripts/c2l_qc.py                             QC da deconvolução: patologista, marcadores, nitidez, mapas
scripts/proximity.py                          proximidade ao tumor (anéis 1-3): macro vs micrometástases
scripts/barrier.py                            barreira myCAF/SPP1⁺ vs CD8⁺: perfil à fronteira e modelo misto por foco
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
conda env create -f environment_c2l.yml  # deconvolução (cell2location, torch CUDA 12.4)
```

## O que aprendi

- **Validar os dados antes de gastar GPU.** O GEO não traz o tecido de origem nem o formato `.h5`. Escrever um leitor de mtx e inferir o tecido por marcadores (36/37 iguais à anotação dos autores) confirmou que os dados estavam bem lidos antes do passo caro.
- **Os limites da máquina desenham o código.** Com 12 GB de RAM, a matriz densa de Lee (cerca de 8 GB) não cabe: a referência lê-se em blocos e converte-se logo para esparso. O treino do cell2location precisa de GPU, por isso o fluxo separa o que corre localmente do que vai para o Colab.
- **A unidade estatística é a amostra.** Spots vizinhos são autocorrelacionados, e testá-los como independentes dá p-valores minúsculos e enganadores. Por isso as comparações macro contra micro usam uma observação por amostra.
- **Replicar é primeiro ler o método com desconfiança.** O artigo descreve a barreira por metaprogramas; reproduzi-la com deconvolução por tipo celular é uma pergunta diferente, e só vale se a primeira reproduzir.
- **Os hiperparâmetros do cell2location são hipóteses.** `N_cells_per_location` e `detection_alpha` seguem valores típicos para Visium, mas ainda não foi medida a sensibilidade dos resultados a eles.

## Próximos passos

Detalhe operacional em [`docs/PROXIMOS_PASSOS.md`](docs/PROXIMOS_PASSOS.md).

1. **Mapear as 13 amostras de fígado** com cell2location em GPU (primeiro 3, para medir o tempo) e dar cada amostra por boa pela curva do ELBO. Verificação biológica: hepatócitos no fígado normal e células tumorais na metástase de M-ST-12.
2. **Proximidade ao tumor** (`scripts/proximity.py`): comparar com a Fig. 6 do artigo. Se não reproduzir, dizê-lo e investigar a anotação antes de mudar parâmetros.
3. **Teste da barreira** (`scripts/barrier.py`, por escrever): distância com sinal à fronteira, correlação de Spearman entre CD8+ e myCAF/SPP1+ por amostra e meta-análise entre amostras, controlando a densidade celular.
4. **Sensibilidade:** repetir uma amostra com `N_cells_per_location` de 5, 10 e 20 e ver se a conclusão se mantém.
5. **Verificação cruzada** com um método de deconvolução mais leve, para não depender de um único modelo.
6. **Teste de permutação espacial** (rodar as etiquetas do tumor ou deslocar a grelha) para ter um nulo que respeite a autocorrelação.
