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
- [x] Referência scRNA-seq (22 tipos celulares) e assinaturas cell2location
- [x] Deconvolução cell2location com QC em 3 amostras (M-ST-07, M-ST-11, M-ST-24), na GPU local
- [ ] Deconvolução das restantes amostras de fígado com macro e micrometástase
- [ ] Vizinhança e proximidade em torno do tumor: macro vs micrometástases (Fig. 6 do artigo)
- [ ] Barreira myCAF/SPP1⁺ vs CD8⁺: `scripts/barrier.py` já corre, mas só sobre 13 focos de 2 amostras (11 macro, 2 micro); resultado preliminar e sem conclusão

## Ambientes

```bash
conda env create -f environment.yml          # exploração (scanpy, squidpy)
conda env create -f environment_c2l.yml  # deconvolução (cell2location, torch CUDA 12.4)
```

## O que aprendi

- **Validar os dados antes de gastar GPU.** O GEO não traz o tecido de origem nem o formato `.h5`. Escrever um leitor de mtx e inferir o tecido por marcadores (36/37 iguais à anotação dos autores) confirmou que os dados estavam bem lidos antes do passo caro.
- **Os limites da máquina desenham o código.** Com 12 GB de RAM, a matriz densa de Lee (cerca de 8 GB) não cabe: a referência lê-se em blocos e converte-se logo para esparso. Numa RTX 3070 de 8 GB, o cell2location corre o conjunto inteiro até 8,5 mil spots e passa a dois minilotes acima disso.
- **A deconvolução tem de ser verificada, não só treinada.** `c2l_qc.py` compara-a com o patologista e com os marcadores: a fração de células tumorais é 0,61 a 0,73 dentro do tumor contra 0,02 a 0,14 fora, mas a correlação com a assinatura tumoral por marcadores vai de 0,89 a 0,52 consoante a amostra (M-ST-24 é a pior). Uma curva de ELBO estável não garante isto.
- **Em composições, uma razão engana.** As frações de um spot somam 1, por isso mais myCAF no anel implica menos CD8 por construção. O teste da barreira usa os CD8⁺ dentro do tumor e também as células por spot, e não a razão dentro/anel.
- **A unidade estatística é o foco ou a amostra, não o spot.** Spots vizinhos são autocorrelacionados. Com 13 focos em 2 amostras (só 2 micrometástases) o modelo misto não converge e o coeficiente da barreira (-0,005, p = 0,14) não permite concluir nada: o resultado é preliminar e diz-se assim.
- **Os hiperparâmetros do cell2location são hipóteses.** `N_cells_per_location` e `detection_alpha` seguem valores típicos para Visium, mas a sensibilidade dos resultados a eles ainda não foi medida.

## Próximos passos

Detalhe operacional em [`docs/PROXIMOS_PASSOS.md`](docs/PROXIMOS_PASSOS.md).

1. **Mapear as restantes amostras de fígado com macro e micrometástase** (13 no total) e dar cada uma por boa pelo ELBO e pelo QC. Antes de interpretar, olhar para M-ST-24, onde a concordância com os marcadores tumorais é a mais baixa.
2. **Proximidade ao tumor** (`scripts/proximity.py`): ainda não correu. Comparar com a Fig. 6 do artigo e, se não reproduzir, dizê-lo e investigar a anotação antes de mudar parâmetros.
3. **Refazer o teste da barreira com mais amostras.** Só com mais micrometástases o tipo (macro/micro) deixa de estar confundido com a amostra.
4. **Sensibilidade:** repetir uma amostra com `N_cells_per_location` de 5, 10 e 20 e ver se a conclusão se mantém.
5. **Verificação cruzada** com um método de deconvolução mais leve, para não depender de um único modelo.
6. **Teste de permutação espacial** (rodar as etiquetas do tumor ou deslocar a grelha) para ter um nulo que respeite a autocorrelação.
