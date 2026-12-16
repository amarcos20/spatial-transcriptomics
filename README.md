# Transcriptómica espacial do cancro colorretal metastático: um atlas exploratório

Exploração, só com CPU, dos dados Visium de **Liu *et al.*, *Spatial multi-omics landscape of colorectal cancer macro- and micrometastases*, Cancer Cell (2026)** — [doi:10.1016/j.ccell.2026.06.009](https://doi.org/10.1016/j.ccell.2026.06.009) · manuscrito em acesso aberto: [PMC13390483](https://pmc.ncbi.nlm.nih.gov/articles/PMC13390483/) · código dos autores: [yliuup/CRC_micromets_ST](https://github.com/yliuup/CRC_micromets_ST).

O projeto está fechado. É uma análise exploratória que corre inteira num portátil sem GPU (12 GB de RAM, cerca de 5 minutos). Não faz deconvolução nem treina modelos: usa programas de marcadores e a anotação do patologista que vem com o artigo.

## Pergunta

Na fronteira tumor-estroma de uma metástase, o programa dos fibroblastos myCAF e o dos macrófagos SPP1⁺ sobem enquanto o dos linfócitos T citotóxicos desce? E isto muda entre macro e micrometástases, como o artigo mostra na Fig. 6?

## Resultado

Em 20 amostras com macrometástase hepática e 13 com micrometástase (cada amostra conta uma vez):

![Perfil da fronteira](results/fig_border_profile.png)

- **Dentro do tumor** a pontuação de T citotóxicas/NK é baixa (cerca de -0,8 desvios-padrão da amostra) e a de myCAF e macrófagos SPP1⁺ é neutra.
- **Na primeira camada fora de uma macrometástase** myCAF (+1,3) e macrófagos SPP1⁺ (+1,0) têm o máximo; os T citotóxicos só chegam ao máximo duas a três camadas mais longe. É o padrão de um anel de estroma entre o tumor e os linfócitos.
- **À volta das micrometástases** o anel de myCAF e SPP1⁺ é muito mais fraco e os T chegam colados ao tumor.
- No anel 1-3, em cada amostra, myCAF e T citotóxicos correlacionam-se **negativamente à volta das macrometástases** (rho parcial mediano -0,13, p = 8e-5, n = 20) e **positivamente à volta das micrometástases** (+0,18, p = 0,006, n = 13). Nas 12 amostras que têm as duas, myCAF e SPP1⁺ são mais altos no anel das macrometástases (p = 5e-4 nos dois) e os T não diferem (p = 0,27).

Isto coincide qualitativamente com a Fig. 6 do artigo (myCAF a envolver macrometástases, linfócitos a rodear micrometástases). Não prova uma barreira funcional: ver os limites abaixo.

| | |
|---|---|
| ![Validação](results/fig_markers_validation.png) | ![Montra](results/fig_showcase_M-ST-12.png) |

A validação mostra que cada pontuação é mais alta onde devia, segundo a anotação do patologista (tumor nas regiões tumorais, T e myCAF no estroma de micrometástase, hepatócitos no lóbulo hepático). A montra é uma amostra, M-ST-12, com H&E, tumor anotado e as três pontuações.

## Dados

| Fonte | Conteúdo |
|---|---|
| GEO [GSE294385](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE294385) | 37 amostras Visium FFPE: 24 metástases hepáticas, 5 pulmonares, 8 tumores primários (~14 GB) |
| `Meta_data/visium_meta_after_qc.rds` (repositório dos autores) | anotação do patologista spot a spot: tecido, tumor/estroma, macro/micrometástase |

Os dados não estão no repositório. Para os obter: `bash scripts/download_gse294385.sh` e `python scripts/authors_annotation.py`.

## Como correr

```bash
conda env create -f environment.yml
python scripts/step1_tissue_id.py      # leitura, QC e tecido de cada amostra (data/processed/*.h5ad)
python scripts/score_markers.py        # pontuações de marcadores por spot (~3 min)
python scripts/border_analysis.py      # perfis, coexistência e macro vs micro (~10 s)
python scripts/fig_showcase.py M-ST-12
```

A arquitetura do fluxo (diagrama a preto e branco e a justificação de cada etapa) está em [`ARCHITECTURE.pdf`](ARCHITECTURE.pdf).

## Estrutura

```
notebooks/01_explorar_dados_espaciais.ipynb   matriz, grelha, H&E, QC, UMAP↔tecido, grafo espacial, relevo 3D
scripts/visium_io.py                          leitura de Space Ranger em mtx (o GEO não traz .h5)
scripts/step1_tissue_id.py                    QC e tecido de origem de cada amostra por marcadores
scripts/authors_annotation.py                 anotação do patologista (RDS dos autores) → data/annotations/*.csv.gz
scripts/score_markers.py                      pontuação por spot de 7 conjuntos de marcadores (scanpy.tl.score_genes)
scripts/border_analysis.py                    distância à fronteira do tumor, perfis, coexistência, macro vs micro
scripts/fig_showcase.py                       figura de uma amostra
results/                                      tabelas e figuras pequenas
```

## Limites

- **Pontuações de marcadores não são contagens de células.** Um spot do Visium (55 µm) mistura vários tipos celulares; "T citotóxicas/NK" é um programa (CD8A, CD8B, GZMK, GZMA, NKG7, CCL5, PRF1), não o número de linfócitos CD8⁺. CD8A sozinho é demasiado esparso por spot.
- **Os conjuntos de marcadores foram fixados antes de ver resultados espaciais**, mas não foram afinados com uma referência de scRNA-seq. Uma deconvolução com referência faria isso melhor, à custa de GPU; ficou fora de propósito.
- **Associação não é exclusão.** Ver menos T perto de mais myCAF é compatível com uma barreira física e também com o facto de os dois programas ocuparem regiões diferentes do estroma. Só se resolve com perturbação ou com imagem de proteína.
- **Poucas micrometástases por amostra** (6 a 54 spots). Os perfis das micrometástases têm intervalos largos e dependem de amostras sem unidade de réplica própria.
- **A unidade é a amostra.** Spots vizinhos são autocorrelacionados, por isso os testes usam um valor por amostra (Wilcoxon). Não há teste de permutação espacial.
- **Amostras IX_*:** Visium FFPE antigo de baixa profundidade, ficam fora da análise de fronteira.

## O que aprendi

- **Validar os dados antes de interpretar.** O GEO não traz o tecido de origem nem o formato `.h5`. Escrever um leitor de mtx e inferir o tecido por marcadores (36/37 iguais à anotação dos autores) confirmou que os dados estavam bem lidos.
- **Verificar o que está dentro de cada ficheiro.** A primeira versão das pontuações correu sobre contagens brutas, porque os `.h5ad` guardam as contagens em `X` e não a matriz normalizada. Apanhou-se ao ver escalas absurdas nos mapas (pontuações até 70); agora o script confirma que `X` são contagens e normaliza antes.
- **O controlo certo para uma pontuação é o próprio tecido.** A figura de validação (cada programa contra as regiões que o patologista anotou) responde antes de qualquer pergunta biológica se a pontuação mede o que diz medir.
- **A unidade estatística é a amostra, não o spot.** Com spots autocorrelacionados, um valor por amostra evita significância inflacionada.
- **Dizer o que o método não consegue.** Uma análise só com marcadores descreve associações espaciais; chamar-lhe "barreira" exigiria mais do que este conjunto de dados dá.

## Decisões

A primeira versão deste projeto usava deconvolução com cell2location numa GPU. Foi retirada do repositório (continua no histórico do git): o custo em computação era alto para uma pergunta que as pontuações de marcadores já descrevem, e os resultados da deconvolução cobriam só 3 amostras. O projeto ficou menor e fechado.
