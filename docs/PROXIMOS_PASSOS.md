# Próximos passos (para quando houver GPU)

Estado a 2026-12-09: a referência scRNA-seq (22 tipos celulares) está treinada e as assinaturas estão guardadas (`data/c2l/colab.zip` → `c2l/ref_signatures.csv` e `c2l/ref_model/model.pt`). Falta o mapeamento por amostra, a proximidade ao tumor e o teste da barreira.
A máquina local (12 GB de RAM, sem GPU, ~15 GB de disco livre) serve para a análise a jusante; o treino do cell2location pede GPU (Colab, Kaggle ou outra máquina).

## 1. Preparar o ambiente de computação

1. Se o treino for noutro sítio: `bash scripts/make_colab_bundle.sh` cria `colab_bundle/` (2,6 GB) com as 13 amostras de fígado com macro e micrometástase (M-ST-05, 06, 07, 09, 11, 12, 22, 23, 24, 25, 26, 36, 38), o script e a referência. Carregar para o Drive.
2. Descompactar `data/c2l/colab.zip` na raiz do projeto, para que existam `data/c2l/ref_signatures.csv` e `data/c2l/ref_model/`. Sem isto o `c2l_map.py` obriga a treinar a referência de novo.
3. Confirmar a GPU antes de arrancar: `python -c "import torch; print(torch.cuda.is_available())"`.

## 2. Mapeamento cell2location (notebook 02, passo 2b)

```bash
python scripts/c2l_map.py M-ST-12 M-ST-24 M-ST-11 --accelerator gpu          # primeiro 3 amostras, para medir o tempo
python scripts/c2l_map.py M-ST-09 M-ST-05 M-ST-06 M-ST-07 M-ST-22 M-ST-23 M-ST-25 M-ST-26 M-ST-36 M-ST-38 --accelerator gpu
```

- Por omissão 30 000 épocas, `N_cells_per_location = 10`, `detection_alpha = 20`. O último orçamento no Colab foi de ~1 h para 3 amostras com 3 000 épocas; medir o tempo real das 3 primeiras antes de lançar o resto.
- Saídas por amostra: `data/c2l/<amostra>_abundance.csv` (q05 por spot × tipo celular) e `results/c2l_<amostra>_history.png`.
- Critério para dar a amostra por boa: a curva do ELBO estabiliza (ver `_history.png`) e a abundância total por spot é coerente com a densidade de tecido. Se não estabilizar, aumentar as épocas só nessa amostra.
- Verificação biológica rápida em M-ST-12: hepatócitos altos no fígado normal, células epiteliais tumorais na metástase. Se estiver trocado, parar e rever a referência.

## 3. Proximidade ao tumor (Fig. 6A-D do artigo)

```bash
python scripts/proximity.py --min-spots 10
```

Gera `results/proximity_scores.csv`, `proximity_rings.csv`, `proximity_tests.csv` e `fig_proximity_*.png`. Anéis de 1 a 3 camadas à volta do tumor anotado pelo patologista; fundo = tecido a mais de 3 camadas de qualquer tumor. Comparação macro vs micro: Mann-Whitney entre amostras (cada amostra conta uma vez) e Wilcoxon emparelhado nas amostras que têm os dois tipos.

Comparar com o artigo: myCAF a envolver as macrometástases e linfócitos a rodear as micrometástases. Se não reproduzir, dizê-lo e investigar (anotação Layer3, número de amostras com cada região) antes de mudar parâmetros.

## 4. A pergunta nova: barreira myCAF / SPP1⁺ contra CD8⁺

Ainda não há script. Plano de `scripts/barrier.py`:

1. Distância de cada spot à fronteira do tumor em número de camadas (BFS na grelha hexagonal, com sinal: negativo dentro do tumor), em vez de só anéis 1-3. Ir até ~8 camadas.
2. Perfil médio de cada tipo celular (composição relativa) em função da distância: myCAF, fibroblastos, macrófagos SPP1⁺, CD8⁺, nas macro e nas micrometástases.
3. Teste: nos spots do anel 1-3, a abundância de CD8⁺ correlaciona-se negativamente com myCAF e/ou SPP1⁺? Correlação de Spearman por amostra, depois meta-análise entre amostras (a unidade é a amostra, não o spot). Controlar pela densidade celular total.
4. Controlo de nulo: permutar a posição dos tipos celulares dentro do mesmo tecido mantendo a estrutura espacial (por exemplo, rodar/trocar rótulos de região) e ver se o padrão sobrevive.
5. Figuras: perfis por distância com intervalos, mapa de uma amostra com a barreira marcada.

Cuidado com a interpretação: abundâncias estimadas com o referencial scRNA-seq não são contagens de células; CD8A é muito esparso por spot e a deconvolução pode atribuir CD8⁺ a spots por semelhança com outros linfócitos T. Reportar também T células em geral.

## 5. Depois

- Estender às amostras de pulmão (5) e aos tumores primários (8) para ver se o padrão é específico do fígado.
- Amostras IX_* (Visium FFPE antigo, baixa profundidade): tratar à parte e não misturar sem verificação.
- Alternativa de deconvolução (RCTD / Tangram) numa amostra, para ver se as conclusões não dependem do cell2location.

## Checklist

- [ ] colab.zip descompactado, GPU confirmada
- [ ] c2l_map.py nas 3 primeiras amostras, tempo medido
- [ ] c2l_map.py nas restantes 10
- [ ] proximity.py e comparação com a Fig. 6 do artigo
- [ ] scripts/barrier.py e figuras
- [ ] Notebook 02 e 03 escritos em pt-PT com os resultados
- [ ] README: marcar os passos feitos
