#!/bin/bash
# Prepara colab_bundle/ (para carregar para o Google Drive) com o mínimo para correr o c2l_map.py no Colab.
# Uso: bash scripts/make_colab_bundle.sh [amostras...]   (por omissão: amostras de fígado com micro e macrometástase)
set -euo pipefail
cd "$(dirname "$0")/.."
SAMPLES=${@:-"M-ST-12 M-ST-24 M-ST-11 M-ST-09 M-ST-05 M-ST-06 M-ST-07 M-ST-22 M-ST-23 M-ST-25 M-ST-26 M-ST-36 M-ST-38"}
B=colab_bundle/spatial-transcriptomics
mkdir -p $B/scripts $B/data/processed $B/data/c2l
cp scripts/c2l_map.py scripts/c2l_reference.py $B/scripts/
mkdir -p $B/data/ref && cp -u data/ref/reference.h5ad $B/data/ref/
[ -f data/c2l/ref_signatures.csv ] && cp data/c2l/ref_signatures.csv $B/data/c2l/ || echo "(sem ref_signatures.csv: o Colab treina a referência)"
for s in $SAMPLES; do cp -u data/processed/$s.h5ad $B/data/processed/; done
du -sh $B
echo "Carrega a pasta $B para o Drive (O meu disco/)."
