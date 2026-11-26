#!/bin/bash
# cell2location no Deucalion (partição A100). Preencher --account com o projeto (contas GPU acabam em "g").
#SBATCH --job-name=c2l
#SBATCH --account=CHANGE_ME_g
#SBATCH --partition=normal-a100-40
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out
#
# Uso (a partir da raiz do projeto no Deucalion):
#   sbatch hpc/c2l_deucalion.sbatch                       # referência + amostras por omissão
#   SAMPLES="M-ST-05 M-ST-06" sbatch hpc/c2l_deucalion.sbatch
set -euo pipefail
mkdir -p logs
source ~/miniconda3/etc/profile.d/conda.sh
conda activate c2l
nvidia-smi --query-gpu=name,memory.total --format=csv

SAMPLES=${SAMPLES:-"M-ST-12 M-ST-36 M-ST-06"}
[ -f data/c2l/ref_signatures.csv ] || python scripts/c2l_reference.py --epochs 250 --accelerator gpu
python scripts/c2l_map.py $SAMPLES --epochs 30000 --accelerator gpu
