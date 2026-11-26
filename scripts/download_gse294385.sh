#!/usr/bin/env bash
# Descarrega e extrai todas as amostras do GSE294385 para data/raw/<GSM>/ (4 em paralelo).
set -euo pipefail
cd "$(dirname "$0")/.."
get() {
  f=$1; gsm=${f%%_*}; d=data/raw/$gsm
  [ -d "$d/${f#*_}" ] 2>/dev/null && return 0
  ls -d $d/*/filtered_feature_bc_matrix >/dev/null 2>&1 && { echo "skip $gsm"; return 0; }
  mkdir -p "$d"
  url="https://ftp.ncbi.nlm.nih.gov/geo/samples/${gsm:0:7}nnn/$gsm/suppl/$f"
  curl -sf --retry 3 --max-time 1800 -o "$d/$f" "$url" && tar -xzf "$d/$f" -C "$d" --no-same-owner && rm "$d/$f" && echo "ok $gsm" || echo "FAIL $gsm"
}
export -f get
xargs -P 4 -I{} bash -c 'get {}' < data/filelist.txt
echo "ALL DONE"
