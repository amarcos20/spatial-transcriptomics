# Correr a deconvolução no Deucalion

1. Copiar só o necessário (~5 GB em vez de 14 GB):
   ```bash
   rsync -av --relative scripts hpc data/ref/reference.h5ad data/processed/M-ST-*.h5ad \
         <utilizador>@login.deucalion.macc.fccn.pt:spatial-transcriptomics/
   ```
2. No Deucalion, uma vez: `conda env create -f hpc/environment_c2l.yml`
3. Editar `--account` em `hpc/c2l_deucalion.sbatch` e submeter: `sbatch hpc/c2l_deucalion.sbatch`
4. Trazer os resultados: `rsync -av <utilizador>@login.deucalion.macc.fccn.pt:spatial-transcriptomics/data/c2l data/`
