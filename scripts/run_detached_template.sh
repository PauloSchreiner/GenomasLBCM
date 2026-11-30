#!/bin/bash
# Lanca a pipeline destacada, sobrevivendo a queda da sessao SSH.
#
# CRITICO: o env conda precisa ser ativado AQUI DENTRO. Um bash novo rele o
# perfil do usuario e refaz 'conda activate base', derrubando o PATH do env
# onde o apptainer vive. Sem isso o Snakemake monta o comando 'apptainer exec'
# corretamente mas falha com 'apptainer: command not found' (exit 127), e o
# sintoma aparenta erro da ferramenta, nao de ambiente.
set -uo pipefail
cd "$HOME/GenomasLBCM" || exit 1
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda activate genomas
export PATH="$HOME/miniforge3/envs/genomas/bin:$PATH"
export APPTAINER_CACHEDIR="$PWD/data/containers"
command -v apptainer >/dev/null || { echo "[ERRO] apptainer fora do PATH"; exit 1; }
echo "[INFO] apptainer: $(command -v apptainer)"
echo "[INFO] inicio: $(date)"

# nice/ionice: maquina compartilhada. O nice e' efetivo para CPU; o ionice e'
# praticamente inocuo neste host porque o NVMe usa escalonador 'none', que nao
# arbitra prioridade de I/O - mantido por ser inofensivo e util em outro disco.
nice -n 19 ionice -c 3 snakemake "$@"
RC=$?
echo "[INFO] fim: $(date) (exit=$RC)"
# sentinela legivel por run_status.sh
if [ $RC -eq 0 ]; then
    echo "SUCESSO em $(date '+%Y-%m-%d %H:%M:%S')" > .ultima_run_status
else
    echo "FALHA (exit=$RC) em $(date '+%Y-%m-%d %H:%M:%S')" > .ultima_run_status
fi
exit $RC
