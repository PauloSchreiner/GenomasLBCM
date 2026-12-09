#!/bin/bash
# ==============================================================================
# Lanca a pipeline destacada, sobrevivendo a queda da sessao SSH.
#
# DUAS ARMADILHAS resolvidas aqui:
#
# 1) O env conda precisa ser ativado DENTRO deste script. Um bash novo rele o
#    perfil do usuario e refaz 'conda activate base', derrubando o PATH do env
#    onde o apptainer vive. Sem isso o Snakemake monta o comando 'apptainer
#    exec' corretamente e falha com 'apptainer: command not found' (exit 127) -
#    o sintoma aparenta erro da ferramenta, nao de ambiente.
#
# 2) Maquina COMPARTILHADA. Duas protecoes somadas:
#    - nice 19  : prioridade minima. Peso 15 contra 1024 do normal, ou seja
#                 recebemos ~1,5% da CPU de um processo normal quando ha
#                 disputa. Cedemos automaticamente sob contencao.
#    - cgroup   : teto RIGIDO via systemd-run (CPUQuota/MemoryMax). O nice e'
#                 prioridade, nao limite: sozinho, numa maquina ociosa nos
#                 espalhariamos por todos os cores. O cgroup impede isso.
#                 MemoryMax tambem garante o modo de falha correto - se
#                 estourarmos a RAM, morre o NOSSO processo, nao o do vizinho.
#
#    O ionice NAO esta aqui: este host usa NVMe com escalonador 'none', que nao
#    arbitra prioridade de I/O, logo ionice seria decorativo.
# ==============================================================================
set -uo pipefail
cd "$HOME/GenomasLBCM" || exit 1

# -p faz o Snakemake imprimir o comando RESOLVIDO de cada job no log da
# corrida. Sem isso o comando real nao e' registrado em lugar nenhum: fica
# apenas o molde na regra, e as invocacoes so sobrevivem para as ferramentas
# que as auto-reportam (SPAdes, IQ-TREE). Custa algumas linhas de log.
CORES="${GENOMASLBCM_CORES:-6}"
MEM_MAX="${GENOMASLBCM_MEMMAX:-24G}"

source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda activate genomas
export PATH="$HOME/miniforge3/envs/genomas/bin:$PATH"
export APPTAINER_CACHEDIR="$PWD/data/containers"

# APPTAINER_UNSQUASH: extrai o SIF para um sandbox temporario em vez de monta-lo
# por FUSE. Obrigatorio neste host: ferramenta em JAVA (o BUSCO 6 chama
# 'stats.sh --version' do BBMap na inicializacao; o InterProScan e' java inteiro)
# TRAVA INDEFINIDAMENTE lendo o JDK de um SIF montado por squashfuse_ll - FUSE
# single-threaded nao suporta as leituras concorrentes do java. O processo fica
# em 'request_wait_answer' com 0% de CPU e nunca retorna.
# Custo: alguns segundos de extracao por job, e alguns GB temporarios.
export APPTAINER_UNSQUASH=1
command -v apptainer >/dev/null || { echo "[ERRO] apptainer fora do PATH"; exit 1; }

echo "[INFO] apptainer : $(command -v apptainer)"
echo "[INFO] teto       : ${CORES} cores (cgroup), ${MEM_MAX} RAM, nice 19"
echo "[INFO] inicio     : $(date)"
# sobrescreve a sentinela JA no inicio: sem isso, o status de uma run anterior
# (possivelmente FALHA) fica sendo exibido enquanto a run nova esta em curso
echo "EM CURSO desde $(date '+%Y-%m-%d %H:%M:%S')" > .ultima_run_status

QUOTA=$((CORES * 100))
if systemd-run --user --scope -q -p CPUQuota=1% true 2>/dev/null; then
    systemd-run --user --scope -q \
        -p CPUQuota=${QUOTA}% \
        -p MemoryMax="${MEM_MAX}" \
        nice -n 19 snakemake -p "$@"
    RC=$?
else
    echo "[AVISO] systemd-run indisponivel: seguindo so com nice (sem teto rigido)"
    nice -n 19 snakemake -p "$@"
    RC=$?
fi

echo "[INFO] fim        : $(date) (exit=$RC)"
if [ $RC -eq 0 ]; then
    echo "SUCESSO em $(date '+%Y-%m-%d %H:%M:%S')" > .ultima_run_status
else
    echo "FALHA (exit=$RC) em $(date '+%Y-%m-%d %H:%M:%S')" > .ultima_run_status
fi
exit $RC
