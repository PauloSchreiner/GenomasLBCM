#!/bin/bash
# ==============================================================================
# run_status.sh - panorama compacto do estado da pipeline.
# Serve para acompanhar run longa sem ler log gigante.
#   ./scripts/run_status.sh            (uma vez)
#   watch -n 60 ./scripts/run_status.sh  (atualizando)
# ==============================================================================
cd "$(dirname "$0")/.." || exit 1
SAMPLES="${GENOMASLBCM_SAMPLES:-samples.tsv}"

echo "=============================================================="
echo " GenomasLBCM - estado em $(date '+%Y-%m-%d %H:%M:%S')"
echo "=============================================================="

# --- processo ---
if pgrep -u "$USER" -f "bin/snakemake" > /dev/null; then
    PID=$(pgrep -u "$USER" -f "bin/snakemake" | head -1)
    NI=$(ps -o ni= -p "$PID" | tr -d ' ')
    echo "Snakemake : RODANDO (pid $PID, nice $NI)"
else
    echo "Snakemake : parado"
fi

# --- sentinela da ultima run destacada ---
if [ -f .ultima_run_status ]; then
    echo "Ultima run: $(cat .ultima_run_status)"
fi

# --- progresso pelo log mais recente ---
# usa o log da ultima run de pipeline, nao o mais recente de run_logs/ -
# logs de pre-download e inspecao sao mais novos e mostrariam etapa errada
LOG=$(cat .ultimo_log_fase1 2>/dev/null)
[ -s "$LOG" ] || LOG=$(ls -t run_logs/*.log 2>/dev/null | grep -vE "prepull|inspect" | head -1)
if [ -n "$LOG" ]; then
    echo "Log       : $LOG"
    P=$(grep -oE "[0-9]+ of [0-9]+ steps \([0-9]+%\) done" "$LOG" | tail -1)
    [ -n "$P" ] && echo "Progresso : $P"
    E=$(grep -c "Error in rule" "$LOG" 2>/dev/null)
    [ "${E:-0}" -gt 0 ] && echo "ERROS     : $E (grep 'Error in rule' no log)"
    R=$(grep -E "^(local)?rule " "$LOG" | tail -1 | sed 's/://')
    [ -n "$R" ] && echo "Etapa     : $R"
fi

# --- carga da maquina (somos bons vizinhos?) ---
echo "--------------------------------------------------------------"
printf "Load avg  : %s   (de %s cores)\n" "$(cut -d' ' -f1-3 /proc/loadavg)" "$(nproc)"
OTHERS=$(ps -eo pcpu,user --no-headers | awk -v me="$USER" '$2!=me {s+=$1} END{printf "%.1f", s/100}')
MINE=$(ps -eo pcpu,user --no-headers | awk -v me="$USER" '$2==me {s+=$1} END{printf "%.1f", s/100}')
echo "CPU       : nos ~${MINE} cores | outros ~${OTHERS} cores"
free -g | awk 'NR==2{printf "RAM       : %s GB em uso, %s GB livres de %s GB\n", $3, $7, $2}'

# --- progresso por amostra ---
echo "--------------------------------------------------------------"
printf "%-8s %-6s %-6s %-6s %-6s %-6s %-6s\n" AMOSTRA clean dsamp gscope montag busco relato
# pula comentarios e a linha de header (que nao e' mais a linha 1: o manifesto
# tem bloco de comentarios no topo)
awk -F'\t' '$1 !~ /^#/ && $1 != "sample" && NF>1 {print $1}' "$SAMPLES" 2>/dev/null | while read -r s; do
    [ -n "$s" ] || continue
    c="-"; [ -e "results/01_clean_data/${s}_1.fastq.gz" ] && c="ok"
    d="-"; [ -e "results/01c_downsample/${s}_1.fastq.gz" ] && d="ok"
    g="-"; [ -e "results/qc_reports/genomescope/${s}/summary.txt" ] && g="ok"
    a="-"; [ -e "results/02_assembly/${s}/scaffolds.fasta" ] && a="ok"
    b="-"; ls results/qc_reports/busco/${s}/short_summary.specific.*.txt >/dev/null 2>&1 && b="ok"
    r="-"; [ -e "results/qc_reports/${s}_assembly_summary.txt" ] && r="ok"
    printf "%-8s %-6s %-6s %-6s %-6s %-6s %-6s\n" "$s" "$c" "$d" "$g" "$a" "$b" "$r"
done
echo "=============================================================="
