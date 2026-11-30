#!/bin/bash
# ==============================================================================
# verify_delivery.sh - confere os FASTQs recebidos contra os checksums do
# fornecedor, UMA VEZ por entrega.
#
# Fica FORA do DAG do Snakemake de proposito: cada fornecedor nomeia e formata
# o arquivo de checksums do seu jeito (data_md5.txt, md5.txt, MD5.txt,
# checksums.md5, colunas invertidas, caminhos relativos variados). Colocar esse
# parsing como dependencia da pipeline faria a proxima entrega travar a analise
# por um detalhe de formatacao do fornecedor.
#
# O registro dos nossos proprios hashes, que nao depende de formato nenhum,
# esta na pipeline (regra record_input_checksums).
#
# Uso:  ./scripts/verify_delivery.sh [diretorio]     (default: data/raw)
# ==============================================================================
set -uo pipefail
cd "$(dirname "$0")/.." || exit 1
BUSCA="${1:-data/raw}"
OUT="provenance/verificacao_entrega_$(date +%Y-%m-%d_%H-%M-%S).txt"
mkdir -p provenance

{
echo "Verificacao de integridade da entrega"
echo "Data : $(date '+%Y-%m-%d %H:%M:%S')"
echo "Busca: $BUSCA"
echo "======================================================================"

mapfile -t ARQS < <(find "$BUSCA" -maxdepth 4 -type f \
    \( -iname "*md5*" -o -iname "*.md5" -o -iname "*checksum*" -o -iname "*.sha256" \) \
    ! -iname "*.fq.gz" ! -iname "*.fastq.gz" 2>/dev/null | sort)

if [ ${#ARQS[@]} -eq 0 ]; then
    echo
    echo "NENHUM arquivo de checksum encontrado em $BUSCA."
    echo
    echo "Isso nao significa que os dados estao corrompidos - significa que nao"
    echo "da' para VERIFICAR. Peca a lista de checksums ao fornecedor; sem ela"
    echo "nao ha como distinguir montagem ruim de download corrompido."
    echo
    echo "Os hashes dos arquivos que a pipeline consome continuam registrados"
    echo "em provenance/checksums/ (regra record_input_checksums)."
    TOTAL_FALHAS=0
else
    TOTAL_FALHAS=0
    for f in "${ARQS[@]}"; do
        echo
        echo "--- $f"
        dir=$(dirname "$f")
        # detecta o algoritmo pelo tamanho do primeiro campo
        larg=$(awk 'NF>=2 {print length($1); exit}' "$f")
        case "$larg" in
            32) cmd=md5sum   ;;
            40) cmd=sha1sum  ;;
            64) cmd=sha256sum;;
            *)  echo "    IGNORADO: primeiro campo tem $larg chars, nao parece hash"
                continue ;;
        esac
        echo "    algoritmo detectado: $cmd"
        # -c precisa rodar no diretorio dos arquivos (caminhos sao relativos)
        saida=$( cd "$dir" && $cmd -c "$(basename "$f")" 2>&1 )
        echo "$saida" | sed 's/^/    /'
        n_ok=$(echo "$saida" | grep -c ": OK$")
        n_bad=$(echo "$saida" | grep -cE ": (FAILED|FALHOU)")
        echo "    => $n_ok OK, $n_bad com falha"
        TOTAL_FALHAS=$((TOTAL_FALHAS + n_bad))
    done
fi

echo
echo "======================================================================"
if [ "$TOTAL_FALHAS" -eq 0 ]; then
    echo "RESULTADO: nenhuma falha de integridade detectada."
else
    echo "RESULTADO: $TOTAL_FALHAS ARQUIVO(S) COM FALHA DE INTEGRIDADE."
    echo "NAO prossiga com a analise: baixe novamente os arquivos afetados."
fi
echo "======================================================================"
} 2>&1 | tee "$OUT"

echo
echo "[registro salvo em $OUT]"
