#!/bin/bash
# Prepara (e confere) a copia do projeto para pendrive / disco externo.
#
# O QUE VAI, E POR QUE
# --------------------
#   .git/                 a historia inteira do projeto - commits, mensagens,
#                         e o raciocinio registrado em cada um
#   scripts/ workflow/    o codigo
#   docs/ provenance/     os documentos e o registro de cada decisao
#   entregas/             o que se mostra para alguem de fora
#   config.yaml samples*  a configuracao
#   data/marcadores_tipo/ os paineis de material-tipo do GenBank (692 KB)
#   data/raw/             as reads brutas (11 GB) - UNICO DADO IRRECUPERAVEL
#   kit_estudo/           ~1 GB de resultados pequenos e de alto valor
#
# O QUE NAO VAI, E POR QUE NAO PRECISA
# ------------------------------------
#   data/containers/  14 GB   imagens Apptainer, re-baixadas no primeiro uso
#   data/dbs/         9,2 GB  bancos, re-baixados pelo setup.sh
#   results/          5,9 GB  corridas de TESTE neste PC (test_sample, boidinii,
#                             pseudolambica). Os resultados de verdade estavam no
#                             servidor e estao no kit_estudo.
#
# Total: ~13 GB. Cabe num pendrive de 16 GB.
#
# A VERIFICACAO NAO E' OPCIONAL. Pendrive corrompe, e copia truncada de .fq.gz
# abre normalmente - so acaba antes. Por isso o script grava um manifesto md5 e
# tem um modo --conferir para rodar DEPOIS, a partir do pendrive.
set -uo pipefail

ORIGEM="$(cd "$(dirname "$0")/../.." && pwd)"
MODO="${1:-}"
DESTINO="${2:-}"

ITENS=(.git scripts workflow docs provenance entregas
       config.yaml config.server.yaml samples.tsv samples_test.tsv
       samples_diagnostico.tsv setup.sh README.md .gitignore
       data/marcadores_tipo data/phylogenomics data/raw kit_estudo)

uso() {
    cat <<FIM
uso:
  $0 copiar   /caminho/do/pendrive     copia e gera o manifesto md5
  $0 conferir /caminho/do/pendrive     confere a copia contra o manifesto
FIM
    exit 1
}

[ -n "$MODO" ] && [ -n "$DESTINO" ] || uso

case "$MODO" in
copiar)
    [ -d "$DESTINO" ] || { echo "[ERRO] destino nao existe: $DESTINO"; exit 1; }

    # Copiar enquanto algo ainda esta BAIXANDO produz copia incompleta sem aviso:
    # o rsync falha com "file has vanished" ou leva um .fq.gz pela metade. Medido
    # na primeira execucao deste script - o kit_estudo deu FALHOU porque o
    # download dele ainda corria.
    if pgrep -f "rsync.*143\.54\.32\.89" > /dev/null 2>&1; then
        echo "[ERRO] ainda ha download do servidor em andamento."
        echo "       Espere terminar - copiar agora leva arquivo pela metade."
        echo "       Acompanhe com: du -sh data/raw kit_estudo"
        exit 1
    fi
    ALVO="$DESTINO/GenomasLBCM"
    mkdir -p "$ALVO" || exit 1

    echo "=== espaco ==="
    PRECISA=$(cd "$ORIGEM" && du -scb "${ITENS[@]}" 2>/dev/null | tail -1 | cut -f1)
    LIVRE=$(df -B1 --output=avail "$DESTINO" | tail -1)
    printf "  precisa: %s\n  livre:   %s\n" \
        "$(numfmt --to=iec "$PRECISA")" "$(numfmt --to=iec "$LIVRE")"
    [ "$LIVRE" -gt "$PRECISA" ] || {
        echo "[ERRO] nao cabe. Deixe data/raw de fora, ou use disco maior."; exit 1; }

    echo "=== copiando ==="
    for item in "${ITENS[@]}"; do
        [ -e "$ORIGEM/$item" ] || { echo "  [pula] $item (nao existe aqui)"; continue; }
        printf "  %-26s " "$item"
        rsync -a --info=stats1 "$ORIGEM/$item" "$ALVO/$(dirname "$item")/" \
            2>/dev/null >/dev/null && echo ok || echo FALHOU
    done

    echo "=== gerando manifesto md5 (demora: le tudo uma vez) ==="
    ( cd "$ALVO" && find . -type f -not -path "./.git/*" -print0 \
        | sort -z | xargs -0 md5sum > MANIFESTO_MD5.txt )
    echo "  $(wc -l < "$ALVO/MANIFESTO_MD5.txt") arquivos no manifesto"

    cat > "$ALVO/LEIA-ME.txt" <<FIM
Copia do projeto GenomasLBCM, feita em $(date +%d/%m/%Y).

COMECE POR:
  docs/GUIA_PARA_REFAZER.md   o guia, com exercicios que rodam so no laptop
  docs/GLOSSARIO.md           os termos (deixe aberto ao lado)
  docs/TRILHA_DO_PROJETO.md   a historia do projeto, fase por fase

CONFERIR ESTA COPIA (faca isto antes de confiar nela):
  scripts/kit/PREPARA_PENDRIVE.sh conferir .

O QUE NAO ESTA AQUI, e nao precisa estar:
  data/containers/  imagens de container - re-baixadas no primeiro uso
  data/dbs/         bancos (110 GB no servidor) - re-baixados pelo setup.sh
  results/          corridas de teste; os resultados reais estao em kit_estudo/
FIM
    echo
    echo "=== pronto ==="
    du -sh "$ALVO"
    echo "  confira depois com: $0 conferir $DESTINO"
    ;;

conferir)
    ALVO="$DESTINO"
    [ -f "$ALVO/MANIFESTO_MD5.txt" ] || ALVO="$DESTINO/GenomasLBCM"
    [ -f "$ALVO/MANIFESTO_MD5.txt" ] || {
        echo "[ERRO] MANIFESTO_MD5.txt nao encontrado em $DESTINO"; exit 1; }
    echo "=== conferindo $(wc -l < "$ALVO/MANIFESTO_MD5.txt") arquivos ==="
    ( cd "$ALVO" && md5sum -c --quiet MANIFESTO_MD5.txt ) && \
        echo "TUDO OK" || echo "[ERRO] ha arquivos diferentes ou faltando (acima)"
    ;;

*) uso ;;
esac
