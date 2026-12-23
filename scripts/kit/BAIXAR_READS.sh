#!/bin/bash
# Traz as reads brutas do servidor e CONFERE contra os md5 ja versionados.
#
# Por que vale a pena mesmo sendo 11 GB: reads sao o unico dado IRRECUPERAVEL do
# projeto. Resultado se recalcula; sequenciamento se paga de novo. Os bancos
# (110 GB) nao vem: sao re-baixaveis pelo setup.sh.
#
# A conferencia nao e' opcional. provenance/md5_entradas_pipeline.txt tem o md5
# das 8 entradas, e uma copia truncada por queda de VPN passaria despercebida -
# o arquivo .gz ate abre, so acaba antes.
set -uo pipefail
cd "$(dirname "$0")/.." || exit 1
rsync -az --info=progress2 --partial \
    paulo@143.54.32.89:GenomasLBCM/data/raw/ data/raw/ \
    --include="*.fq.gz" --exclude="*" || exit 1
echo
echo "=== conferindo md5 contra provenance/md5_entradas_pipeline.txt ==="
md5sum -c provenance/md5_entradas_pipeline.txt
