#!/bin/bash
# ==============================================================================
# Registra a proveniencia da corrida num unico comando.
#
# Junta tres coisas que respondem perguntas diferentes, e e' por isso que sao
# tres scripts e nao um:
#
#   1. COM QUE VERSAO de que ferramenta   -> make_provenance_report.py
#   2. COM QUE COMANDO                     -> coleta_comandos.py
#   3. DE QUE CALCULO veio cada numero     -> recalcula_medicoes.py
#
# O primeiro e o segundo apenas LEEM estado (segundos, sem dependencia). O
# terceiro COMPUTA sobre os dados (minutos, e precisa das saidas da pipeline).
# Modos de falha distintos, logo separados - mas um comando os dispara.
#
# Ganho de os tres rodarem juntos: as invocacoes do script de medicoes sao
# capturadas pelo coletor de comandos, de modo que o item 3 fica documentado
# pelo item 2.
#
# Rodar na maquina onde a pipeline rodou: results/ e .snakemake/ vivem la, e
# nenhum dos dois e' versionado.
# ==============================================================================
set -uo pipefail
cd "$(dirname "$0")/../.." || exit 1

OUT=provenance
mkdir -p "$OUT/medicoes"
CFG=("config.yaml")
[ -f config.server.yaml ] && CFG+=("config.server.yaml")

falhou=0

echo "=============== 1/3  versoes, digests e checksums"
if python3 scripts/make_provenance_report.py \
       --configfile "${CFG[@]}" \
       --out "$OUT/RELATORIO_REPRODUTIBILIDADE.md"; then
    echo "  -> $OUT/RELATORIO_REPRODUTIBILIDADE.md"
else
    echo "  [FALHOU]"; falhou=1
fi

echo
echo "=============== 2/3  comandos de cada etapa"
if python3 scripts/proveniencia/coleta_comandos.py \
       --out "$OUT/COMANDOS.md"; then
    echo "  -> $OUT/COMANDOS.md"
else
    echo "  [FALHOU]"; falhou=1
fi

echo
echo "=============== 3/3  recalculo das medicoes"
if python3 scripts/medicoes/recalcula_medicoes.py --out "$OUT/medicoes"; then
    echo "  -> $OUT/medicoes/MEDICOES.md"
else
    echo "  [FALHOU]"; falhou=1
fi

echo
if [ $falhou -eq 0 ]; then
    echo "=============== OK. Commitar provenance/ para o registro sair da maquina."
else
    echo "=============== TERMINOU COM FALHA em ao menos uma etapa (ver acima)."
fi
exit $falhou
