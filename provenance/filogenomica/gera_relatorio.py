#!/usr/bin/env python3
"""Monta o relatorio de filogenomica embutindo os SVGs ja' gerados.

Os cinco SVGs tem blocos <defs><style> IDENTICOS (md5 conferido). Em SVG inline
dentro de HTML esse <style> vale para o documento inteiro, nao so' para aquele
SVG - cinco copias seriam redundantes, e se um dia divergirem a ultima venceria e
quebraria as figuras anteriores em silencio. Entao: tira de todas e define uma
vez na folha de estilo da pagina.
"""
import pathlib
import re
import sys

BASE = pathlib.Path("/home/paulo/1_LAB/GenomasLBCM/provenance/filogenomica/figuras")
SAIDA = pathlib.Path(sys.argv[1])
MODELO = pathlib.Path(sys.argv[2])

RE_DEFS = re.compile(r"<defs><style>.*?</style></defs>", re.S)

FIGS = {
    "FIG_OGATAEA_ML": "fig1_concatenada.svg",
    "FIG_OGATAEA_GCF": "fig2_concordancia.svg",
    "FIG_SF118": "phaffomycetales_concordancia.svg",
    "FIG_SF104": "debaryomycetaceae24_concordancia.svg",
}

html = MODELO.read_text()
assinaturas = set()

for chave, nome in FIGS.items():
    svg = (BASE / nome).read_text().strip()
    m = RE_DEFS.search(svg)
    if not m:
        sys.exit(f"ERRO: {nome} nao tem o bloco <defs><style> esperado")
    assinaturas.add(m.group(0))
    svg = RE_DEFS.sub("", svg)
    marca = "{{" + chave + "}}"
    if marca not in html:
        sys.exit(f"ERRO: marcador {marca} nao esta' no modelo")
    html = html.replace(marca, svg, 1)

if len(assinaturas) != 1:
    sys.exit(f"ERRO: os SVGs tem {len(assinaturas)} blocos de estilo diferentes; "
             f"embutir todos faria o ultimo sobrescrever os outros")

restantes = re.findall(r"\{\{[A-Z_]+\}\}", html)
if restantes:
    sys.exit(f"ERRO: marcadores nao substituidos: {sorted(set(restantes))}")

SAIDA.write_text(html)
print(f"{len(FIGS)} figuras embutidas -> {SAIDA}  ({len(html) // 1024} KB)")
