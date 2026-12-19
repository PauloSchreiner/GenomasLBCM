#!/usr/bin/env python3
"""Mede a cobertura da anotacao funcional, para comparar pontos no tempo.

POR QUE EXISTE
--------------
A anotacao pesada custa de 7 a 13 h, e a mais cara delas (InterProScan, 4-10 h)
se sobrepoe em parte ao que o eggNOG ja' entrega de graca. Sem medir, nao ha'
como saber se a hora extra valeu - e a resposta importa para decidir se vale
repetir em trabalhos futuros.

A METRICA PRINCIPAL
-------------------
Fracao de proteinas cujo `Product` ainda e' "hypothetical protein". E' o numero
que a etapa existe para reduzir. Linha de base medida em 19/12/2026, antes de
qualquer etapa pesada: 76,7% (SF104), 79,2% (SF118), 82,6% (SF109).

O QUE O SCRIPT **NAO** FAZ
--------------------------
Nao soma as colunas para dizer "a anotacao melhorou X%". Um gene pode ganhar
InterPro, EggNog e GO ao mesmo tempo; somar contaria o mesmo gene tres vezes.
Por isso reporta cada coluna separada, mais a CONTAGEM DE VIAS por gene - quantas
fontes independentes anotaram cada um. Gene anotado por duas vias e' evidencia
mais forte que gene anotado por uma, e isso se perde numa soma.
"""
import argparse
import csv
import re
import sys
from pathlib import Path

# colunas da tabela do funannotate que contam como "evidencia funcional".
# Product e Translation ficam de fora: toda proteina tem os dois, logo nao
# discriminam nada.
COLUNAS_EVIDENCIA = ["Name", "EC_number", "BUSCO", "PFAM", "InterPro",
                     "EggNog", "COG", "GO Terms", "Secreted", "Membrane",
                     "Protease", "CAZyme"]

# as vias INDEPENDENTES de atribuicao de funcao. PFAM e InterPro nao entram como
# vias separadas: o InterProScan inclui o proprio Pfam, entao conta-las como duas
# inflaria a concordancia artificialmente.
VIAS = {
    "dominio": ["PFAM", "InterPro"],
    "ortologia": ["EggNog", "COG"],
    "familia_curada": ["Protease", "CAZyme"],
    "conservacao": ["BUSCO"],
}

RE_HIPOTETICA = re.compile(r"hypothetical", re.I)


def le_tabela(caminho):
    with open(caminho, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def mede(caminho, rotulo, amostra):
    linhas = le_tabela(caminho)
    if not linhas:
        sys.exit(f"ERRO: {caminho} sem linhas")

    faltando = [c for c in COLUNAS_EVIDENCIA if c not in linhas[0]]
    if faltando:
        print(f"  [aviso] colunas ausentes em {rotulo}: {faltando}", file=sys.stderr)

    total = len(linhas)
    hip = sum(1 for r in linhas if RE_HIPOTETICA.search(r.get("Product") or ""))

    por_coluna = {c: sum(1 for r in linhas if (r.get(c) or "").strip())
                  for c in COLUNAS_EVIDENCIA if c in linhas[0]}

    # quantas VIAS independentes anotaram cada gene
    hist_vias = {}
    for r in linhas:
        n = sum(1 for cols in VIAS.values()
                if any((r.get(c) or "").strip() for c in cols if c in r))
        hist_vias[n] = hist_vias.get(n, 0) + 1

    return {
        "amostra": amostra,
        "ponto": rotulo,
        "total": total,
        "hipoteticas": hip,
        "pct_hipoteticas": 100.0 * hip / total,
        "por_coluna": por_coluna,
        "vias": hist_vias,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tabela", action="append", required=True,
                    metavar="AMOSTRA:ROTULO:CAMINHO",
                    help="tabela .annotations.txt do funannotate. Repetir por "
                         "amostra e por ponto de medida.")
    ap.add_argument("--out", required=True, help="TSV comparativo")
    args = ap.parse_args()

    medidas = []
    for spec in args.tabela:
        partes = spec.split(":", 2)
        if len(partes) != 3:
            sys.exit(f"ERRO: formato esperado AMOSTRA:ROTULO:CAMINHO, recebi '{spec}'")
        amostra, rotulo, caminho = partes
        if not Path(caminho).is_file():
            sys.exit(f"ERRO: nao existe: {caminho}")
        medidas.append(mede(caminho, rotulo, amostra))

    todas_cols = []
    for m in medidas:
        for c in m["por_coluna"]:
            if c not in todas_cols:
                todas_cols.append(c)

    with open(args.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["amostra", "ponto", "total", "hipoteticas", "pct_hipoteticas"]
                   + todas_cols + ["vias_0", "vias_1", "vias_2", "vias_3", "vias_4"])
        for m in medidas:
            w.writerow([m["amostra"], m["ponto"], m["total"], m["hipoteticas"],
                        f"{m['pct_hipoteticas']:.2f}"]
                       + [m["por_coluna"].get(c, "") for c in todas_cols]
                       + [m["vias"].get(i, 0) for i in range(5)])

    # --- relatorio em tela ---------------------------------------------------
    print(f"\n{'amostra':<9} {'ponto':<16} {'total':>6} {'hipoteticas':>12} {'%':>7}")
    print("-" * 56)
    for m in medidas:
        print(f"{m['amostra']:<9} {m['ponto']:<16} {m['total']:>6} "
              f"{m['hipoteticas']:>12} {m['pct_hipoteticas']:>6.1f}%")

    # ganho marginal, por amostra, na ordem em que os pontos foram passados
    print(f"\n{'amostra':<9} {'de':<16} -> {'para':<16} {'reducao':>9}")
    print("-" * 56)
    por_amostra = {}
    for m in medidas:
        por_amostra.setdefault(m["amostra"], []).append(m)
    houve = False
    for amostra, ms in por_amostra.items():
        for a, b in zip(ms, ms[1:]):
            d = a["pct_hipoteticas"] - b["pct_hipoteticas"]
            print(f"{amostra:<9} {a['ponto']:<16} -> {b['ponto']:<16} "
                  f"{d:>8.1f} pp")
            houve = True
    if not houve:
        print("  (so um ponto de medida por amostra; nada a comparar ainda)")

    print(f"\n{'amostra':<9} {'ponto':<16}  anotados por N vias independentes")
    print("-" * 64)
    for m in medidas:
        v = m["vias"]
        detalhe = "  ".join(f"{i}:{v.get(i,0)}" for i in range(5))
        print(f"{m['amostra']:<9} {m['ponto']:<16}  {detalhe}")
    print("\n  (via = dominio | ortologia | familia_curada | conservacao."
          "\n   PFAM e InterPro contam como UMA via: o InterProScan inclui o Pfam.)")

    print(f"\n-> {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
