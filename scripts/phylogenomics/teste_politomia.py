#!/usr/bin/env python3
"""Teste de politomia a partir das contagens de concordancia de genes do IQ-TREE.

POR QUE ESTE SCRIPT EXISTE
--------------------------
Duas ferramentas que pareciam servir nao servem:

  * `iqtree3 --polytomy` apenas COLAPSA ramos de comprimento quase zero. Nao e'
    teste de nada. Os ramos em questao aqui medem 0,031-0,043 - tem comprimento
    real; o que e' baixo e' a concordancia entre genes. Coisas diferentes.

  * O teste de politomia de Sayyari & Mirarab (2018) vive no ASTRAL-III (`-t 10`).
    O ASTER 1.3 instalado neste projeto NAO tem nenhuma opcao de suporte - nem
    `-t 10`, nem frequencias de quarteto, nem `-u`.

Mas o `iqtree3 --gcf` ja grava, por ramo, exatamente as contagens de que o teste
precisa: quantas arvores de gene apoiam a topologia mostrada (gCF_N) e cada uma
das duas alternativas de NNI (gDF1_N, gDF2_N). Este script faz as duas inferencias
que essas contagens sustentam.

OS DOIS TESTES
--------------
1. POLITOMIA. Sob politomia dura com ILS puro, as tres resolucoes do quarteto sao
   equiprovaveis: gCF_N ~ gDF1_N ~ gDF2_N. Qui-quadrado com 2 g.l. contra essa
   expectativa. REJEITAR = ha' sinal para a resolucao mostrada, por mais fraco
   que seja o gCF absoluto. NAO REJEITAR = indistinguivel de politomia.

2. ILS PURO vs ALGO MAIS. Sob ILS puro as DUAS alternativas discordantes sao
   igualmente frequentes: gDF1_N ~ gDF2_N. Qui-quadrado com 1 g.l.
   REJEITAR = assimetria que o ILS nao explica (introgressao, erro de arvore de
   gene, violacao de modelo, atracao de ramo longo).

ARMADILHA DE LEITURA
--------------------
gCF baixo e teste de politomia rejeitado NAO se contradizem. O teste compara a
resolucao mostrada com as DUAS alternativas de NNI; ele ignora o gDFP - a fracao
de genes em que os taxons do ramo nem sequer formam um dos tres arranjos. Quando
o gDFP e' de 60-65%, a maioria dos genes esta' fora da disputa, e o teste decide
uma disputa entre a minoria restante. Por isso o script reporta o gDFP junto: sem
ele, "politomia rejeitada" soa como "ramo resolvido", e nao e' a mesma coisa.
"""
import argparse
import csv
import math
import re
import sys

TOK = re.compile(r"\(|\)|,|;|:[^(),;]+|[^(),;:]+")


def folhas_por_id(newick):
    """ID de ramo -> conjunto de folhas descendentes, lendo o .cf.branch."""
    pilha, atual, saida = [], set(), {}
    for t in TOK.findall(newick):
        if t == "(":
            pilha.append(atual)
            atual = set()
        elif t == ",":
            continue
        elif t == ")":
            fechado, atual = atual, pilha.pop()
            atual |= fechado
            saida["__pendente__"] = fechado
        elif t == ";":
            break
        elif t.startswith(":"):
            continue
        else:
            pend = saida.pop("__pendente__", None)
            if pend is not None:          # rotulo logo apos ')': e' um ID de ramo
                saida[t] = pend
            else:                          # rotulo de folha
                atual.add(t)
    saida.pop("__pendente__", None)
    return saida


def p_qui2(x, gl):
    """Cauda superior do qui-quadrado. Fechada para 1 e 2 g.l. - sem scipy."""
    if x <= 0:
        return 1.0
    if gl == 1:
        return math.erfc(math.sqrt(x / 2.0))
    if gl == 2:
        return math.exp(-x / 2.0)
    raise ValueError("so 1 ou 2 graus de liberdade")


def qui2(observado):
    esperado = sum(observado) / len(observado)
    if esperado == 0:
        return 0.0, 1.0
    x = sum((o - esperado) ** 2 / esperado for o in observado)
    return x, p_qui2(x, len(observado) - 1)


def nome_curto(folhas, maxn=3):
    nomes = sorted(f.split("__")[0] for f in folhas)
    nomes = [re.sub(r"^(SAMPLE|REF|OUTGROUP)_", "", n) for n in nomes]
    nomes = [re.sub(r"_(NRRL|ATCC|CBS|SC|GS|S288C).*$", "", n) for n in nomes]
    nomes = [n.replace("_", " ") for n in nomes]
    if len(nomes) <= maxn:
        return " + ".join(nomes)
    return f"{nomes[0]} + {len(nomes) - 1} outros"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cf-stat", required=True, help="concord.cf.stat do iqtree3 --gcf")
    ap.add_argument("--cf-branch", required=True, help="concord.cf.branch (arvore com IDs)")
    ap.add_argument("--alfa", type=float, default=0.05)
    ap.add_argument("--so-ramo-com", default="",
                    help="lista separada por virgula: so reporta ramos cujo conjunto "
                         "de folhas contenha alguma destas substrings")
    ap.add_argument("--out", help="grava a tabela em TSV")
    args = ap.parse_args()

    mapa = folhas_por_id(open(args.cf_branch).read().strip())
    filtros = [f.strip() for f in args.so_ramo_com.split(",") if f.strip()]

    linhas = []
    with open(args.cf_stat) as fh:
        for row in csv.DictReader(
                (l for l in fh if not l.startswith("#")), delimiter="\t"):
            bid = row["ID"]
            folhas = mapa.get(bid, set())
            if filtros and not any(
                    any(f in x for x in folhas) for f in filtros):
                continue
            n1, n2, n3 = (int(row["gCF_N"]), int(row["gDF1_N"]), int(row["gDF2_N"]))
            x_pol, p_pol = qui2([n1, n2, n3])
            x_ils, p_ils = qui2([n2, n3])
            linhas.append({
                "id": bid,
                "clado": nome_curto(folhas),
                "n_folhas": len(folhas),
                "comprimento": float(row["Length"]),
                "gCF": float(row["gCF"]),
                "gDFP": float(row["gDFP"]),
                "sCF": float(row["sCF"]),
                "gCF_N": n1, "gDF1_N": n2, "gDF2_N": n3,
                "qui2_politomia": round(x_pol, 1),
                "p_politomia": p_pol,
                "politomia_rejeitada": "sim" if p_pol < args.alfa else "NAO",
                "qui2_simetria": round(x_ils, 2),
                "p_simetria": p_ils,
                "ils_puro_rejeitado": "sim" if p_ils < args.alfa else "nao",
            })

    linhas.sort(key=lambda r: r["gCF"])

    print(f"{'ID':>4} {'gCF':>6} {'gDFP':>6}  "
          f"{'gCF_N':>6} {'gDF1':>5} {'gDF2':>5}  "
          f"{'politomia':>20}  {'simetria gDF1=gDF2':>20}  clado")
    print("-" * 132)
    for r in linhas:
        pol = f"X2={r['qui2_politomia']:.0f} p={r['p_politomia']:.1e} {r['politomia_rejeitada']}"
        sim = f"X2={r['qui2_simetria']:.1f} p={r['p_simetria']:.1e} {r['ils_puro_rejeitado']}"
        print(f"{r['id']:>4} {r['gCF']:6.2f} {r['gDFP']:6.2f}  "
              f"{r['gCF_N']:6d} {r['gDF1_N']:5d} {r['gDF2_N']:5d}  "
              f"{pol:>20}  {sim:>20}  {r['clado']}")

    if args.out:
        with open(args.out, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(linhas[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(linhas)
        print(f"\n-> {args.out}", file=sys.stderr)

    nao_rej = [r for r in linhas if r["politomia_rejeitada"] == "NAO"]
    print(f"\n{len(linhas)} ramos testados; "
          f"{len(nao_rej)} indistinguiveis de politomia (alfa={args.alfa}).")
    if nao_rej:
        for r in nao_rej:
            print(f"   ID={r['id']}  gCF={r['gCF']:.2f}%  {r['clado']}")


if __name__ == "__main__":
    main()
