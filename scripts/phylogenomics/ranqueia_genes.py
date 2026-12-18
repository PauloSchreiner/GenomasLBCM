#!/usr/bin/env python3
"""Ranqueia genes por sinal filogenetico, a partir das arvores de gene ja' prontas.

PARA QUE SERVE
--------------
Duas necessidades distintas, mesmo ranking:

  1. Reduzir a matriz sem perder sinal. Um modelo heterogeneo entre sitios
     (C20/C60) precisa de memoria proporcional ao numero de sitios: sobre
     1,38 M de colunas o IQ-TREE exigiu 85 GB numa maquina de 91 GB. Com os N
     melhores genes a mesma analise cabe.

  2. Testar se os genes de pouco sinal estao diluindo o resultado.

A METRICA
---------
`treeness` = soma dos ramos INTERNOS / soma de TODOS os ramos.

Ramo interno e' o que carrega informacao sobre agrupamento; ramo terminal, nao.
Um gene cuja arvore e' quase so' ramo terminal tem pouca estrutura a oferecer -
e' sobretudo substituicao privada de cada taxon. Treeness alto significa que a
divergencia do gene esta' concentrada onde ela informa topologia.

TRES COISAS QUE ESTE SCRIPT NAO FAZ, DE PROPOSITO
-------------------------------------------------
* Nao ranqueia por comprimento total de arvore. Gene muito divergente teria nota
  alta, e divergencia alta aproxima saturacao - o oposto do que se quer.
* Nao ranqueia por suporte de bootstrap: as arvores de gene foram feitas com
  `-S` sem bootstrap, entao esse numero nao existe aqui.
* Nao usa a metrica para AFIRMAR nada sobre um gene individual. Serve so' para
  ordenar e cortar.

A ordem das arvores em genetrees.treefile corresponde a ordem dos `charset` em
genetrees.best_model.nex - e' assim que o modo `-S` do IQ-TREE grava. O script
confere que as duas contagens batem e aborta se nao baterem, em vez de parear
gene errado com arvore errada silenciosamente.
"""
import argparse
import re
import sys

TOK = re.compile(r"\(|\)|,|;|:[^(),;]+|[^(),;:]+")
RE_CHARSET = re.compile(r"charset\s+(\S+)\s*=")


class No:
    __slots__ = ("filhos", "nome", "bl", "pai")

    def __init__(self):
        self.filhos, self.nome, self.bl, self.pai = [], None, 0.0, None


def parse(txt):
    raiz = No()
    cur = raiz
    for t in TOK.findall(txt):
        if t == "(":
            n = No(); n.pai = cur; cur.filhos.append(n); cur = n
        elif t == ",":
            n = No(); n.pai = cur.pai; cur.pai.filhos.append(n); cur = n
        elif t == ")":
            cur = cur.pai
        elif t == ";":
            break
        elif t.startswith(":"):
            try:
                cur.bl = float(t[1:])
            except ValueError:
                cur.bl = 0.0
        else:
            if not cur.filhos:
                cur.nome = t
    return raiz


def metricas(newick):
    raiz = parse(newick)
    internos, terminais, n_folhas = 0.0, 0.0, 0

    def rec(n):
        nonlocal internos, terminais, n_folhas
        if not n.filhos:
            n_folhas += 1
            terminais += n.bl
        else:
            if n.pai is not None:
                internos += n.bl
            for f in n.filhos:
                rec(f)
    rec(raiz)
    total = internos + terminais
    return {
        "n_taxons": n_folhas,
        "comprimento_total": total,
        "ramos_internos": internos,
        "treeness": internos / total if total > 0 else 0.0,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genetrees", required=True, help="genetrees.treefile")
    ap.add_argument("--particoes", required=True, help="genetrees.best_model.nex")
    ap.add_argument("--out", required=True)
    ap.add_argument("--top", type=int, help="grava tambem a lista dos N melhores")
    ap.add_argument("--out-top", help="arquivo com os nomes dos N melhores, um por linha")
    args = ap.parse_args()

    nomes = RE_CHARSET.findall(open(args.particoes).read())
    arvores = [l.strip() for l in open(args.genetrees) if l.strip()]

    if len(nomes) != len(arvores):
        sys.exit(f"ERRO: {len(nomes)} charsets mas {len(arvores)} arvores. "
                 f"O pareamento gene<->arvore depende de serem a mesma ordem e "
                 f"a mesma quantidade; abortando para nao parear errado.")

    linhas = []
    for nome, nw in zip(nomes, arvores):
        if nw in (";", "();"):            # placeholder de gene nao estimado
            continue
        m = metricas(nw)
        if m["n_taxons"] < 4:
            continue
        m["gene"] = nome
        linhas.append(m)

    linhas.sort(key=lambda r: -r["treeness"])

    campos = ["gene", "n_taxons", "treeness", "ramos_internos", "comprimento_total"]
    with open(args.out, "w") as fh:
        fh.write("\t".join(campos) + "\n")
        for r in linhas:
            fh.write(f"{r['gene']}\t{r['n_taxons']}\t{r['treeness']:.5f}\t"
                     f"{r['ramos_internos']:.5f}\t{r['comprimento_total']:.5f}\n")

    v = [r["treeness"] for r in linhas]
    print(f"{len(linhas)} genes com arvore utilizavel (de {len(arvores)})")
    print(f"treeness: min {min(v):.3f}  mediana {v[len(v)//2]:.3f}  max {max(v):.3f}")

    if args.top:
        sel = linhas[:args.top]
        corte = sel[-1]["treeness"]
        soma = sum(r["comprimento_total"] for r in sel)
        print(f"\ntop {args.top}: treeness >= {corte:.3f}  "
              f"(comprimento medio de arvore {soma / len(sel):.3f})")
        if args.out_top:
            with open(args.out_top, "w") as fh:
                for r in sel:
                    fh.write(r["gene"] + "\n")
            print(f"-> {args.out_top}", file=sys.stderr)

    print(f"-> {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
