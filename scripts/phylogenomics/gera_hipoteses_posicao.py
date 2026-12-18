#!/usr/bin/env python3
"""Gera topologias alternativas movendo UM taxon, para teste AU.

Quando um no' nao resolve, a pergunta util deixa de ser "qual e' a posicao?" e
passa a ser "QUAIS posicoes eu consigo rejeitar?". O teste AU (approximately
unbiased) responde isso, mas precisa receber as topologias concorrentes prontas.

Escrever Newick de 24 taxons a mao erra - basta um parentese fora do lugar para
a hipotese testada nao ser a que se pretendia, e o erro passa silenciosamente
porque o IQ-TREE aceita a arvore e devolve um p-valor plausivel. Este script
poda o taxon da arvore de ML e o reenxerta em cada posicao candidata, garantindo
que as topologias difiram SO na posicao em questao.

Saida: um Newick por linha, SEM comprimento de ramo e SEM rotulo de suporte - o
IQ-TREE reestima os comprimentos para cada topologia, que e' o que o teste exige.
A primeira linha e' sempre a arvore de ML original.
"""
import argparse
import re
import sys

TOK = re.compile(r"\(|\)|,|;|:[^(),;]+|[^(),;:]+")


class No:
    __slots__ = ("filhos", "nome", "pai")

    def __init__(self, nome=None):
        self.filhos, self.nome, self.pai = [], nome, None

    def folhas(self):
        return [self] if not self.filhos else [f for c in self.filhos for f in c.folhas()]

    def newick(self):
        if not self.filhos:
            return self.nome
        return "(" + ",".join(c.newick() for c in self.filhos) + ")"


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
            continue
        else:
            if not cur.filhos:        # rotulo de folha
                cur.nome = t
            # rotulo interno (suporte) e' descartado de proposito
    return raiz


def podar(raiz, alvo):
    """Remove a folha 'alvo' e colapsa o no' interno que ficar com um filho so."""
    folha = next((f for f in raiz.folhas() if f.nome == alvo), None)
    if folha is None:
        sys.exit(f"ERRO: taxon '{alvo}' nao esta' na arvore")
    pai = folha.pai
    pai.filhos.remove(folha)
    if len(pai.filhos) == 1 and pai.pai is not None:
        unico = pai.filhos[0]
        idx = pai.pai.filhos.index(pai)
        pai.pai.filhos[idx] = unico
        unico.pai = pai.pai
    return raiz


def acha_clado(raiz, nomes):
    """Menor no' cujo conjunto de folhas seja EXATAMENTE 'nomes'."""
    alvo = set(nomes)
    def rec(n):
        s = {f.nome for f in n.folhas()}
        if s == alvo:
            return n
        for c in n.filhos:
            r = rec(c)
            if r is not None:
                return r
        return None
    return rec(raiz)


def enxerta(raiz, no_alvo, nome_taxon):
    """Insere 'nome_taxon' como irmao de 'no_alvo'."""
    pai = no_alvo.pai
    novo = No()
    folha = No(nome_taxon)
    idx = pai.filhos.index(no_alvo)
    pai.filhos[idx] = novo
    novo.pai = pai
    novo.filhos = [no_alvo, folha]
    no_alvo.pai = novo
    folha.pai = novo
    return raiz


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--treefile", required=True, help="arvore de ML")
    ap.add_argument("--taxon", required=True, help="taxon a reposicionar")
    ap.add_argument("--hipotese", action="append", required=True, metavar="ROTULO=T1+T2+...",
                    help="irmao proposto: rotulo, '=', e os taxons do clado-alvo "
                         "separados por '+'. Repetir para cada hipotese.")
    ap.add_argument("--out", required=True)
    ap.add_argument("--out-rotulos", required=True,
                    help="TSV com a ordem das arvores - o IQ-TREE so as numera")
    args = ap.parse_args()

    original = open(args.treefile).read().strip()
    todos = {f.nome for f in parse(original).folhas()}
    if args.taxon not in todos:
        sys.exit(f"ERRO: '{args.taxon}' nao esta' na arvore")

    arvores = [("ML", parse(original).newick())]

    for h in args.hipotese:
        if "=" not in h:
            sys.exit(f"ERRO: hipotese sem '=': {h}")
        rotulo, alvo_txt = h.split("=", 1)
        nomes = [n.strip() for n in alvo_txt.split("+") if n.strip()]
        faltam = [n for n in nomes if n not in todos]
        if faltam:
            sys.exit(f"ERRO: hipotese '{rotulo}' cita taxon inexistente: {faltam}")
        if args.taxon in nomes:
            sys.exit(f"ERRO: hipotese '{rotulo}' inclui o proprio {args.taxon}")

        t = podar(parse(original), args.taxon)
        alvo = acha_clado(t, nomes)
        if alvo is None:
            sys.exit(f"ERRO: hipotese '{rotulo}': {nomes} nao forma um clado na "
                     f"arvore podada - so da' para enxertar ao lado de um clado "
                     f"que exista")
        nw = enxerta(t, alvo, args.taxon).newick()
        if {f.nome for f in parse(nw).folhas()} != todos:
            sys.exit(f"ERRO interno: hipotese '{rotulo}' perdeu ou duplicou taxon")
        arvores.append((rotulo, nw))

    vistas, unicas = {}, []
    for rot, nw in arvores:
        chave = nw
        if chave in vistas:
            print(f"  [aviso] '{rot}' e' a mesma topologia de '{vistas[chave]}' - omitida",
                  file=sys.stderr)
            continue
        vistas[chave] = rot
        unicas.append((rot, nw))

    with open(args.out, "w") as fh:
        for _, nw in unicas:
            fh.write(nw + ";\n")
    with open(args.out_rotulos, "w") as fh:
        fh.write("ordem\trotulo\n")
        for i, (rot, _) in enumerate(unicas, 1):
            fh.write(f"{i}\t{rot}\n")

    print(f"{len(unicas)} topologias -> {args.out}")
    for i, (rot, _) in enumerate(unicas, 1):
        print(f"  {i}. {rot}")


if __name__ == "__main__":
    main()
