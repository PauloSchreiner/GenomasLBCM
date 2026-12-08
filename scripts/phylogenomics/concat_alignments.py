#!/usr/bin/env python3
"""Concatena um diretorio de alinhamentos numa supermatriz + arquivo de particoes.

Existe para desacoplar a CONCATENACAO da decisao de PARTICIONAR. O IQ-TREE
aceita um diretorio em `-p` e faz as duas coisas de uma vez, mas aí nao da'
para concatenar sem particionar - e particionar tem um custo que, em painel
grande, derruba a analise.

Medido neste projeto, 17 taxons e 2.295 genes: `-p` com uma particao por gene
gastou ~6 h de CPU e **estourou 24 GB de RAM**, morto pelo OOM killer na ultima
etapa (criacao dos valores de bootstrap), depois de ja ter concluido a busca de
ML e o SH-aLRT. A mesma matriz sem particionar rodou em minutos com 2 cores e
devolveu **topologia identica** com 13 dos 14 nos em 100/100.

Taxon ausente num gene entra como gap, nao e' removido: exigir presenca em
todos reduziria a matriz a intersecao. O filtro de ocupacao e' do passo
anterior (`min_taxa_per_gene`), que e' onde ele pertence.
"""
import argparse
import os
import sys


def ler_fasta(caminho):
    seqs, nome, buf = {}, None, []
    for linha in open(caminho):
        if linha.startswith(">"):
            if nome is not None:
                seqs[nome] = "".join(buf)
            nome, buf = linha[1:].split()[0], []
        else:
            buf.append(linha.strip())
    if nome is not None:
        seqs[nome] = "".join(buf)
    return seqs


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--aln-dir", required=True)
    ap.add_argument("--out-fasta", required=True)
    ap.add_argument("--out-particoes", required=True)
    ap.add_argument("--tipo", default="AA", choices=["AA", "DNA"],
                    help="tipo de dado para o arquivo de particoes (default: AA)")
    args = ap.parse_args()

    arqs = sorted(os.path.join(args.aln_dir, f)
                  for f in os.listdir(args.aln_dir)
                  if not f.startswith("."))
    arqs = [a for a in arqs if os.path.isfile(a)]
    if not arqs:
        sys.exit(f"ERRO: nenhum alinhamento em {args.aln_dir}")

    # 1a passada: descobrir todos os taxons e a largura de cada gene
    larguras, taxa = [], set()
    for a in arqs:
        s = ler_fasta(a)
        if not s:
            sys.exit(f"ERRO: {a} esta vazio")
        ls = {len(x) for x in s.values()}
        if len(ls) != 1:
            sys.exit(f"ERRO: {a} nao esta alinhado (larguras {sorted(ls)[:4]})")
        larguras.append((a, ls.pop(), set(s)))
        taxa |= set(s)
    taxa = sorted(taxa)

    # 2a passada: escreve taxon por taxon, sem manter tudo em memoria de uma vez
    total = sum(w for _, w, _ in larguras)
    with open(args.out_fasta, "w") as fh:
        for t in taxa:
            fh.write(f">{t}\n")
            partes = []
            for a, w, presentes in larguras:
                if t in presentes:
                    partes.append(ler_fasta(a)[t])
                else:
                    partes.append("-" * w)
            s = "".join(partes)
            assert len(s) == total, f"{t}: {len(s)} != {total}"
            for i in range(0, len(s), 100):
                fh.write(s[i:i + 100] + "\n")

    with open(args.out_particoes, "w") as fh:
        pos = 1
        for a, w, _ in larguras:
            nome = os.path.splitext(os.path.basename(a))[0]
            fh.write(f"{args.tipo}, {nome} = {pos}-{pos + w - 1}\n")
            pos += w

    ocup = sum(len(p) for _, _, p in larguras) / (len(taxa) * len(larguras))
    print(f"{len(taxa)} taxons x {total} colunas de {len(arqs)} genes "
          f"(ocupacao media {100*ocup:.1f}%)", file=sys.stderr)


if __name__ == "__main__":
    main()
