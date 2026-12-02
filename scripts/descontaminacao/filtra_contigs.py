#!/usr/bin/env python3
"""Extrai de um FASTA os contigs listados, preservando a ordem original.

Separado do classificador de proposito: a decisao de o que remover e' revisavel
e auditavel num TSV antes de qualquer arquivo ser escrito. Classificar e
filtrar no mesmo passo esconderia a decisao.

Escreve TAMBEM o arquivo com os contigs removidos. Descontaminacao que joga
dado fora sem deixar o que foi jogado nao e' auditavel - e a submissao ao NCBI
pede justamente a conferencia do que foi retirado.
"""
import argparse
import sys


def ler_fasta(caminho):
    nome, buf = None, []
    for linha in open(caminho):
        if linha.startswith(">"):
            if nome is not None:
                yield nome, buf
            nome, buf = linha.rstrip("\n"), []
        else:
            buf.append(linha.rstrip("\n"))
    if nome is not None:
        yield nome, buf


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--manter", required=True, help="IDs a manter, um por linha")
    ap.add_argument("--out", required=True)
    ap.add_argument("--out-removidos")
    ap.add_argument("--min-len", type=int, default=0,
                    help="descarta tambem contigs menores que isso (default: 0)")
    args = ap.parse_args()

    manter = {l.strip() for l in open(args.manter) if l.strip()}
    vistos, n_mant, n_rem, b_mant, b_rem, curtos = set(), 0, 0, 0, 0, 0
    fh_rem = open(args.out_removidos, "w") if args.out_removidos else None
    with open(args.out, "w") as fh:
        for cab, seq in ler_fasta(args.fasta):
            cid = cab[1:].split()[0]
            vistos.add(cid)
            n = sum(len(s) for s in seq)
            if cid in manter and n >= args.min_len:
                fh.write(cab + "\n" + "\n".join(seq) + "\n")
                n_mant += 1
                b_mant += n
            else:
                if cid in manter:
                    curtos += 1
                n_rem += 1
                b_rem += n
                if fh_rem:
                    fh_rem.write(cab + "\n" + "\n".join(seq) + "\n")
    if fh_rem:
        fh_rem.close()

    # Guarda contra lista e FASTA de corridas diferentes. Sem isso, um ID que
    # nao existe no FASTA passa em silencio e a montagem sai incompleta.
    orfaos = manter - vistos
    if orfaos:
        print(f"ERRO: {len(orfaos)} IDs da lista nao existem no FASTA "
              f"(ex. {sorted(orfaos)[:3]}). Lista e montagem sao da mesma corrida?",
              file=sys.stderr)
        sys.exit(1)

    print(f"mantidos : {n_mant:6d} contigs  {b_mant:12,d} nt")
    print(f"removidos: {n_rem:6d} contigs  {b_rem:12,d} nt"
          + (f"  (dos quais {curtos} por < {args.min_len} nt)" if curtos else ""))
    if n_mant == 0:
        sys.exit("ERRO: nenhum contig mantido.")


if __name__ == "__main__":
    main()
