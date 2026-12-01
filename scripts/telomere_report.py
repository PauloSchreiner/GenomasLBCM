#!/usr/bin/env python3
"""Relata quais contigs tem repeticao telomerica nas EXTREMIDADES.

A pergunta que interessa num genoma bem montado nao e' "quanto telomero existe"
e sim "quais contigs sao cromossomos completos, de telomero a telomero". Para
isso basta contar o motivo nas regioes terminais de cada contig, nas duas
orientacoes - mais direto que interpretar a saida em janelas do tidk.

Entrada: montagem + motivo telomerico (descoberto por 'tidk explore').
"""

import argparse
from pathlib import Path

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s):
    return s.translate(COMP)[::-1]


def ler_fasta(path):
    seqs, cur, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None:
                    seqs[cur] = "".join(buf).upper()
                cur = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
    if cur is not None:
        seqs[cur] = "".join(buf).upper()
    return seqs


def contar(trecho, motivo):
    """Ocorrencias do motivo nas duas orientacoes, sem sobreposicao."""
    rc = revcomp(motivo)
    n = 0
    for m in {motivo, rc}:
        i = trecho.find(m)
        while i != -1:
            n += 1
            i = trecho.find(m, i + len(m))
    return n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--assembly", required=True)
    ap.add_argument("--motif", required=True,
                    help="motivo telomerico, ex. TTAGGG")
    ap.add_argument("--window", type=int, default=1000,
                    help="nt de cada extremidade a inspecionar (default: 1000)")
    ap.add_argument("--min-copies", type=int, default=3,
                    help="copias minimas para considerar telomero (default: 3)")
    ap.add_argument("--report", required=True)
    args = ap.parse_args()

    seqs = ler_fasta(args.assembly)
    W, MIN = args.window, args.min_copies

    linhas = [
        "TELOMEROS", "=" * 62, "",
        f"Motivo        : {args.motif} (e reverso-complemento)",
        f"Janela        : {W} nt de cada extremidade",
        f"Corte         : >= {MIN} copias", "",
    ]

    t2t, uma_ponta, nenhuma = [], [], 0
    detalhe = []
    for cid, seq in sorted(seqs.items(), key=lambda x: -len(x[1])):
        if len(seq) < 2 * W:
            nenhuma += 1
            continue
        ini = contar(seq[:W], args.motif)
        fim = contar(seq[-W:], args.motif)
        pontas = (1 if ini >= MIN else 0) + (1 if fim >= MIN else 0)
        if pontas == 2:
            t2t.append((cid, len(seq), ini, fim))
        elif pontas == 1:
            uma_ponta.append((cid, len(seq), ini, fim))
        else:
            nenhuma += 1
        if pontas:
            detalhe.append((cid, len(seq), ini, fim, pontas))

    tot = len(seqs)
    linhas += [
        f"Contigs totais             : {tot}",
        f"Telomero nas DUAS pontas   : {len(t2t)}   <- cromossomos completos",
        f"Telomero em UMA ponta      : {len(uma_ponta)}",
        f"Sem telomero detectavel    : {nenhuma}",
        "",
    ]
    if detalhe:
        linhas += ["Detalhe (contigs com telomero):", "",
                   f"  {'contig':<42} {'tamanho':>10} {'5p':>5} {'3p':>5}  status"]
        for cid, L, a, b, p in detalhe:
            st = "COMPLETO" if p == 2 else "uma ponta"
            linhas.append(f"  {cid[:42]:<42} {L:>10} {a:>5} {b:>5}  {st}")
    linhas += ["", "NOTA: ausencia de telomero nao prova contig incompleto - a",
               "repeticao telomerica e' dificil de montar com leitura curta e",
               "frequentemente colapsa. A presenca, sim, e' informativa.",
               "=" * 62]
    Path(args.report).parent.mkdir(parents=True, exist_ok=True)
    Path(args.report).write_text("\n".join(linhas) + "\n")
    print("\n".join(linhas))


if __name__ == "__main__":
    main()
