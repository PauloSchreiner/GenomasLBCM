#!/usr/bin/env python3
"""Confere que a montagem contem a D1/D2 obtida por Sanger para a amostra.

POR QUE ISSO EXISTE: e' a verificacao de identidade de amostra. Uma troca de
tubo entre a PCR do marcador e o envio para sequenciamento e' erro classico de
bancada, nao da nenhuma mensagem de erro, e invalida tudo o que vem depois -
inclusive a atribuicao taxonomica, que foi feita sobre o Sanger e nao sobre o
genoma. Se a D1/D2 do Sanger esta dentro da montagem, as duas vem do mesmo
organismo; se nao esta, ha algo errado que precisa ser resolvido ANTES de
qualquer analise.

Estrategia: busca exata nas duas fitas (rapida). Se nao houver casamento
exato, usa semeadura por k-mer para localizar candidatos e so entao compara
janela por janela - evita varrer 13 Mb x 550 nt em Python puro.
"""

import argparse
import sys
from pathlib import Path

COMP = str.maketrans("ACGTNacgtnRYKMSWBDHVrykmswbdhv",
                     "TGCANtgcanYRMKSWVHDByrmkswvhdb")


def revcomp(s):
    return s.translate(COMP)[::-1]


def read_fasta(path):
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


def melhor_janela(query, genoma, k=31):
    """Localiza por k-mer e devolve (identidade, posicao, n_mismatches)."""
    seeds = {}
    for i in range(0, len(query) - k + 1, max(1, k // 2)):
        seeds.setdefault(query[i:i + k], []).append(i)
    candidatos = set()
    for i in range(len(genoma) - k + 1):
        km = genoma[i:i + k]
        if km in seeds:
            for off in seeds[km]:
                ini = i - off
                if 0 <= ini <= len(genoma) - len(query):
                    candidatos.add(ini)
    melhor = (0.0, -1, len(query))
    for ini in candidatos:
        janela = genoma[ini:ini + len(query)]
        mm = sum(1 for a, b in zip(query, janela) if a != b)
        ident = 100.0 * (len(query) - mm) / len(query)
        if ident > melhor[0]:
            melhor = (ident, ini, mm)
    return melhor


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--assembly", required=True)
    ap.add_argument("--sanger", required=True, help="FASTA com as D1/D2 Sanger")
    ap.add_argument("--sample", required=True)
    ap.add_argument("--report", required=True)
    ap.add_argument("--min-identity", type=float, default=99.0,
                    help="identidade minima aceita (default: 99)")
    args = ap.parse_args()

    sangers = read_fasta(args.sanger)
    if args.sample not in sangers:
        linhas = [f"IDENTIDADE DE AMOSTRA - {args.sample}", "=" * 50, "",
                  f"SEM VERIFICACAO: '{args.sample}' nao consta em {args.sanger}.",
                  "",
                  "Isto nao e' falha: so significa que nao ha D1/D2 Sanger",
                  "cadastrada para esta amostra. Adicione-a ao FASTA para",
                  "habilitar a checagem de troca de amostra."]
        Path(args.report).write_text("\n".join(linhas) + "\n")
        print("\n".join(linhas))
        return

    q = sangers[args.sample]
    contigs = read_fasta(args.assembly)

    linhas = [f"IDENTIDADE DE AMOSTRA - {args.sample}", "=" * 50, "",
              f"D1/D2 Sanger : {len(q)} nt",
              f"Montagem     : {len(contigs)} contigs, "
              f"{sum(len(v) for v in contigs.values())} nt", ""]

    # 1) busca exata, nas duas fitas
    for nome, alvo in (("+", q), ("-", revcomp(q))):
        for cid, seq in contigs.items():
            pos = seq.find(alvo)
            if pos >= 0:
                linhas += [
                    "RESULTADO: CASAMENTO EXATO (100,00%)", "",
                    f"  contig : {cid}",
                    f"  posicao: {pos + 1}-{pos + len(alvo)} (fita {nome})", "",
                    "A montagem e a D1/D2 Sanger vem do mesmo organismo.",
                    "A atribuicao taxonomica feita sobre o Sanger se aplica",
                    "diretamente a este genoma.", "=" * 50]
                Path(args.report).write_text("\n".join(linhas) + "\n")
                print("\n".join(linhas))
                return

    # 2) sem casamento exato: localiza o melhor e quantifica
    melhor = (0.0, -1, len(q), None, "+")
    for cid, seq in contigs.items():
        for fita, alvo in (("+", q), ("-", revcomp(q))):
            ident, pos, mm = melhor_janela(alvo, seq)
            if ident > melhor[0]:
                melhor = (ident, pos, mm, cid, fita)
    ident, pos, mm, cid, fita = melhor

    if ident >= args.min_identity:
        linhas += [f"RESULTADO: COMPATIVEL ({ident:.2f}%)", "",
                   f"  contig       : {cid}",
                   f"  posicao      : {pos + 1} (fita {fita})",
                   f"  divergencias : {mm} de {len(q)} nt", "",
                   "Identidade acima do limiar: mesma amostra. As poucas",
                   "divergencias sao esperadas - leitura de cromatograma Sanger",
                   "nas extremidades e erro residual de montagem.", "=" * 50]
        Path(args.report).write_text("\n".join(linhas) + "\n")
        print("\n".join(linhas))
        return

    linhas += [f"RESULTADO: *** FALHA *** ({ident:.2f}%, minimo {args.min_identity}%)", "",
               f"  melhor contig: {cid or 'nenhum'}",
               f"  divergencias : {mm} de {len(q)} nt", "",
               "A D1/D2 Sanger NAO corresponde a esta montagem.",
               "Causas possiveis, em ordem de probabilidade:",
               "  1. troca de amostra entre a PCR do marcador e o envio",
               "  2. FASTQ atribuido ao isolado errado",
               "  3. cultura contaminada ou mista",
               "  4. a regiao do rDNA nao montou (verifique o relatorio de",
               "     barcodes antes de concluir troca de amostra)",
               "",
               "NAO prossiga com a analise taxonomica desta amostra.", "=" * 50]
    Path(args.report).write_text("\n".join(linhas) + "\n")
    print("\n".join(linhas), file=sys.stderr)
    raise SystemExit(1)


if __name__ == "__main__":
    main()
