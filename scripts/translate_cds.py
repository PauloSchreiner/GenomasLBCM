#!/usr/bin/env python3
"""Traduz CDS para proteina usando a tabela de codigo genetico da amostra.

POR QUE EXISTE: o funannotate 1.8.9 nao tem opcao de tabela de traducao, e
assume o codigo padrao. Isolados do clado CUG-Ser1 (Cephaloascaceae,
Debaryomycetaceae, Metschnikowiaceae) usam a tabela 12 do NCBI, onde CUG
codifica SERINA e nao leucina. Anotar com o codigo padrao produz leucina em
toda posicao conservada de serina - erro sistematico em todo o proteoma, que
contamina eggNOG, InterProScan, dbCAN e filogenomica de proteina.

Por que basta re-traduzir, sem repredizer: CUG e' codon de SENTIDO nos dois
codigos, logo nao cria nem remove stop e a estrutura dos genes (limites de
exon/intron, inicio, fim) nao e' afetada. So a traducao muda.

Uso:
    python3 scripts/translate_cds.py --cds in.fa --out prot.fa --table 12
"""

import argparse
from pathlib import Path

# Tabela 1 (padrao). Tabela 12 difere SO em CUG: Leu -> Ser.
BASES = "TCAG"
AA_TABELA1 = (
    "FFLLSSSSYY**CC*W"   # TT**, TC**, TA**, TG**
    "LLLLPPPPHHQQRRRR"   # CT**, CC**, CA**, CG**
    "IIIMTTTTNNKKSSRR"   # AT**, AC**, AA**, AG**
    "VVVVAAAADDEEGGGG"   # GT**, GC**, GA**, GG**
)

def construir(tabela):
    codons = [a+b+c for a in BASES for b in BASES for c in BASES]
    cod = dict(zip(codons, AA_TABELA1))
    if tabela == 12:
        cod["CTG"] = "S"          # CUG = serina
    elif tabela != 1:
        raise SystemExit(
            f"[ERRO] tabela {tabela} nao implementada. Este script cobre as "
            f"tabelas 1 (padrao) e 12 (Alternative Yeast Nuclear), que sao as "
            f"relevantes para levedura. Adicionar outra exige revisar as "
            f"diferencas de codon explicitamente."
        )
    return cod


def ler_fasta(path):
    cur, buf = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None:
                    yield cur, "".join(buf)
                cur = line[1:].rstrip("\n")
                buf = []
            else:
                buf.append(line.strip())
    if cur is not None:
        yield cur, "".join(buf)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cds", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--table", type=int, required=True)
    ap.add_argument("--report")
    args = ap.parse_args()

    cod = construir(args.table)
    n = n_parcial = n_stop_interno = 0
    difere = 0   # proteinas que mudam vs tabela 1
    cod1 = construir(1)

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w") as out:
        for hdr, seq in ler_fasta(args.cds):
            seq = seq.upper().replace("U", "T")
            if len(seq) % 3:
                n_parcial += 1
                seq = seq[: len(seq) // 3 * 3]
            prot, prot1 = [], []
            for i in range(0, len(seq), 3):
                c = seq[i:i+3]
                prot.append(cod.get(c, "X"))
                prot1.append(cod1.get(c, "X"))
            p = "".join(prot)
            if "".join(prot1) != p:
                difere += 1
            # stop terminal e' normal; conta so os internos
            corpo = p[:-1] if p.endswith("*") else p
            if "*" in corpo:
                n_stop_interno += 1
            p = p.rstrip("*")
            out.write(f">{hdr}\n")
            for j in range(0, len(p), 60):
                out.write(p[j:j+60] + "\n")
            n += 1

    linhas = [
        f"TRADUCAO DE CDS - tabela {args.table}",
        "=" * 46,
        f"CDS traduzidos            : {n}",
        f"CDS com tamanho nao-multiplo de 3 : {n_parcial}",
        f"Proteinas com stop interno: {n_stop_interno}",
        f"Proteinas que DIFEREM da tabela 1: {difere}"
        + (f"  ({100*difere/n:.1f}%)" if n else ""),
    ]
    if args.table == 12:
        linhas += [
            "",
            "Tabela 12 (Alternative Yeast Nuclear): CUG = Ser, nao Leu.",
            "A diferenca acima e' o numero de proteinas com ao menos um CUG -",
            "cada uma teria serina trocada por leucina sob o codigo padrao.",
        ]
    texto = "\n".join(linhas) + "\n" + "=" * 46 + "\n"
    if args.report:
        Path(args.report).parent.mkdir(parents=True, exist_ok=True)
        Path(args.report).write_text(texto)
    print(texto)


if __name__ == "__main__":
    main()
