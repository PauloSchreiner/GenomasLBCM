#!/usr/bin/env python3
"""Identidade do marcador extraido de um genoma contra cada especie do painel.

Faz um alinhamento PAR A PAR (MAFFT) por referencia, em vez de um alinhamento
multiplo unico. Razao: a regiao extraida por homologia e' deliberadamente um
SUPERCONJUNTO do marcador - no rDNA os marcadores sao fisicamente contiguos e
registros do GenBank atravessam as fronteiras, logo nao existe corte limpo. Num
alinhamento multiplo essa disparidade de comprimento degrada o posicionamento;
par a par, o excedente vira apenas gap terminal e e' descartado.

Reporta DUAS identidades, porque elas divergem muito quando ha indel:

  pid_sem_gap : pareamentos identicos / colunas onde AMBAS tem base.
                Compativel com o que o BLAST chama de "% identity" e com os
                valores de D1/D2 ja registrados no projeto.
  pid_com_gap : pareamentos identicos / todas as colunas do trecho sobreposto,
                contando gap como diferenca. Mais severo e mais honesto quando
                o marcador tem indels - no ITS deste projeto a diferenca entre
                os dois chega a dez pontos percentuais.

Nenhum dos dois e' "o" numero: um indel de 80 nt no ITS e' informacao
taxonomica real, e esconde-lo no denominador seria enganoso. A tabela mostra os
dois lado a lado mais a contagem de gaps.
"""
import argparse
import csv
import os
import subprocess
import sys
import tempfile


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


def alinhar_par(a_nome, a_seq, b_nome, b_seq, mafft_args):
    with tempfile.TemporaryDirectory() as td:
        entrada = os.path.join(td, "par.fa")
        with open(entrada, "w") as fh:
            fh.write(f">A\n{a_seq}\n>B\n{b_seq}\n")
        res = subprocess.run(["mafft", *mafft_args, entrada],
                             capture_output=True, text=True)
        if res.returncode != 0:
            raise RuntimeError(f"mafft falhou em {b_nome}: {res.stderr[-400:]}")
    aln, atual = {}, None
    for linha in res.stdout.splitlines():
        if linha.startswith(">"):
            atual = linha[1:].strip()
            aln[atual] = []
        elif atual:
            aln[atual].append(linha.strip())
    return "".join(aln["A"]).upper(), "".join(aln["B"]).upper()


def comparar(q_aln, r_aln):
    """Metricas restritas ao trecho que a REFERENCIA cobre.

    Gap terminal da referencia e' falta de dado, nao divergencia: a referencia
    e' um amplicon e a query e' regiao genomica maior. Incluir essas colunas
    tornaria a identidade funcao do tamanho do recorte, nao da biologia.
    """
    idx = [i for i, c in enumerate(r_aln) if c != "-"]
    if not idx:
        return None
    ini, fim = idx[0], idx[-1]
    q, r = q_aln[ini:fim + 1], r_aln[ini:fim + 1]

    iguais = difere = gaps = 0
    for cq, cr in zip(q, r):
        if cq == "-" or cr == "-":
            gaps += 1
        elif cq == cr:
            iguais += 1
        else:
            difere += 1
    pares = iguais + difere
    colunas = pares + gaps
    return {
        "pid_sem_gap": 100.0 * iguais / pares if pares else 0.0,
        "pid_com_gap": 100.0 * iguais / colunas if colunas else 0.0,
        "pares": pares, "iguais": iguais, "difere": difere, "gaps": gaps,
        "colunas": colunas,
        "cob_ref": 100.0 * pares / sum(1 for c in r_aln if c != "-"),
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--query", required=True, help="FASTA com UMA sequencia")
    ap.add_argument("--painel", required=True)
    ap.add_argument("--marcador", required=True)
    ap.add_argument("--out", required=True, help="TSV de saida")
    ap.add_argument("--mafft-args", default="--auto --quiet")
    args = ap.parse_args()

    qs = ler_fasta(args.query)
    if len(qs) != 1:
        sys.exit(f"ERRO: {args.query} tem {len(qs)} sequencias; esperada 1")
    q_nome, q_seq = next(iter(qs.items()))
    painel = ler_fasta(args.painel)
    mafft_args = args.mafft_args.split()

    linhas = []
    for i, (r_nome, r_seq) in enumerate(sorted(painel.items()), 1):
        q_aln, r_aln = alinhar_par(q_nome, q_seq, r_nome, r_seq, mafft_args)
        m = comparar(q_aln, r_aln)
        if m is None:
            continue
        especie, acesso, classe = (r_nome.split("__") + ["", ""])[:3]
        linhas.append({
            "marcador": args.marcador,
            "especie": especie.replace("_", " "),
            "acesso": acesso,
            "tipo": "sim" if classe == "T" else "nao",
            "pid_sem_gap": f"{m['pid_sem_gap']:.2f}",
            "pid_com_gap": f"{m['pid_com_gap']:.2f}",
            "pares": m["pares"], "difere": m["difere"], "gaps": m["gaps"],
            "ref_nt": len(r_seq),
            "cob_ref": f"{m['cob_ref']:.1f}",
        })
        print(f"\r  {args.marcador}: {i}/{len(painel)}", end="", file=sys.stderr)
    print("", file=sys.stderr)

    linhas.sort(key=lambda l: -float(l["pid_sem_gap"]))
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(linhas[0]))
        w.writeheader()
        w.writerows(linhas)
    print(f"{len(linhas)} comparacoes -> {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
