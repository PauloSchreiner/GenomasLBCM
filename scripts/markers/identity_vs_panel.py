#!/usr/bin/env python3
"""Identidade do marcador extraido de um genoma contra cada especie do painel.

Faz um alinhamento PAR A PAR SEMI-GLOBAL por referencia (EMBOSS `needle`, com
pontas livres), em vez de um alinhamento multiplo unico. Razao: a regiao
extraida por homologia e' deliberadamente um SUPERCONJUNTO do marcador - no
rDNA os marcadores sao fisicamente contiguos e registros do GenBank atravessam
as fronteiras, logo nao existe corte limpo.

Por que SEMI-GLOBAL e nao o MAFFT: a referencia e' um amplicon curto dentro de
uma regiao genomica longa (906 nt dentro de 4.271 nt, no caso do LSU). O MAFFT,
sendo global e heuristico, espalhou residuos isolados da referencia ao longo da
query e o trecho sobreposto passou de 906 para 3.004 colunas - a identidade com
gap caiu a 30% onde o valor real e' 99,45%. O `needle` com pontas livres nao
penaliza o excedente nas extremidades, e as penalidades de gap internas tornam
a fragmentacao desvantajosa. O guarda `span_suspeito` detecta a recaida.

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

A coluna ``cobertura_ok`` compara a cobertura obtida da referencia com a
MAXIMA POSSIVEL dadas as duas extensoes (uma referencia de 1.323 nt nao pode
ser coberta mais de 52% por um ITS de 683 nt). Ela NAO e' um veredito de
validade, e sim um aviso de que a comparacao usou menos da referencia do que
poderia. As duas causas se distinguem pelo padrao:

  * **deficit em TODAS as referencias de um marcador** -> o marcador esta
    incompleto no genoma. Foi o caso do TEF1 aqui: ele cai na borda do
    contig NODE_19 e perde ~340 nt, logo so as referencias curtas sao
    cobertas integralmente.
  * **deficit em referencias ISOLADAS** -> aquele acesso nao e' do marcador
    do painel. Acontece porque registros de rDNA citam varios marcadores no
    titulo ('18S parcial; ITS1 e 5.8S completos; ITS2 parcial') e a busca por
    titulo os coloca em mais de um painel.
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


def alinhar_needle(q_seq, r_seq, gapopen, gapextend):
    """EMBOSS needle com pontas livres (-endweight N, o padrao)."""
    with tempfile.TemporaryDirectory() as td:
        a = os.path.join(td, "a.fa")
        b = os.path.join(td, "b.fa")
        out = os.path.join(td, "aln.fa")
        open(a, "w").write(f">A\n{q_seq}\n")
        open(b, "w").write(f">B\n{r_seq}\n")
        res = subprocess.run(
            ["needle", "-asequence", a, "-bsequence", b,
             "-gapopen", str(gapopen), "-gapextend", str(gapextend),
             "-endweight", "N", "-aformat3", "fasta",
             "-outfile", out, "-auto"],
            capture_output=True, text=True)
        if res.returncode != 0 or not os.path.exists(out):
            raise RuntimeError(f"needle falhou: {res.stderr[-400:]}")
        aln = ler_fasta(out)
    chaves = list(aln)
    return aln[chaves[0]].upper(), aln[chaves[1]].upper()


def alinhar_mafft(q_seq, r_seq, mafft_args):
    """Alternativa global. Mantida so para reproduzir a comparacao antiga."""
    with tempfile.TemporaryDirectory() as td:
        entrada = os.path.join(td, "par.fa")
        open(entrada, "w").write(f">A\n{q_seq}\n>B\n{r_seq}\n")
        res = subprocess.run(["mafft", *mafft_args, entrada],
                             capture_output=True, text=True)
        if res.returncode != 0:
            raise RuntimeError(f"mafft falhou: {res.stderr[-400:]}")
    aln, atual = {}, None
    for linha in res.stdout.splitlines():
        if linha.startswith(">"):
            atual = linha[1:].strip()
            aln[atual] = []
        elif atual:
            aln[atual].append(linha.strip())
    return "".join(aln["A"]).upper(), "".join(aln["B"]).upper()


def comparar(q_aln, r_aln, ref_nt):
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
        # Guarda contra fragmentacao da referencia ao longo da query. Um span
        # muito maior que a propria referencia significa residuos isolados
        # colocados longe do bloco principal; nesse caso pid_com_gap nao
        # descreve nada. Foi assim que o backend MAFFT deu 30% onde o valor
        # real e' 99,45%.
        "span_suspeito": "sim" if colunas > 1.5 * ref_nt else "nao",
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--query", required=True, help="FASTA com UMA sequencia")
    ap.add_argument("--painel", required=True)
    ap.add_argument("--marcador", required=True)
    ap.add_argument("--out", required=True, help="TSV de saida")
    ap.add_argument("--aligner", choices=["needle", "mafft"], default="needle")
    ap.add_argument("--min-cob-relativa", type=float, default=80.0,
                    help="cobertura relativa minima da referencia, em %% do que "
                         "o tamanho das sequencias permite (default: 80)")
    ap.add_argument("--gapopen", type=float, default=10.0)
    ap.add_argument("--gapextend", type=float, default=0.5)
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
        if args.aligner == "needle":
            q_aln, r_aln = alinhar_needle(q_seq, r_seq, args.gapopen, args.gapextend)
        else:
            q_aln, r_aln = alinhar_mafft(q_seq, r_seq, mafft_args)
        m = comparar(q_aln, r_aln, len(r_seq))
        if m is None:
            continue
        # A referencia nunca pode ser coberta alem do que o tamanho da query
        # permite: uma referencia de 1.323 nt contra um ITS de 683 nt chega no
        # maximo a 52%. Comparar cob_ref com um limiar fixo trataria esse caso
        # como erro, quando e' so aritmetica. O que interessa e' a cobertura
        # RELATIVA ao maximo possivel.
        cob_max = 100.0 * min(1.0, len(q_seq) / len(r_seq))
        cob_rel = 100.0 * m["cob_ref"] / cob_max if cob_max else 0.0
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
            "span_suspeito": m["span_suspeito"],
            "cob_max": f"{cob_max:.1f}",
            "cob_relativa": f"{cob_rel:.1f}",
            "cobertura_ok": "sim" if cob_rel >= args.min_cob_relativa else "nao",
        })
        print(f"\r  {args.marcador}: {i}/{len(painel)}", end="", file=sys.stderr)
    print("", file=sys.stderr)

    # Linhas com cobertura parcial vao para o fim, NUNCA sao removidas:
    # cobertura baixa e' informacao, e sumir com ela daria a impressao de que
    # a especie nao foi testada.
    linhas.sort(key=lambda l: (l["cobertura_ok"] != "sim", -float(l["pid_sem_gap"])))
    n_parcial = sum(1 for l in linhas if l["cobertura_ok"] != "sim")
    if n_parcial:
        print(f"  {n_parcial} de {len(linhas)} com cobertura relativa < "
              f"{args.min_cob_relativa}% -> cobertura_ok=nao", file=sys.stderr)
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(linhas[0]))
        w.writeheader()
        w.writerows(linhas)
    print(f"{len(linhas)} comparacoes -> {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
