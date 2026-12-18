#!/usr/bin/env python3
"""Identidade media de aminoacidos entre taxons, sobre os ortologos da supermatriz.

POR QUE, E POR QUE ASSIM
------------------------
A pergunta "SF104 e' genero novo?" vinha sendo respondida so pela filogenia, e a
filogenia travou: o no' que define o grupo-irmao tem gCF de 20,6%. Esta analise
ataca a mesma pergunta por um eixo que NAO depende de resolver aquele no' - a
divergencia global entre proteomas.

A tentacao seria pegar um limiar de fronteira de genero da literatura e comparar.
Isso estaria ERRADO aqui: os limiares publicados sao calculados sobre proteoma
inteiro por melhor-acerto-reciproco, e nos usamos os ortologos BUSCO de copia
unica - genes conservados por construcao, que dao identidade sistematicamente
mais alta. Importar o numero compararia coisas medidas de formas diferentes.

Em vez disso, CALIBRA-SE POR DENTRO: o painel ja contem generos com varias
especies (Isabelozyma com 3, Hyphopichia com 3, Priceomyces com 2). A distancia
dentro desses generos, medida exatamente do mesmo jeito e sobre os mesmos genes,
e' a referencia de "o que e' congenere neste painel". A distancia entre eles e' a
referencia de "o que e' genero diferente". SF104 cai em algum lugar nessa regua.

DEFINICAO
---------
Para cada par de taxons: percorre todos os alinhamentos aparados em que AMBOS
aparecem e conta posicoes em que os dois tem residuo (nenhum gap). Identidade =
identicas / comparadas. E' uma media ponderada por comprimento sobre o conjunto
de genes, nao a media das identidades por gene - ortologo curto nao pesa igual a
um longo.

Colunas em que um dos dois tem gap sao EXCLUIDAS, nao contadas como diferenca:
gap e' ausencia de informacao (insercao, delecao, ou extremidade nao alinhada) e
trata-lo como divergencia misturaria indel com substituicao.
"""
import argparse
import os
import re
import sys
from itertools import combinations

import numpy as np

GAP = ord("-")
RE_PAPEL = re.compile(r"^(SAMPLE|REF|OUTGROUP)_")


def le_fasta(caminho):
    seqs, nome, buf = {}, None, []
    with open(caminho) as fh:
        for linha in fh:
            linha = linha.rstrip("\n")
            if linha.startswith(">"):
                if nome is not None:
                    seqs[nome] = "".join(buf)
                nome, buf = linha[1:].split()[0], []
            else:
                buf.append(linha)
    if nome is not None:
        seqs[nome] = "".join(buf)
    return seqs


def genero(rotulo):
    """REF_Isabelozyma_gotoi -> 'Isabelozyma'. SAMPLE_* -> None (e' a incognita)."""
    if rotulo.startswith("SAMPLE_"):
        return None
    nome = RE_PAPEL.sub("", rotulo)
    return nome.split("_")[0] or None


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--aln-dir", required=True, help="diretorio dos alinhamentos aparados")
    ap.add_argument("--ext", default=".faa")
    ap.add_argument("--out-matriz", required=True)
    ap.add_argument("--out-pares", required=True)
    ap.add_argument("--amostra", required=True, help="rotulo do taxon incognita")
    ap.add_argument("--min-colunas", type=int, default=10000,
                    help="par com menos colunas comparadas que isto e' omitido")
    args = ap.parse_args()

    arquivos = sorted(f for f in os.listdir(args.aln_dir) if f.endswith(args.ext))
    if not arquivos:
        sys.exit(f"ERRO: nenhum {args.ext} em {args.aln_dir}")

    iguais, comparadas = {}, {}
    taxons = set()

    for i, nome_arq in enumerate(arquivos, 1):
        seqs = le_fasta(os.path.join(args.aln_dir, nome_arq))
        if len(seqs) < 2:
            continue
        taxons.update(seqs)
        arr = {t: np.frombuffer(s.encode(), dtype=np.uint8) for t, s in seqs.items()}
        comp = {t: (a != GAP) for t, a in arr.items()}
        for a, b in combinations(sorted(arr), 2):
            if arr[a].shape != arr[b].shape:
                sys.exit(f"ERRO: {nome_arq} nao esta' alinhado ({a} vs {b})")
            amb = comp[a] & comp[b]
            n = int(amb.sum())
            if not n:
                continue
            eq = int((arr[a][amb] == arr[b][amb]).sum())
            chave = (a, b)
            comparadas[chave] = comparadas.get(chave, 0) + n
            iguais[chave] = iguais.get(chave, 0) + eq
        if i % 400 == 0:
            print(f"  {i}/{len(arquivos)} alinhamentos", file=sys.stderr)

    taxons = sorted(taxons)

    # --- matriz -------------------------------------------------------------
    with open(args.out_matriz, "w") as fh:
        fh.write("taxon\t" + "\t".join(taxons) + "\n")
        for a in taxons:
            celulas = []
            for b in taxons:
                if a == b:
                    celulas.append("100.00")
                    continue
                k = (a, b) if (a, b) in comparadas else (b, a)
                n = comparadas.get(k, 0)
                celulas.append(f"{100.0 * iguais[k] / n:.2f}" if n else "NA")
            fh.write(a + "\t" + "\t".join(celulas) + "\n")

    # --- pares classificados ------------------------------------------------
    linhas = []
    for (a, b), n in comparadas.items():
        if n < args.min_colunas:
            continue
        ga, gb = genero(a), genero(b)
        if args.amostra in (a, b):
            classe = "amostra_vs_referencia"
        elif ga and gb and ga == gb:
            classe = "mesmo_genero"
        else:
            classe = "generos_diferentes"
        linhas.append({
            "taxon_a": a, "taxon_b": b,
            "genero_a": ga or "-", "genero_b": gb or "-",
            "classe": classe,
            "identidade": 100.0 * iguais[(a, b)] / n,
            "colunas": n,
        })
    linhas.sort(key=lambda r: -r["identidade"])

    with open(args.out_pares, "w") as fh:
        fh.write("taxon_a\ttaxon_b\tgenero_a\tgenero_b\tclasse\tidentidade\tcolunas\n")
        for r in linhas:
            fh.write(f"{r['taxon_a']}\t{r['taxon_b']}\t{r['genero_a']}\t{r['genero_b']}\t"
                     f"{r['classe']}\t{r['identidade']:.2f}\t{r['colunas']}\n")

    # --- a regua ------------------------------------------------------------
    def faixa(classe):
        v = [r["identidade"] for r in linhas if r["classe"] == classe]
        return (min(v), max(v), sum(v) / len(v), len(v)) if v else None

    print(f"\n{len(arquivos)} alinhamentos, {len(taxons)} taxons, {len(linhas)} pares\n")
    print(f"{'classe':<24} {'n':>4} {'min':>7} {'media':>7} {'max':>7}")
    print("-" * 56)
    for c in ("mesmo_genero", "generos_diferentes"):
        f = faixa(c)
        if f:
            print(f"{c:<24} {f[3]:>4} {f[0]:>7.2f} {f[2]:>7.2f} {f[1]:>7.2f}")

    dentro = [r["identidade"] for r in linhas if r["classe"] == "mesmo_genero"]
    fora = [r["identidade"] for r in linhas if r["classe"] == "generos_diferentes"]
    if dentro and fora and min(dentro) > max(fora):
        print(f"\nA regua SEPARA: nenhum par de generos diferentes alcanca "
              f"{min(dentro):.2f}%, o menor valor entre congeneres.")
    elif dentro and fora:
        print(f"\n[ATENCAO] As duas faixas SE SOBREPOEM ({max(fora):.2f}% entre generos "
              f"vs {min(dentro):.2f}% entre congeneres). Nao ha' limiar limpo neste "
              f"painel, e nenhuma conclusao de genero pode sair so deste numero.")

    print(f"\n{args.amostra} - vizinhos mais proximos:")
    viz = sorted((r for r in linhas if r["classe"] == "amostra_vs_referencia"),
                 key=lambda r: -r["identidade"])
    for r in viz[:8]:
        outro = r["taxon_b"] if r["taxon_a"] == args.amostra else r["taxon_a"]
        marca = ""
        if dentro and r["identidade"] >= min(dentro):
            marca = "  <- dentro da faixa de congenere"
        elif fora and r["identidade"] <= max(fora):
            marca = "  <- faixa de generos diferentes"
        print(f"  {r['identidade']:6.2f}%  {RE_PAPEL.sub('', outro):<44}{marca}")

    print(f"\n-> {args.out_matriz}\n-> {args.out_pares}", file=sys.stderr)


if __name__ == "__main__":
    main()
