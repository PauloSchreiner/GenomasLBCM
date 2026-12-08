#!/usr/bin/env python3
"""Classifica contigs por clado usando os k-meros do Kraken2, nao o taxid LCA.

POR QUE NAO USAR O TAXID DA COLUNA 3: ele e' o ancestral comum mais baixo de
todos os k-meros do contig, e um punhado de k-meros espurios o arrasta. Caso
real nesta montagem: o `NODE_3` de SF118, com 695 kb e cobertura de levedura,
tem na string de k-meros `9606:5 ... 9606:3 ... 9606:3` - onze k-meros humanos
num contig de 695 mil bases. Filtrar por LCA descartaria genoma de verdade.

O criterio e' a fracao dos k-meros **CLASSIFICADOS** - nao de todos - atribuida
a um clado contaminante. A distincao importa: num contig bacteriano de 500 nt
desta montagem, 94% dos k-meros saem como `0:` e so ~6% sao classificados, mas
**100% dos classificados** sao bacterianos. Medido sobre o total, um contig
bacteriano puro aparece com "6% de bacteria" e escapa de qualquer limiar
razoavel - foi o que aconteceu na primeira versao deste script, que nao
removeu nada.

A fracao alta de `0:` nao e' sinal de levedura: e' sinal de que o banco padrao
do Kraken2 tem cobertura pobre para qualquer coisa fora dos grandes grupos de
referencia, inclusive para bacteria em regiao pouco conservada.

Para a razao significar algo, exige-se tambem um minimo de k-meros
classificados: um contig de levedura com tres k-meros classificados, todos
humanos por acaso, teria razao 1,0 sem ser humano.

CONTIG NAO CLASSIFICADO FICA. Para uma especie nao descrita, a maior parte do
genoma cai em `0:`; descartar o nao classificado apagaria o organismo.

Saida: TSV por contig com fracoes por clado e o veredito, mais as listas de
identificadores para filtrar.
"""
import argparse
import os
import re
import sys
from collections import Counter, defaultdict

# Clados de topo que NAO devem estar numa montagem de levedura. Fungi e
# eucarioto indeterminado ficam.
CONTAMINANTES = {
    2: "Bacteria",
    2157: "Archaea",
    10239: "Viruses",
    33208: "Metazoa",
    33090: "Viridiplantae",
}
FUNGI = 4751

# Clados que de fato discriminam contaminante de levedura. O denominador da
# razao usa apenas estes: qualquer outra atribuicao (root, cellular organisms,
# Eukaryota, Opisthokonta) e' ancestral comum de fungo E dos contaminantes, e
# portanto nao distingue nada.
CLADOS_INFORMATIVOS = tuple(CONTAMINANTES.values()) + ("Fungi",)


def ler_ktaxonomy(caminho):
    """taxid -> parent. O arquivo e' 'taxid | parent | rank | ... | nome'."""
    pai, nome = {}, {}
    for linha in open(caminho):
        c = [x.strip() for x in linha.split("|")]
        if len(c) < 5:
            continue
        try:
            t, p = int(c[0]), int(c[1])
        except ValueError:
            continue
        pai[t] = p
        nome[t] = c[4]
    return pai, nome


def resolvedor(pai):
    """Devolve f(taxid) -> clado de topo, com memoizacao.

    Sobe a arvore ate achar um clado de interesse. Guarda contra ciclo e contra
    taxid ausente do banco: os dois existem na pratica e um loop infinito aqui
    travaria a filtragem sem mensagem.
    """
    cache = {}

    def clado(t):
        if t in cache:
            return cache[t]
        caminho, atual, visto = [], t, set()
        res = "outro"
        while atual and atual not in visto:
            visto.add(atual)
            caminho.append(atual)
            if atual in CONTAMINANTES:
                res = CONTAMINANTES[atual]
                break
            if atual == FUNGI:
                res = "Fungi"
                break
            if atual == 1:
                break
            prox = pai.get(atual)
            if prox is None or prox == atual:
                break
            atual = prox
        for x in caminho:
            cache[x] = res
        return res

    return clado


RE_KMER = re.compile(r"(\d+|A):(\d+)")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--kraken-output", required=True)
    ap.add_argument("--ktaxonomy", required=True)
    ap.add_argument("--amostra", required=True)
    ap.add_argument("--out-tsv", required=True)
    ap.add_argument("--out-manter", required=True, help="IDs a manter, um por linha")
    ap.add_argument("--out-remover", required=True)
    ap.add_argument("--report", required=True)
    ap.add_argument("--limiar", type=float, default=0.80,
                    help="fracao dos k-meros CLASSIFICADOS que precisa ser de um "
                         "clado contaminante para descartar (default: 0.80)")
    ap.add_argument("--min-kmeros", type=int, default=20,
                    help="minimo de k-meros INFORMATIVOS para a razao valer "
                         "(default: 20)")
    args = ap.parse_args()

    pai, nome = ler_ktaxonomy(args.ktaxonomy)
    clado = resolvedor(pai)

    linhas, manter, remover = [], [], []
    tot = defaultdict(lambda: [0, 0])     # clado -> [contigs, bases]
    for linha in open(args.kraken_output):
        c = linha.rstrip("\n").split("\t")
        if len(c) < 5:
            continue
        cid, tam, kstr = c[1], int(c[3]), c[4]
        por_clado = Counter()
        total_k = 0
        for tx, n in RE_KMER.findall(kstr):
            n = int(n)
            total_k += n
            if tx == "A" or tx == "0":
                por_clado["nao_classificado"] += n
            else:
                por_clado[clado(int(tx))] += n
        if total_k == 0:
            total_k = 1
        fr = {k: v / total_k for k, v in por_clado.items()}
        # Denominador: SO os k-meros atribuidos a um clado que distingue
        # contaminante de levedura. k-mero que resolve apenas em `root`,
        # `cellular organisms` ou `Eukaryota` e' compartilhado por tudo e nao
        # informa nada - contá-lo dilui a fracao do clado real.
        #
        # Foi assim que o NODE_71 de SF072 escapou: 8,8 kb de Escherichia coli
        # com 856 k-meros classificados, dos quais 618 em `root`. A fracao de
        # bacteria caia para 18%, abaixo do limiar de 80%, e o contig
        # sobrevivia a filtragem.
        informativos = sum(por_clado[k] for k in CLADOS_INFORMATIVOS)
        n_class = total_k - por_clado["nao_classificado"]
        pior = max(((k, por_clado[k] / informativos if informativos else 0.0)
                    for k in CONTAMINANTES.values()),
                   key=lambda kv: kv[1], default=("-", 0.0))
        veredito = ("remover"
                    if pior[1] >= args.limiar and informativos >= args.min_kmeros
                    else "manter")
        (remover if veredito == "remover" else manter).append(cid)
        chave = pior[0] if veredito == "remover" else "mantido"
        tot[chave][0] += 1
        tot[chave][1] += tam
        linhas.append({
            "contig": cid, "tamanho": tam, "kmeros": total_k,
            "kmeros_class": n_class,
            "kmeros_informativos": informativos,
            "f_nao_class": fr.get("nao_classificado", 0.0),
            "f_fungi": fr.get("Fungi", 0.0),
            "f_bacteria": fr.get("Bacteria", 0.0),
            "f_metazoa": fr.get("Metazoa", 0.0),
            "f_viridiplantae": fr.get("Viridiplantae", 0.0),
            "f_archaea": fr.get("Archaea", 0.0),
            "f_viruses": fr.get("Viruses", 0.0),
            "clado_dominante_contaminante": pior[0],
            "fracao_entre_classificados": pior[1], "veredito": veredito,
        })

    cols = list(linhas[0]) if linhas else []
    with open(args.out_tsv, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for l in linhas:
            fh.write("\t".join(f"{l[k]:.4f}" if isinstance(l[k], float) else str(l[k])
                               for k in cols) + "\n")
    open(args.out_manter, "w").write("\n".join(manter) + "\n")
    open(args.out_remover, "w").write("\n".join(remover) + "\n")

    def n50(tams):
        tams = sorted(tams, reverse=True)
        meta = sum(tams) / 2
        acc = 0
        for t in tams:
            acc += t
            if acc >= meta:
                return t
        return 0

    todos = [l["tamanho"] for l in linhas]
    mant = [l["tamanho"] for l in linhas if l["veredito"] == "manter"]
    g1k_todos = [t for t in todos if t >= 1000]
    g1k_mant = [t for t in mant if t >= 1000]

    L = [f"CLASSIFICACAO DE CONTIGS POR CLADO - {args.amostra}", "=" * 72, "",
         f"limiar: contig descartado se >= {100*args.limiar:.0f}% dos k-meros "
         f"INFORMATIVOS forem de um clado contaminante,",
         f"        com pelo menos {args.min_kmeros} k-meros informativos.",
         "        Informativo = resolve em Bacteria/Archaea/Viruses/Metazoa/",
         "        Viridiplantae/Fungi. root, 'cellular organisms' e Eukaryota",
         "        NAO contam: sao ancestrais comuns e nao discriminam.", "",
         f"{'categoria':24s} {'contigs':>8s} {'bases':>14s}"]
    for k in sorted(tot, key=lambda k: -tot[k][1]):
        L.append(f"{k:24s} {tot[k][0]:8d} {tot[k][1]:14,d}")
    L += ["", "Efeito na montagem:", "",
          f"{'':22s} {'TODOS':>14s} {'SO MANTIDOS':>14s}",
          f"{'contigs (total)':22s} {len(todos):14,d} {len(mant):14,d}",
          f"{'contigs >=1 kb':22s} {len(g1k_todos):14,d} {len(g1k_mant):14,d}",
          f"{'bases (total)':22s} {sum(todos):14,d} {sum(mant):14,d}",
          f"{'bases >=1 kb':22s} {sum(g1k_todos):14,d} {sum(g1k_mant):14,d}",
          f"{'N50 (>=1 kb)':22s} {n50(g1k_todos):14,d} {n50(g1k_mant):14,d}",
          f"{'maior contig':22s} {max(todos):14,d} {max(mant):14,d}", ""]

    # A pergunta que isso responde: a contaminacao esta FRAGMENTANDO o genoma da
    # levedura, ou so engordando a contagem de contigs pequenos?
    rem_g1k = [l["tamanho"] for l in linhas
               if l["veredito"] == "remover" and l["tamanho"] >= 1000]
    # A pergunta que decide se vale REMONTAR nao e' se o N50 muda - ele muda por
    # aritmetica, porque o denominador encolhe. E' se existe contig GRANDE
    # contaminado, ou seja, quimerico. Se o contaminante vive todo em contigs
    # pequenos e separados, as reads dele nunca se juntaram as da levedura no
    # grafo de de Bruijn, e remontar sem elas nao mudaria um contig de levedura.
    grandes_rem = [l for l in linhas
                   if l["veredito"] == "remover" and l["tamanho"] >= 10000]
    L += ["Leitura:", ""]
    if not grandes_rem:
        L += ["  NENHUM contig >=10 kb foi classificado como contaminante. O",
              "  contaminante vive inteiro em contigs pequenos e separados, logo as",
              "  reads dele nunca se juntaram as da levedura no grafo de de Bruijn.",
              "  REMONTAR SEM ELAS NAO MUDARIA NENHUM CONTIG DE LEVEDURA - filtrar",
              "  os contigs e' equivalente, e nao corre o risco de remover read de",
              "  regiao conservada da propria levedura.",
              "",
              "  O N50 muda por aritmetica: o denominador encolhe. Isso melhora a",
              "  METRICA relatada, nao a montagem."]
    else:
        L += [f"  ATENCAO: {len(grandes_rem)} contigs >=10 kb classificados como",
              "  contaminante. Contig grande e contaminado levanta suspeita de",
              "  QUIMERA (levedura e contaminante no mesmo contig), e nesse caso",
              "  remontar sem as reads do contaminante tem efeito real. Conferir",
              "  cobertura e GC desses contigs antes de decidir."]
    if rem_g1k:
        L += ["",
              f"  {len(rem_g1k)} contigs descartados tem >=1 kb "
              f"({sum(rem_g1k):,} bases). Maiores:"]
        for l in sorted((l for l in linhas if l["veredito"] == "remover"),
                        key=lambda l: -l["tamanho"])[:8]:
            L.append(f"    {l['contig'][:52]:52s} {l['tamanho']:9,d} nt  "
                     f"{l['clado_dominante_contaminante']} "
                     f"{100*l['fracao_entre_classificados']:.0f}%")
    L += ["", "=" * 72]
    open(args.report, "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
