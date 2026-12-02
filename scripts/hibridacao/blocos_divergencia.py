#!/usr/bin/env python3
"""Divergencia em janelas entre duas montagens: divergencia simples ou mosaico.

SF072 difere de SF118 em 4.895 posicoes ao longo de 11,76 Mb (0,0416%). Esse
numero sozinho nao diz COMO as diferencas estao distribuidas, e a distribuicao
e' o que separa duas historias distintas:

  * **uniforme** - as duas linhagens divergiram independentemente desde um
    ancestral comum. Cada janela carrega aproximadamente a mesma divergencia.
    E' o esperado de dois isolados da mesma especie.
  * **em blocos** - trechos de divergencia praticamente zero alternando com
    trechos de divergencia alta. Isso e' assinatura de **introgressao ou
    ancestralidade recombinante**: parte do genoma veio de uma linhagem e
    parte de outra. Um F1 e' o caso extremo, com blocos inteiros de cromossomo.

Le o PAF do minimap2 com a tag `cs` (chamar com `-cx asm5 --cs`) e conta
SUBSTITUICOES e INDELS **em separado**, por janela, nas coordenadas do ALVO.

Separar nao e' detalhe: entre SF072 e SF118 o NM de 3.943 se reparte em apenas
**325 substituicoes** (0,00285% do alinhamento) e ~46 eventos de indel somando
~2,5 kb - e **48% das bases de indel sao corridas de `n`**, isto e' gap de
scaffold. Gap de scaffold alinhado contra sequencia real produz indel longo que
e' artefato de montagem, nao divergencia. Somar tudo num numero unico inflou a
divergencia aparente por mais de uma ordem de grandeza e levou a concluir que
duas amostras eram linhagens distintas.

O criterio reportado e' o indice de dispersao (variancia/media) das contagens
por janela. Sob distribuicao uniforme as contagens seguem Poisson e o indice
fica perto de 1; mosaico produz sobredispersao. Tambem reporta a fracao de
janelas com divergencia zero, que sob Poisson com a media observada tem valor
previsto - e um excesso de janelas vazias e' o sinal direto de bloco.
"""
import argparse
import math
import re
import sys
from collections import defaultdict

RE_CS = re.compile(r"([:*+-])([0-9]+|[a-z]+|[A-Za-z]+)")


def percorre_cs(cs, inicio_alvo):
    """Gera (posicao_no_alvo, tipo, tamanho, bases_n) por diferenca do cs.

    Operadores: ':N' identidade por N bases, '*xy' substituicao, '+seq'
    insercao na query (nao consome alvo), '-seq' delecao na query (consome).

    Indel e' um EVENTO, nao N diferencas: um indel de 100 bp e' um unico evento
    mutacional. Contar por base e' o que fez o NM do minimap2 - que e' distancia
    de edicao, nao contagem de eventos - parecer divergencia de linhagem.
    """
    pos = inicio_alvo
    for op, val in RE_CS.findall(cs):
        if op == ":":
            pos += int(val)
        elif op == "*":
            yield pos, "sub", 1, 0
            pos += 1
        elif op == "+":
            yield pos, "ins", len(val), val.lower().count("n")
        elif op == "-":
            yield pos, "del", len(val), val.lower().count("n")
            pos += len(val)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--paf", required=True, help="PAF do minimap2 -cx asm5 --cs")
    ap.add_argument("--janela", type=int, default=10000)
    ap.add_argument("--min-aln", type=int, default=20000,
                    help="ignora alinhamentos curtos, que sao repeticao e nao "
                         "sintenia (default: 20000)")
    ap.add_argument("--rotulo", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    cobertas = defaultdict(int)      # janela -> bases alinhadas
    difs = defaultdict(int)          # janela -> SUBSTITUICOES
    indels = defaultdict(int)        # janela -> eventos de indel
    ind_bp = defaultdict(int)        # janela -> bases de indel
    ind_n = defaultdict(int)         # janela -> bases de indel que sao 'n'
    n_aln = 0
    for linha in open(args.paf):
        c = linha.rstrip("\n").split("\t")
        if len(c) < 12:
            continue
        if int(c[10]) < args.min_aln:
            continue
        alvo, ini, fim = c[5], int(c[7]), int(c[8])
        cs = next((x[5:] for x in c[12:] if x.startswith("cs:Z:")), None)
        if cs is None:
            sys.exit("ERRO: PAF sem tag cs. Rodar o minimap2 com --cs.")
        n_aln += 1
        for p in range(ini, fim, args.janela):
            j = (alvo, p // args.janela)
            cobertas[j] += min(args.janela, fim - p)
        for pos, tipo, tam, nn in percorre_cs(cs, ini):
            j = (alvo, pos // args.janela)
            if tipo == "sub":
                difs[j] += 1
            else:
                indels[j] += 1
                ind_bp[j] += tam
                ind_n[j] += nn

    # So janelas com cobertura suficiente: janela de ponta de contig tem pouca
    # base alinhada e a taxa nela e' ruidosa.
    uteis = {j: n for j, n in cobertas.items() if n >= 0.8 * args.janela}
    if not uteis:
        sys.exit("ERRO: nenhuma janela com cobertura suficiente.")
    contagens = [difs.get(j, 0) for j in sorted(uteis)]
    n = len(contagens)
    media = sum(contagens) / n
    var = sum((x - media) ** 2 for x in contagens) / n
    disp = var / media if media else float("nan")
    zeros = sum(1 for x in contagens if x == 0)
    zeros_esperado = n * math.exp(-media)
    total_bases = sum(uteis.values())
    total_difs = sum(contagens)
    tot_ind = sum(indels.get(j, 0) for j in uteis)
    tot_ind_bp = sum(ind_bp.get(j, 0) for j in uteis)
    tot_ind_n = sum(ind_n.get(j, 0) for j in uteis)

    L = [f"ESTRUTURA DA DIVERGENCIA EM JANELAS - {args.rotulo}", "=" * 72, "",
         f"alinhamentos usados (>= {args.min_aln} nt) : {n_aln}",
         f"janelas de {args.janela} nt com cobertura >=80%% : {n}",
         f"bases consideradas : {total_bases:,}", "",
         f"SUBSTITUICOES : {total_difs}  "
         f"({100.0*total_difs/total_bases:.5f}% global)",
         f"indels        : {tot_ind} eventos, {tot_ind_bp} bp, "
         f"dos quais {tot_ind_n} bp sao 'n' de gap de scaffold "
         f"({100.0*tot_ind_n/tot_ind_bp if tot_ind_bp else 0:.0f}%)", "",
         "A divergencia que conta para separar linhagem e' a de SUBSTITUICAO.",
         "Indel longo contra gap de scaffold e' artefato de montagem.", "",
         f"media por janela      : {media:.2f}",
         f"variancia             : {var:.2f}",
         f"indice de dispersao   : {disp:.2f}   (Poisson = 1,0)",
         f"janelas com zero dif  : {zeros} observadas vs {zeros_esperado:.1f} "
         f"previstas sob Poisson", ""]

    # distribuicao
    L.append("Distribuicao de SUBSTITUICOES por janela:")
    faixas = [(0, 0), (1, 2), (3, 5), (6, 10), (11, 20), (21, 50), (51, 10**9)]
    for lo, hi in faixas:
        k = sum(1 for x in contagens if lo <= x <= hi)
        rot = f"{lo}" if lo == hi else (f"{lo}-{hi}" if hi < 10**9 else f">{lo-1}")
        L.append(f"  {rot:>8s} dif : {k:5d} janelas |"
                 + "#" * int(58 * k / max(1, max(
                     sum(1 for x in contagens if a <= x <= b) for a, b in faixas))))

    L += ["", "Leitura:", ""]
    if disp > 3 and zeros > 2 * zeros_esperado:
        L += ["  SOBREDISPERSAO forte com excesso de janelas vazias -> divergencia",
              "  EM BLOCOS. Compativel com introgressao ou ancestralidade",
              "  recombinante: parte do genoma veio de uma linhagem, parte de outra.",
              "  Listar as janelas extremas e conferir se formam trechos contiguos."]
    elif disp > 1.8:
        L += ["  Sobredispersao moderada. Pode ser heterogeneidade de taxa entre",
              "  regioes (subtelomerico diverge mais que o nucleo do cromossomo),",
              "  nao necessariamente bloco. Inspecionar as janelas extremas."]
    else:
        L += ["  Dispersao perto de Poisson e janelas vazias no numero previsto ->",
              "  divergencia UNIFORME. Compativel com duas linhagens que divergiram",
              "  independentemente desde um ancestral comum - dois isolados da",
              "  mesma especie. NAO e' assinatura de hibridacao."]
    L += ["",
          "RESSALVA: janela sem cobertura nao entra na conta. Se uma linhagem",
          "perdeu um trecho inteiro, ele aparece como ausencia de alinhamento, nao",
          "como divergencia alta - conferir a fracao do alvo coberta antes de",
          "concluir que uma regiao e' conservada.", "=" * 72]

    open(args.out, "w").write("\n".join(L) + "\n")
    print("\n".join(L))

    tsv = args.out.rsplit(".", 1)[0] + "_janelas.tsv"
    with open(tsv, "w") as fh:
        fh.write("contig\tjanela_inicio\tbases_alinhadas\tdiferencas\tpct\n")
        for (ctg, jb) in sorted(uteis):
            b = uteis[(ctg, jb)]
            d = difs.get((ctg, jb), 0)
            fh.write(f"{ctg}\t{jb*args.janela}\t{b}\t{d}\t{100.0*d/b:.4f}\n")
    print(f"\njanelas -> {tsv}", file=sys.stderr)


if __name__ == "__main__":
    main()
