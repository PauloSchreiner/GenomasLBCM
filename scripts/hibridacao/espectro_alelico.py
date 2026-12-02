#!/usr/bin/env python3
"""Espectro de frequencia alelica a partir de um VCF: hibrido, haploide ou mistura.

Mapear as reads de volta na PROPRIA montagem e olhar ONDE fica o pico do
histograma de frequencia do alelo alternativo (VAF) separa tres hipoteses que
nenhuma metrica de montagem distingue:

  * **haploide / diploide homozigoto** - quase nenhum sitio intermediario. Os
    sitios que aparecem ficam encostados em 1,0: sao erro do consenso, posicao
    onde a montagem fixou a base minoritaria.
  * **hibrido diploide (ou diploide heterozigoto)** - pico nitido em **0,5**.
    Os dois subgenomas estao no mesmo nucleo, em copia unica cada: toda posicao
    divergente aparece com metade das reads de cada lado.
  * **mistura de dois organismos** - pico na **razao de abundancia**, nao em
    0,5. Em SF072 o dominante esta a ~43x e o minoritario a ~3,3x, logo a
    mistura preveria pico perto de 0,07.

O numero que decide nao e' a quantidade de variantes, e sim a POSICAO do pico.
Uma mistura muito desbalanceada e um genoma limpo produzem contagens
parecidas; o pico nao.

Reporta tambem a densidade de sitios heterozigotos por Mb, que e' a grandeza
comparavel com a heterozigose estimada por k-meros pelo GenomeScope.
"""
import argparse
import gzip
import sys
from collections import Counter


def abrir(caminho):
    return gzip.open(caminho, "rt") if caminho.endswith(".gz") else open(caminho)


def ler_dps(caminho):
    """Profundidades de todos os sitios, para dimensionar a janela util."""
    dps = []
    for linha in abrir(caminho):
        if linha.startswith("#"):
            continue
        c = linha.rstrip("\n").split("\t")
        if len(c) < 10:
            continue
        fmt = c[8].split(":")
        if "AD" not in fmt:
            continue
        try:
            ad = [int(x) for x in c[9].split(":")[fmt.index("AD")].split(",")[:2]]
        except (ValueError, IndexError):
            continue
        dps.append(sum(ad))
    return dps


def ler_vcf(caminho, dp_min, dp_max):
    """Devolve VAFs de SNPs bialelicos com profundidade na faixa util.

    Filtra por profundidade nas DUAS pontas de proposito. Abaixo do piso, a VAF
    e' ruido de amostragem: com 4 reads os valores possiveis sao 0,25/0,5/0,75 e
    um sitio homozigoto com um erro aparece como "heterozigoto perfeito". Acima
    do teto esta rDNA e repeticao colapsada, onde multiplas copias divergentes
    do mesmo locus empilham e produzem VAF intermediaria sem heterozigose.
    """
    vafs, descartes = [], Counter()
    for linha in abrir(caminho):
        if linha.startswith("#"):
            continue
        c = linha.rstrip("\n").split("\t")
        if len(c) < 10:
            continue
        ref, alt = c[3], c[4]
        if len(ref) != 1 or len(alt) != 1 or alt == ".":
            descartes["nao_snp_bialelico"] += 1
            continue
        fmt = c[8].split(":")
        if "AD" not in fmt:
            descartes["sem_AD"] += 1
            continue
        campos = c[9].split(":")
        try:
            ad = [int(x) for x in campos[fmt.index("AD")].split(",")[:2]]
        except (ValueError, IndexError):
            descartes["AD_ilegivel"] += 1
            continue
        dp = sum(ad)
        if dp < dp_min:
            descartes["profundidade_baixa"] += 1
            continue
        if dp > dp_max:
            descartes["profundidade_alta"] += 1
            continue
        vafs.append((c[0], int(c[1]), ad[1] / dp, dp))
    return vafs, descartes


def histograma(vafs, nbins=20, largura=58):
    bins = Counter()
    for _, _, v, _ in vafs:
        bins[min(int(v * nbins), nbins - 1)] += 1
    pico = max(bins.values()) if bins else 1
    linhas = []
    for b in range(nbins):
        lo, hi = b / nbins, (b + 1) / nbins
        n = bins[b]
        barra = "#" * int(largura * n / pico)
        linhas.append(f"  {lo:4.2f}-{hi:4.2f} {n:7d} |{barra}")
    return linhas


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--amostra", required=True)
    ap.add_argument("--genoma-mb", type=float, required=True,
                    help="tamanho da montagem em Mb, para densidade por Mb")
    ap.add_argument("--dp-mediana", type=float,
                    help="profundidade tipica do genoma. Se omitida, usa a "
                         "mediana das profundidades acima de dp-piso")
    ap.add_argument("--dp-piso", type=int, default=20,
                    help="profundidade abaixo da qual o sitio e' ruido, usada "
                         "apenas para estimar a mediana (default: 20)")
    ap.add_argument("--dp-lo", type=float, default=0.4,
                    help="piso da janela, em fracao da mediana (default: 0.4)")
    ap.add_argument("--dp-hi", type=float, default=2.0,
                    help="teto da janela, em fracao da mediana (default: 2.0)")
    ap.add_argument("--het-lo", type=float, default=0.25,
                    help="piso da janela considerada heterozigota (default: 0.25)")
    ap.add_argument("--het-hi", type=float, default=0.75)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    # A janela de profundidade PRECISA sair do dado. Com teto fixo de 200x
    # numa amostra de cobertura real ~208x, metade das variantes foi descartada
    # e sobrou justamente a fracao de BAIXA cobertura - repeticao, contaminante
    # e minoria. O histograma resultante nao descrevia o genoma.
    dps = ler_dps(args.vcf)
    if not dps:
        sys.exit(f"ERRO: nenhum sitio com AD em {args.vcf}")
    if args.dp_mediana:
        mediana = args.dp_mediana
    else:
        acima = sorted(d for d in dps if d >= args.dp_piso)
        if not acima:
            sys.exit(f"ERRO: nenhum sitio com profundidade >= {args.dp_piso}")
        mediana = acima[len(acima) // 2]
    dp_min = max(args.dp_piso, int(args.dp_lo * mediana))
    dp_max = int(args.dp_hi * mediana)
    print(f"  profundidade tipica {mediana:.0f}x -> janela util "
          f"{dp_min}-{dp_max}x", file=sys.stderr)

    vafs, descartes = ler_vcf(args.vcf, dp_min, dp_max)
    if not vafs:
        sys.exit(f"ERRO: nenhum SNP utilizavel em {args.vcf}. Descartes: {dict(descartes)}")

    het = [v for v in vafs if args.het_lo <= v[2] <= args.het_hi]
    centro = [v for v in vafs if 0.40 <= v[2] <= 0.60]
    baixo = [v for v in vafs if 0.03 <= v[2] <= 0.15]
    dens_het = len(het) / args.genoma_mb

    L = [f"ESPECTRO DE FREQUENCIA ALELICA - {args.amostra}", "=" * 72, "",
         f"SNPs bialelicos utilizaveis : {len(vafs)} "
         f"(profundidade {dp_min}-{dp_max}x, tipica {mediana:.0f}x)",
         "descartados:"]
    for k, n in descartes.most_common():
        L.append(f"    {k:22s} {n}")
    L += ["",
          f"na janela heterozigota {args.het_lo}-{args.het_hi} : {len(het)} "
          f"({100*len(het)/len(vafs):.1f}%)",
          f"  densidade: {dens_het:.1f} sitios/Mb = {100*dens_het/1e6:.4f}% do genoma",
          f"concentrados em 0,40-0,60 (assinatura de diploide) : {len(centro)} "
          f"({100*len(centro)/len(vafs):.1f}%)",
          f"concentrados em 0,03-0,15 (assinatura de mistura ~7%) : {len(baixo)} "
          f"({100*len(baixo)/len(vafs):.1f}%)",
          "", "Histograma de VAF:", ""]
    L += histograma(vafs)

    # Veredito mecanico, declarado como tal: a leitura final e' do histograma.
    frac_centro = len(centro) / len(vafs)
    frac_baixo = len(baixo) / len(vafs)
    # A moda e' o que diagnostica. A versao anterior testava fracoes em janelas
    # fixas e disse "sem pico intermediario" num histograma cujo pico estava em
    # 0,20-0,25 - o teste nao olhava onde o pico estava.
    bins = Counter(min(int(v * 20), 19) for _, _, v, _ in vafs)
    b_moda = max(bins, key=lambda b: bins[b])
    moda_lo, moda_hi = b_moda / 20, (b_moda + 1) / 20
    L += ["", f"MODA do histograma: {moda_lo:.2f}-{moda_hi:.2f} "
              f"({bins[b_moda]} sitios)", "", "Leitura:", ""]
    if frac_centro > 0.30:
        L.append("  Pico em 0,5 -> DIPLOIDE heterozigoto ou HIBRIDO. Os dois")
        L.append("  subgenomas estao no mesmo nucleo em copia unica cada.")
        L.append("  Para separar heterozigose intraespecifica de hibridacao,")
        L.append("  ver a densidade acima e a estrutura em blocos da divergencia.")
    elif frac_baixo > 0.30:
        L.append("  Pico em frequencia BAIXA -> MISTURA de organismos, na razao")
        L.append("  de abundancia. Nao e' hibrido: num hibrido os subgenomas")
        L.append("  estariam em copia igual.")
    elif dens_het < 50:
        L.append("  Sem pico intermediario e densidade heterozigota baixa ->")
        L.append("  genoma HAPLOIDE ou diploide homozigoto. Nem hibrido, nem")
        L.append("  mistura detectavel nesta faixa de profundidade.")
    else:
        L.append("  Padrao nao se encaixa limpo em nenhuma das tres hipoteses.")
        L.append("  Ler o histograma a mao antes de concluir.")
    L += ["",
          "RESSALVA: este teste nao ve subgenoma que a montagem COLAPSOU. Dois",
          "subgenomas com menos de ~0,1% de divergencia viram um so contig e nao",
          "geram sitio heterozigoto. Mas hibrido interespecifico tem divergencia",
          "de ordens de grandeza acima disso e NAO colapsa - montaria separado,",
          "e apareceria como duplicacao no BUSCO.", "=" * 72]

    open(args.out, "w").write("\n".join(L) + "\n")
    print("\n".join(L))

    tsv = args.out.rsplit(".", 1)[0] + "_sitios.tsv"
    with open(tsv, "w") as fh:
        fh.write("contig\tpos\tvaf\tprofundidade\n")
        for ctg, pos, v, dp in vafs:
            fh.write(f"{ctg}\t{pos}\t{v:.4f}\t{dp}\n")
    print(f"\nsitios -> {tsv}", file=sys.stderr)


if __name__ == "__main__":
    main()
