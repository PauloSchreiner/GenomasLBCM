#!/usr/bin/env python3
"""Concatena alinhamentos de marcadores numa supermatriz particionada.

Reproduz o desenho multigene da literatura de Ogataea (LSU + SSU + TEF1 + SSU
mitocondrial, mais o ITS), que e' o unico jeito de posicionar um isolado contra
especies-tipo: cada marcador isolado nao resolve, e genomas existem para uma
minoria das especies descritas.

Decisoes que o desenho exige declarar:

* **Taxon ausente num marcador entra como gap**, nao e' removido. Remover
  reduziria o painel a intersecao - 22 especies em vez de ~65 - e jogaria fora
  a maior parte da informacao. Dado faltante em supermatriz particionada e'
  tratamento padrao, mas o relatorio registra QUAIS especies tem QUAIS
  particoes, porque suporte alto num ramo sustentado por um unico marcador nao
  significa o mesmo que suporte vindo de quatro.
* **Piso de marcadores por taxon** (``--min-marcadores``): abaixo dele o taxon
  e' quase todo gap e nao traz sinal, so instabilidade topologica.
* **Rotulo e' a especie**, nao o acesso: o acesso difere entre marcadores para
  a mesma especie, e sem normalizar a concatenacao alinharia linhas erradas.
"""
import argparse
import csv
import os
import sys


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


def rotulo_especie(cab, rotulo_query):
    """'Ogataea_salicorniae__NG_243650.1__T' -> 'Ogataea_salicorniae'."""
    if cab.startswith(rotulo_query):
        return rotulo_query
    return cab.split("__")[0]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--aln", nargs="+", required=True,
                    help="MARCADOR=caminho.aln.fa (um por marcador)")
    ap.add_argument("--query-label", required=True,
                    help="rotulo da sequencia do genoma (ex. R0003)")
    ap.add_argument("--min-marcadores", type=int, default=2)
    ap.add_argument("--out-fasta", required=True)
    ap.add_argument("--out-particoes", required=True)
    ap.add_argument("--out-relatorio", required=True)
    args = ap.parse_args()

    marcadores, alns = [], {}
    for item in args.aln:
        mk, caminho = item.split("=", 1)
        marcadores.append(mk)
        bruto = ler_fasta(caminho)
        largs = {len(s) for s in bruto.values()}
        if len(largs) != 1:
            sys.exit(f"ERRO: {caminho} nao esta alinhado "
                     f"(comprimentos distintos: {sorted(largs)[:5]})")
        por_sp = {}
        for cab, s in bruto.items():
            sp = rotulo_especie(cab, args.query_label)
            # Se a mesma especie aparecer duas vezes, fica a de menos gap:
            # a mais informativa. Nao deveria ocorrer apos normalize_panel,
            # mas um painel editado a mao pode reintroduzir duplicata.
            if sp not in por_sp or s.count("-") < por_sp[sp].count("-"):
                por_sp[sp] = s
        alns[mk] = {"seqs": por_sp, "largura": largs.pop()}

    taxa = sorted({sp for mk in marcadores for sp in alns[mk]["seqs"]})
    presenca = {sp: [mk for mk in marcadores if sp in alns[mk]["seqs"]] for sp in taxa}

    if args.query_label not in taxa:
        sys.exit(f"ERRO: a query '{args.query_label}' nao esta em nenhum alinhamento")

    mantidos = [sp for sp in taxa
                if len(presenca[sp]) >= args.min_marcadores or sp == args.query_label]
    descartados = [sp for sp in taxa if sp not in mantidos]

    # ---- concatena ----
    with open(args.out_fasta, "w") as fh:
        for sp in mantidos:
            partes = [alns[mk]["seqs"].get(sp, "-" * alns[mk]["largura"])
                      for mk in marcadores]
            s = "".join(partes)
            fh.write(f">{sp}\n")
            for i in range(0, len(s), 70):
                fh.write(s[i:i + 70] + "\n")

    # ---- particoes (formato RAxML, aceito pelo IQ-TREE em -p) ----
    with open(args.out_particoes, "w") as fh:
        pos = 1
        for mk in marcadores:
            w = alns[mk]["largura"]
            fh.write(f"DNA, {mk} = {pos}-{pos + w - 1}\n")
            pos += w
    total = sum(alns[mk]["largura"] for mk in marcadores)

    # ---- relatorio ----
    L = [f"SUPERMATRIZ MULTI-LOCOS - query {args.query_label}", "=" * 72, "",
         f"marcadores : {', '.join(marcadores)}",
         f"colunas    : {total}",
         f"taxa       : {len(mantidos)} mantidos, {len(descartados)} descartados "
         f"(piso de {args.min_marcadores} marcadores)", ""]
    for mk in marcadores:
        L.append(f"  {mk:6s} {alns[mk]['largura']:6d} colunas  "
                 f"{len(alns[mk]['seqs']):3d} taxa")
    L += ["", "Ocupacao por taxon (T = presente):", "",
          f"  {'taxon':38s} " + " ".join(f"{m:6s}" for m in marcadores) + "   n"]
    for sp in sorted(mantidos, key=lambda s: (-len(presenca[s]), s)):
        marca = " ".join(f"{'T' if mk in presenca[sp] else '.':6s}" for mk in marcadores)
        estrela = " <= query" if sp == args.query_label else ""
        L.append(f"  {sp:38s} {marca}   {len(presenca[sp])}{estrela}")
    if descartados:
        L += ["", f"Descartados (< {args.min_marcadores} marcadores):"]
        for sp in descartados:
            L.append(f"  {sp:38s} {','.join(presenca[sp])}")

    n_query = len(presenca[args.query_label])
    L += ["", "Ressalva obrigatoria do desenho:",
          f"  A query tem {n_query}/{len(marcadores)} marcadores. Taxa com poucas",
          "  particoes entram quase todos como gap: o ramo deles pode ter suporte",
          "  alto vindo de UM marcador so. Conferir esta tabela de ocupacao antes",
          "  de interpretar qualquer valor de suporte da arvore.", "=" * 72]

    open(args.out_relatorio, "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
