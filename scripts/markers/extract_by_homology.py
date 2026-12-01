#!/usr/bin/env python3
"""Extrai de um genoma a regiao homologa a um painel de sequencias de referencia.

Resolve dois marcadores que nenhum preditor da pipeline entrega:

  * **TEF1** - gene codificante, fora do escopo do barrnap.
  * **SSU rRNA mitocondrial** - o barrnap 1.10.6 so tem os reinos
    ``bac|arc|fun``, nenhum deles mitocondrial.

Metodo: BLAST do painel contra o genoma, agrupa os HSPs do melhor alvo e corta
o intervalo correspondente, com margem. Sai a regiao GENOMICA, nao o CDS
reconstruido: para TEF1 um intron ficaria incluido. Isso e' deliberado - o
alinhamento multiplo seguinte abre gap no intron, e inferir limites de exon por
BLAST introduziria erro proprio. O relatorio avisa quando a cobertura do HSP
sugere intron.

NAO usa o melhor HSP isolado, e sim a uniao dos HSPs do melhor contig que
estejam no mesmo sentido e proximos: um unico HSP cobre so parte do marcador
quando ha divergencia no meio.
"""
import argparse
import os
import subprocess
import sys
import tempfile

COMPLEMENTO = str.maketrans("ACGTNacgtnRYKMSWBDHVrykmswbdhv",
                            "TGCANtgcanYRMKSWVHDByrmkswvhdb")

CAMPOS = ["qseqid", "sseqid", "pident", "length", "qlen", "slen",
          "qstart", "qend", "sstart", "send", "evalue", "bitscore", "sstrand"]


def revcomp(s):
    return s.translate(COMPLEMENTO)[::-1]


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


def blast(painel, genoma, task, evalue, threads):
    with tempfile.TemporaryDirectory() as td:
        db = os.path.join(td, "alvo")
        subprocess.run(["makeblastdb", "-in", genoma, "-dbtype", "nucl",
                        "-out", db], check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT)
        res = subprocess.run(
            ["blastn", "-task", task, "-query", painel, "-db", db,
             "-evalue", str(evalue), "-num_threads", str(threads),
             "-outfmt", "6 " + " ".join(CAMPOS)],
            check=True, capture_output=True, text=True)
    hsps = []
    for linha in res.stdout.splitlines():
        c = linha.split("\t")
        if len(c) < len(CAMPOS):
            continue
        h = dict(zip(CAMPOS, c))
        for k in ("pident", "evalue", "bitscore"):
            h[k] = float(h[k])
        for k in ("length", "qlen", "slen", "qstart", "qend", "sstart", "send"):
            h[k] = int(h[k])
        hsps.append(h)
    return hsps


def agrupar(hsps, contig, fita, max_gap):
    """Une HSPs vizinhos do mesmo contig e fita num unico intervalo."""
    sel = sorted((h for h in hsps if h["sseqid"] == contig and h["sstrand"] == fita),
                 key=lambda h: min(h["sstart"], h["send"]))
    grupos, atual = [], None
    for h in sel:
        ini, fim = sorted((h["sstart"], h["send"]))
        if atual and ini - atual["fim"] <= max_gap:
            atual["fim"] = max(atual["fim"], fim)
            atual["hsps"].append(h)
        else:
            atual = {"ini": ini, "fim": fim, "hsps": [h]}
            grupos.append(atual)
    for g in grupos:
        g["bits"] = sum(h["bitscore"] for h in g["hsps"])
    return grupos


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--painel", required=True, help="FASTA das referencias do marcador")
    ap.add_argument("--genoma", required=True, help="FASTA alvo (montagem ou mitogenoma)")
    ap.add_argument("--marcador", required=True)
    ap.add_argument("--amostra", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--report", required=True)
    ap.add_argument("--margem", type=int, default=50,
                    help="nt acrescentados em cada ponta (default: 50)")
    ap.add_argument("--max-gap", type=int, default=3000,
                    help="distancia maxima entre HSPs para uni-los (default: 3000)")
    ap.add_argument("--task", default="dc-megablast",
                    help="dc-megablast tolera divergencia entre generos; "
                         "megablast perderia o alvo (default: dc-megablast)")
    ap.add_argument("--evalue", type=float, default=1e-10)
    ap.add_argument("--threads", type=int, default=2)
    args = ap.parse_args()

    hsps = blast(args.painel, args.genoma, args.task, args.evalue, args.threads)
    linhas = [f"EXTRACAO POR HOMOLOGIA - {args.marcador} de {args.amostra}",
              "=" * 60, "",
              f"painel : {args.painel}",
              f"genoma : {args.genoma}",
              f"HSPs   : {len(hsps)}", ""]

    if not hsps:
        linhas += ["FALHOU: nenhum HSP. Possiveis causas:",
                   "  - marcador ausente da montagem (regiao nao montada)",
                   "  - divergencia alta demais para o -task escolhido",
                   "  - genoma errado (ex. mtSSU contra a montagem nuclear)"]
        open(args.report, "w").write("\n".join(linhas) + "\n")
        open(args.out, "w").close()
        print("\n".join(linhas))
        sys.exit(1)

    # melhor alvo = contig+fita com maior bitscore somado
    soma = {}
    for h in hsps:
        soma[(h["sseqid"], h["sstrand"])] = soma.get((h["sseqid"], h["sstrand"]), 0) \
            + h["bitscore"]
    (contig, fita), _ = max(soma.items(), key=lambda kv: kv[1])
    grupo = max(agrupar(hsps, contig, fita, args.max_gap), key=lambda g: g["bits"])

    seqs = ler_fasta(args.genoma)
    contig_seq = seqs[contig]
    ini = max(1, grupo["ini"] - args.margem)
    fim = min(len(contig_seq), grupo["fim"] + args.margem)
    sub = contig_seq[ini - 1:fim]
    if fita == "minus":
        sub = revcomp(sub)

    melhor = max(grupo["hsps"], key=lambda h: h["bitscore"])
    cob_q = sum(h["length"] for h in grupo["hsps"])
    linhas += [f"alvo escolhido : {contig} fita {fita}",
               f"intervalo      : {ini}-{fim} ({fim - ini + 1} nt, margem {args.margem})",
               f"HSPs no grupo  : {len(grupo['hsps'])} (bitscore somado {grupo['bits']:.0f})",
               f"melhor hit     : {melhor['qseqid']} {melhor['pident']:.2f}% "
               f"em {melhor['length']} nt (E={melhor['evalue']:.1e})", ""]

    # Borda de contig: se o intervalo toca a ponta, o marcador pode estar
    # cortado pela montagem e nao pela biologia. Isso aconteceu com o TEF1
    # deste projeto - cai no inicio do NODE_19 e perde ~340 nt, o que fez
    # todas as referencias longas parecerem mal cobertas.
    if ini <= 1 or fim >= len(contig_seq):
        qual = []
        if ini <= 1:
            qual.append("inicio")
        if fim >= len(contig_seq):
            qual.append("fim")
        linhas += [f"AVISO: o intervalo toca o {' e o '.join(qual)} do contig "
                   f"(contig tem {len(contig_seq)} nt).",
                   "       O marcador pode estar TRUNCADO pela montagem. Conferir se",
                   "       as referencias longas ficam mal cobertas - se todas ficarem,",
                   "       e' truncamento, nao marcador errado.", ""]

    # Cobertura do HSP vs tamanho da referencia: deficit grande em gene
    # codificante e' sinal de intron, nao de marcador faltando.
    ref_len = melhor["qlen"]
    if cob_q < 0.8 * ref_len:
        linhas += [f"AVISO: os HSPs cobrem {cob_q} nt de uma referencia de {ref_len} nt",
                   "       ({:.0f}%). Em gene codificante isso costuma ser INTRON;".format(
                       100 * cob_q / ref_len),
                   "       a regiao genomica extraida o inclui e o alinhamento",
                   "       multiplo seguinte vai abrir gap ali.", ""]

    linhas += ["cinco melhores hits do painel:",
               f"  {'referencia':46s} {'%id':>6s} {'nt':>6s} {'E':>9s}"]
    vistos = set()
    for h in sorted(hsps, key=lambda x: -x["bitscore"]):
        if h["qseqid"] in vistos:
            continue
        vistos.add(h["qseqid"])
        linhas.append(f"  {h['qseqid'][:46]:46s} {h['pident']:6.2f} "
                      f"{h['length']:6d} {h['evalue']:9.1e}")
        if len(vistos) >= 5:
            break

    cab = (f">{args.amostra}_{args.marcador} source={contig}:{ini}-{fim}"
           f"({'+' if fita == 'plus' else '-'}) len={len(sub)}nt "
           f"melhor_ref={melhor['qseqid']} pident={melhor['pident']:.2f}")
    with open(args.out, "w") as fh:
        fh.write(cab + "\n")
        for i in range(0, len(sub), 70):
            fh.write(sub[i:i + 70] + "\n")

    linhas += ["", f"-> {args.out} ({len(sub)} nt)", "=" * 60]
    open(args.report, "w").write("\n".join(linhas) + "\n")
    print("\n".join(linhas))


if __name__ == "__main__":
    main()
