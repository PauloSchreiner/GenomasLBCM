#!/usr/bin/env python3
"""Extrai os barcodes taxonomicos classicos de levedura da montagem.

Entrada: a montagem (FASTA) + as predicoes de rRNA do barrnap (GFF).
Saida:
  - d1d2.fa : extremidade 5' da LSU (26S/28S). E' a regiao amplificada pelos
              primers NL1/NL4 e o marcador padrao para descricao de especie
              nova de levedura.
  - its.fa  : regiao entre o fim da SSU (18S) e o inicio da LSU, ou seja
              ITS1 + 5.8S + ITS2.
  - ssu.fa / lsu.fa : opcionais, as subunidades COMPLETAS como preditas.
              Servem para comparacao contra painel de material-tipo, onde o
              recorte precisa ser limitado ao marcador: regioes que se
              sobrepoem fazem uma referencia de ITS casar com alta cobertura
              dentro de uma suposta "regiao SSU", e o valor resultante parece
              valido sem ser.
  - report  : o que foi achado, em que contig, com que tamanho.

IMPORTANTE: o corte da D1/D2 e' POSICIONAL (primeiros N nt da LSU), nao
definido por primer. Serve para BLAST e para checagem rapida da posicao
taxonomica; para submissao formal confira os limites a mao.
"""

import argparse
import re
import sys
from pathlib import Path

COMPLEMENT = str.maketrans("ACGTNacgtnRYKMSWBDHVrykmswbdhv",
                           "TGCANtgcanYRMKSWVHDByrmkswvhdb")


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def read_fasta(path):
    """Devolve {id: sequencia}. O id e' o primeiro token do header."""
    seqs, cur, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None:
                    seqs[cur] = "".join(buf)
                cur = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
    if cur is not None:
        seqs[cur] = "".join(buf)
    return seqs


def parse_barrnap_gff(path):
    """Extrai features de rRNA do GFF do barrnap.

    O barrnap grava o nome no atributo Name= (ex. Name=28S_rRNA) e usa
    'product' para a descricao. Normaliza para SSU / LSU / 5_8S.
    """
    feats = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            contig, start, end, strand, attrs = f[0], int(f[3]), int(f[4]), f[6], f[8]
            m = re.search(r"Name=([^;]+)", attrs)
            name = m.group(1) if m else "?"
            if "28S" in name or "26S" in name or "LSU" in name.upper():
                kind = "LSU"
            elif "18S" in name or "SSU" in name.upper():
                kind = "SSU"
            elif "5.8S" in name or "5_8S" in name:
                kind = "5_8S"
            else:
                kind = name
            feats.append({"contig": contig, "start": start, "end": end,
                          "strand": strand, "name": name, "kind": kind,
                          "len": end - start + 1})
    return feats


def best(feats, kind):
    """Melhor feature de um tipo = a mais longa (predicao mais completa)."""
    cands = [f for f in feats if f["kind"] == kind]
    return max(cands, key=lambda f: f["len"]) if cands else None


def melhor_par_rdna(feats, gap_min=100, gap_max=2000):
    """SSU e LSU no MESMO contig - o que e' preciso para extrair o ITS.

    Escolher a SSU mais longa e a LSU mais longa SEPARADAMENTE quebra quando o
    array de rDNA fragmenta entre contigs: cada uma cai num contig diferente e o
    ITS fica inextraivel, ainda que exista inteiro num contig que contenha as
    duas pontas.

    Foi o que ocorreu em SF118: a SSU mais longa (1.283 nt) esta num contig,
    enquanto a LSU esta noutro que tambem carrega 128 nt de SSU na ponta e o ITS
    completo entre as duas. O ITS saiu com ZERO nt - silenciosamente, porque
    "nao ha SSU e LSU no mesmo contig" e' um motivo plausivel de falha.

    Devolve (ssu, lsu) do melhor contig que tenha as duas com espacamento
    compativel com um ITS, ou (None, None).
    """
    por_contig = {}
    for f in feats:
        if f["kind"] in ("SSU", "LSU"):
            por_contig.setdefault(f["contig"], []).append(f)
    melhores = []
    for contig, fs in por_contig.items():
        ssus = [f for f in fs if f["kind"] == "SSU"]
        lsus = [f for f in fs if f["kind"] == "LSU"]
        for a in ssus:
            for b in lsus:
                # o ITS fica ENTRE as duas, em qualquer ordem de coordenada
                gap = (b["start"] - a["end"] - 1 if b["start"] > a["end"]
                       else a["start"] - b["end"] - 1)
                if gap_min <= gap <= gap_max:
                    melhores.append((a["len"] + b["len"], gap, a, b))
    if not melhores:
        return None, None
    # desempate pelo maior total de rRNA predito: e' a predicao mais completa
    _, _, ssu, lsu = max(melhores, key=lambda z: z[0])
    return ssu, lsu


def slice_feature(seqs, feat):
    """Sequencia de uma feature, ja orientada no sentido do gene.

    Levanta KeyError/ValueError em vez de devolver string vazia: um registro
    FASTA vazio parece resultado e passaria batido no BLAST seguinte.
    """
    if feat["contig"] not in seqs:
        raise KeyError(
            f"contig '{feat['contig']}' do GFF nao existe na montagem - "
            f"o GFF e a montagem nao sao do mesmo arquivo?"
        )
    s = seqs[feat["contig"]]
    if feat["end"] > len(s):
        raise ValueError(
            f"feature {feat['name']} termina em {feat['end']} mas o contig "
            f"'{feat['contig']}' tem {len(s)} nt"
        )
    sub = s[feat["start"] - 1:feat["end"]]
    if not sub:
        raise ValueError(f"slice vazio para {feat['name']} em {feat['contig']}")
    return revcomp(sub) if feat["strand"] == "-" else sub


def extract_its(seqs, ssu, lsu, margem=0):
    """Extrai a regiao ITS (ITS1 + 5.8S + ITS2) entre a SSU e a LSU.

    Devolve (sequencia_ou_None, linhas_de_relatorio). Cada motivo de falha e'
    reportado explicitamente - nunca devolve string vazia passando por
    resultado, porque um registro FASTA vazio passaria batido no BLAST.
    """
    if lsu is None or ssu is None:
        falta = " e ".join(x for x, v in (("SSU/18S", ssu), ("LSU/26S", lsu))
                           if v is None)
        return None, [f"ITS   : NAO EXTRAIDO - falta {falta}."]

    if lsu["contig"] != ssu["contig"]:
        return None, [
            f"ITS   : NAO EXTRAIDO - SSU ({ssu['contig']}) e LSU "
            f"({lsu['contig']}) estao em contigs diferentes.",
            "        O cluster de rDNA ficou fragmentado na montagem."]

    if lsu["strand"] != ssu["strand"]:
        return None, ["ITS   : NAO EXTRAIDO - SSU e LSU em fitas opostas "
                      "(predicao inconsistente)."]

    contig_seq = seqs.get(lsu["contig"])
    if contig_seq is None:
        return None, [f"ITS   : NAO EXTRAIDO - contig '{lsu['contig']}' do GFF "
                      f"nao existe na montagem."]

    if ssu["strand"] == "+":
        lo, hi = ssu["end"], lsu["start"] - 1
    else:
        # na fita negativa a ordem dos genes no contig se inverte
        lo, hi = lsu["end"], ssu["start"] - 1

    if hi <= lo:
        return None, [f"ITS   : NAO EXTRAIDO - SSU e LSU se sobrepoem ou estao "
                      f"fora de ordem (span {lo}-{hi})."]
    if hi > len(contig_seq):
        return None, [f"ITS   : NAO EXTRAIDO - span {lo}-{hi} passa do fim do "
                      f"contig ({len(contig_seq)} nt)."]

    # Margem para dentro do rRNA flanqueador. Dois motivos: as fronteiras do HMM
    # do barrnap sangram para dentro do espacador, comprimindo o ITS aparente; e
    # os registros de ITS do GenBank quase sempre incluem 18S e 28S parciais,
    # porque os primers ITS1/ITS4 assentam dentro deles. Sem margem, a nossa
    # sequencia e a de referencia nao sao a mesma regiao.
    lo_m, hi_m = max(0, lo - margem), min(len(contig_seq), hi + margem)
    its = contig_seq[lo_m:hi_m]
    if ssu["strand"] == "-":
        its = revcomp(its)

    msgs = [f"ITS   : {len(its)} nt"
            + (f" (espacador {hi - lo} nt + {margem} nt de margem em cada ponta)"
               if margem else " (ITS1 + 5.8S + ITS2)"),
            f"        contig {lsu['contig']} fita {ssu['strand']} "
            f"span {lo_m + 1}-{hi_m}"]
    # ITS1+5.8S+ITS2 em levedura fica tipicamente entre 400 e 900 nt. Como o
    # 5.8S sozinho tem ~160 nt, um valor abaixo de 400 indica que as fronteiras
    # do HMM do barrnap invadiram o ITS - a sequencia serve para BLAST, mas nao
    # para deposito formal sem revisao manual dos limites. Medido no SF104: 330
    # nt, com LSU predita de 3149 nt contra ~3400 esperados.
    if (hi - lo) < 400:
        msgs.append(f"        AVISO: {len(its)} nt e' curto para ITS1+5.8S+ITS2")
        msgs.append("        (esperado 400-900). Provavelmente as fronteiras do")
        msgs.append("        barrnap invadiram o ITS - serve para BLAST, nao")
        msgs.append("        para deposito formal sem revisar os limites.")
    elif len(its) > 1200:
        msgs.append(f"        AVISO: {len(its)} nt e' longo para ITS de levedura;")
        msgs.append("        verifique se a predicao da SSU/LSU esta correta.")
    return its, msgs


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--assembly", required=True)
    ap.add_argument("--gff", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--out-d1d2", required=True)
    ap.add_argument("--out-its", required=True)
    ap.add_argument("--report", required=True)
    ap.add_argument("--out-ssu", help="FASTA da SSU (18S) completa, opcional")
    ap.add_argument("--out-lsu", help="FASTA da LSU (26S/28S) completa, opcional")
    ap.add_argument("--its-margem", type=int, default=0,
                    help="nt de rRNA flanqueador a incluir em cada ponta do ITS. "
                         "Os limites do barrnap sangram para dentro do espacador, "
                         "e os registros de ITS do GenBank incluem 18S e 28S "
                         "parciais - margem torna os dois comparaveis. "
                         "(default: 0)")
    ap.add_argument("--d1d2-length", type=int, default=600,
                    help="nt da extremidade 5' da LSU a extrair (default: 600)")
    args = ap.parse_args()

    seqs = read_fasta(args.assembly)
    feats = parse_barrnap_gff(args.gff)

    lines = [f"BARCODES TAXONOMICOS - {args.sample}", "=" * 46, ""]
    lines.append(f"Features de rRNA preditas pelo barrnap: {len(feats)}")
    for f in sorted(feats, key=lambda x: (-x["len"])):
        lines.append(f"  {f['kind']:6s} {f['name']:12s} {f['contig']}:"
                     f"{f['start']}-{f['end']}({f['strand']}) {f['len']} nt")
    lines.append("")

    lsu, ssu = best(feats, "LSU"), best(feats, "SSU")
    # Para o ITS, o que vale e' o par CO-LOCALIZADO, nao o mais longo de cada.
    ssu_par, lsu_par = melhor_par_rdna(feats)
    if ssu_par is not None and (ssu_par is not ssu or lsu_par is not lsu):
        lines.append(f"ITS   : usando o par SSU/LSU co-localizado em "
                     f"{ssu_par['contig']}, que nao e' o par das predicoes mais")
        lines.append("        longas - o array de rDNA esta fragmentado entre contigs.")

    # ---- D1/D2: extremidade 5' da LSU --------------------------------------
    with open(args.out_d1d2, "w") as fh:
        if lsu is None:
            lines.append("D1/D2 : NAO EXTRAIDO - nenhuma LSU (26S/28S) predita.")
            lines.append("        Causa comum: montagem colapsou o cluster de rDNA")
            lines.append("        (regiao altamente repetitiva) ou cobertura baixa.")
        else:
            try:
                full = slice_feature(seqs, lsu)
            except (KeyError, ValueError) as e:
                full = ""
                lines.append(f"D1/D2 : NAO EXTRAIDO - {e}")
            d1d2 = full[:args.d1d2_length]
        if lsu is not None and full:
            fh.write(f">{args.sample}_D1D2 source={lsu['contig']}:"
                     f"{lsu['start']}-{lsu['end']}({lsu['strand']}) "
                     f"lsu_len={len(full)} extracted={len(d1d2)}nt\n")
            for i in range(0, len(d1d2), 70):
                fh.write(d1d2[i:i + 70] + "\n")
            lines.append(f"D1/D2 : {len(d1d2)} nt (de uma LSU de {len(full)} nt)")
            lines.append(f"        contig {lsu['contig']} fita {lsu['strand']}")
            if len(full) < args.d1d2_length:
                lines.append("        AVISO: LSU predita menor que o corte pedido;")
                lines.append("        a predicao provavelmente esta truncada.")

    # ---- ITS: entre o fim da SSU e o inicio da LSU -------------------------
    its, its_msgs = extract_its(seqs, ssu_par or ssu, lsu_par or lsu,
                                margem=args.its_margem)
    lines += its_msgs
    with open(args.out_its, "w") as fh:
        if its:
            fh.write(f">{args.sample}_ITS len={len(its)}nt\n")
            for i in range(0, len(its), 70):
                fh.write(its[i:i + 70] + "\n")

    # ---- subunidades completas (opcionais) ---------------------------------
    for feat, destino, nome in ((ssu, args.out_ssu, "SSU"), (lsu, args.out_lsu, "LSU")):
        if not destino:
            continue
        if feat is None:
            lines.append(f"{nome:6s}: NAO EXTRAIDO - nenhuma predicao do barrnap.")
            open(destino, "w").close()
            continue
        try:
            sub = slice_feature(seqs, feat)
        except (KeyError, ValueError) as e:
            lines.append(f"{nome:6s}: NAO EXTRAIDO - {e}")
            open(destino, "w").close()
            continue
        with open(destino, "w") as fh:
            fh.write(f">{args.sample}_{nome} source={feat['contig']}:"
                     f"{feat['start']}-{feat['end']}({feat['strand']}) "
                     f"len={len(sub)}nt\n")
            for i in range(0, len(sub), 70):
                fh.write(sub[i:i + 70] + "\n")
        lines.append(f"{nome:6s}: {len(sub)} nt em {feat['contig']} "
                     f"fita {feat['strand']}")

    lines += ["", "Proximo passo: BLAST contra o NCBI nt, ou contra a base do",
              "CBS/Westerdijk, para confirmar a posicao taxonomica.", "=" * 46]
    Path(args.report).write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
