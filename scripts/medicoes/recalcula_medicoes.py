#!/usr/bin/env python3
"""Recalcula as medicoes citadas nos relatorios, a partir dos dados.

POR QUE EXISTE: nove numeros relatados ao longo do projeto foram calculados com
scripts descartaveis. Os numeros ficaram nos documentos, os dados de entrada
ficaram versionados, mas o CALCULO nao - logo eram confiaveis apenas por
confianca. Este script fecha isso: cada numero passa a ter um comando.

Cada medicao declara os arquivos de que precisa e e' PULADA com mensagem
explicita quando eles faltam, em vez de falhar a execucao inteira. Varias
dependem de saidas da pipeline, que vivem em results/ e nao sao versionadas -
rodar na maquina onde a pipeline rodou e' o caso normal.

As saidas vao para provenance/medicoes/, que E' versionado. Assim os numeros
sobrevivem mesmo quando results/ for apagado.

Uso:
    python3 scripts/medicoes/recalcula_medicoes.py --out provenance/medicoes
    python3 scripts/medicoes/recalcula_medicoes.py --out <dir> --apenas tRNA,gCF
"""
import argparse
import csv
import glob
import hashlib
import math
import os
import re
import sys
from collections import Counter, defaultdict

# ------------------------------------------------------------------ utilidades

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


TOK = re.compile(r"\(|\)|,|;|:[^(),;]+|[^(),;:]+")


class No:
    __slots__ = ("f", "nome", "lab", "pai")
    def __init__(s):
        s.f, s.nome, s.lab, s.pai = [], None, None, None


def parse_newick(txt):
    raiz = No(); cur = raiz
    for t in TOK.findall(txt):
        if t == "(":
            n = No(); n.pai = cur; cur.f.append(n); cur = n
        elif t == ",":
            n = No(); n.pai = cur.pai; cur.pai.f.append(n); cur = n
        elif t == ")":
            cur = cur.pai
        elif t == ";":
            break
        elif t.startswith(":"):
            pass
        else:
            if cur.f:
                cur.lab = t
            else:
                cur.nome = t
    return raiz


def folhas(n):
    return [n.nome] if not n.f else [x for f in n.f for x in folhas(f)]


def bipart(nw):
    """Biparticoes de uma arvore -> {frozenset(lado menor): rotulo}."""
    r = parse_newick(nw)
    todos = []
    def anda(n):
        todos.append(n)
        for f in n.f:
            anda(f)
    anda(r)
    tx = frozenset(folhas(r))
    out = {}
    for n in todos:
        if not n.f or n.pai is None:
            continue
        s = frozenset(folhas(n))
        if 1 < len(s) < len(tx) - 1:
            menor = min(s, tx - s, key=lambda z: (len(z), sorted(z)))
            out[frozenset(menor)] = n.lab
    return out, tx


# -------------------------------------------------------------- as 9 medicoes

MEDICOES = {}


def medicao(nome, descricao, precisa):
    def deco(fn):
        MEDICOES[nome] = {"fn": fn, "desc": descricao, "precisa": precisa}
        return fn
    return deco


@medicao("bipart", "Congruencia topologica concatenada x ASTRAL",
         ["provenance/filogenomica/arvore_concatenada_oficial.treefile",
          "provenance/filogenomica/arvore_astral.treefile"])
def m_bipart(p, out):
    con, tx1 = bipart(open(p[0]).read())
    ast, tx2 = bipart(open(p[1]).read())
    comuns = set(con) & set(ast)
    with open(f"{out}/bipartições.tsv", "w") as fh:
        fh.write("lado_menor\tsuporte_concatenada\tpresente_no_astral\n")
        for k in sorted(con, key=lambda z: (len(z), sorted(z))):
            fh.write(f"{','.join(sorted(k))}\t{con[k]}\t{'sim' if k in ast else 'nao'}\n")
    return {
        "taxons_identicos": tx1 == tx2,
        "biparticoes_concatenada": len(con),
        "biparticoes_astral": len(ast),
        "compartilhadas": len(comuns),
        "so_na_concatenada": len(set(con) - set(ast)),
        "so_no_astral": len(set(ast) - set(con)),
    }


@medicao("gCF", "Concordancia de genes por ramo (gCF/sCF)",
         ["provenance/filogenomica/arvore_concordancia.treefile"])
def m_gcf(p, out):
    r = parse_newick(open(p[0]).read())
    todos = []
    def anda(n):
        todos.append(n)
        for f in n.f:
            anda(f)
    anda(r)
    linhas = []
    for n in todos:
        if not n.f or not n.lab:
            continue
        try:
            g, s = [float(x) for x in n.lab.split("/")]
        except ValueError:
            continue
        fs = sorted(folhas(n))
        linhas.append((g, s, fs))
    linhas.sort()
    with open(f"{out}/concordancia_por_ramo.tsv", "w") as fh:
        fh.write("gCF\tsCF\tn_taxons\tcontem_R0003\tclado\n")
        for g, s, fs in linhas:
            tem = any("R0003" in x for x in fs)
            fh.write(f"{g}\t{s}\t{len(fs)}\t{'sim' if tem else 'nao'}\t{','.join(fs)}\n")
    gs = [g for g, _, _ in linhas]
    r0003 = [(g, fs) for g, _, fs in linhas if any("R0003" in x for x in fs)]
    return {
        "ramos": len(gs),
        "gCF_min": min(gs), "gCF_mediana": sorted(gs)[len(gs) // 2], "gCF_max": max(gs),
        "gCF_do_menor_clado_com_R0003": min(r0003, key=lambda z: len(z[1]))[0] if r0003 else None,
    }


@medicao("tRNA", "Codigo genetico: escore Leu x Ser do tRNA de anticodon CAG",
         ["provenance/codigo_genetico/trna_cag_isotipo.tsv"])
def m_trna(p, out):
    rows = list(csv.DictReader(open(p[0]), delimiter="\t"))
    res = {}
    with open(f"{out}/codigo_genetico.tsv", "w") as fh:
        fh.write("amostra\tescore_Leu\tescore_Ser\tvencedor\ttabela\n")
        for r in rows:
            try:
                leu, ser = float(r["escore_Leu"]), float(r["escore_Ser"])
            except (KeyError, ValueError):
                continue
            cugser = ser > leu
            venc = "Ser (CUG-Ser1)" if cugser else "Leu (codigo padrao)"
            tab = 12 if cugser else 1
            res[r["amostra"]] = f"Leu {leu} / Ser {ser} -> {venc} -> tabela {tab}"
            fh.write(f"{r['amostra']}\t{leu}\t{ser}\t{venc}\t{tab}\n")
    return {"tRNAs_com_anticodon_CAG": len(res), **res}


@medicao("traducao", "Exposicao do SF104 entre as tabelas 1 e 12",
         ["results/03_annotation/SF104/SF104.proteins.fa"])
def m_traducao(p, out):
    interno = glob.glob("results/03_annotation/SF104/03_predict/predict_results/*.proteins.fa")
    if not interno:
        raise FileNotFoundError("proteoma interno do funannotate (tabela 1)")
    a, b = ler_fasta(interno[0]), ler_fasta(p[0])
    tot = dif = nprot = 0
    por_prot = []
    for k in a:
        x, y = a[k], b.get(k, "")
        if len(x) != len(y):
            continue
        d = sum(1 for u, v in zip(x, y) if u != v)
        tot += len(x); dif += d
        if d:
            nprot += 1; por_prot.append(d)
    por_prot.sort()
    with open(f"{out}/traducao_SF104.tsv", "w") as fh:
        fh.write("metrica\tvalor\n")
        for k, v in (("proteinas", len(a)), ("proteinas_que_diferem", nprot),
                     ("residuos", tot), ("residuos_que_diferem", dif)):
            fh.write(f"{k}\t{v}\n")
    return {
        "proteinas": len(a),
        "proteinas_que_diferem": nprot,
        "pct_proteinas": round(100 * nprot / len(a), 1),
        "residuos": tot,
        "residuos_que_diferem": dif,
        "pct_residuos": round(100 * dif / tot, 3),
        "CUGs_mediana_por_proteina_afetada": por_prot[len(por_prot) // 2] if por_prot else 0,
    }


@medicao("genes_contaminantes", "Genes anotados em contig contaminante", [])
def m_genes_cont(p, out):
    res = {}
    linhas = []
    for S in ("SF104", "SF118", "SF072", "SF109"):
        srt = f"results/03_annotation/{S}/01_sorted.fasta"
        rem = f"results/08_descontaminacao/{S}_removidos.fasta"
        gff = f"results/03_annotation/{S}/{S}.gff3"
        if not all(os.path.exists(x) for x in (srt, rem, gff)):
            continue
        # o funannotate RENOMEIA os contigs; o cruzamento e' por hash da sequencia
        h_rem = {hashlib.md5(v.upper().encode()).hexdigest() for v in ler_fasta(rem).values()}
        sortd = ler_fasta(srt)
        cont = {k for k, v in sortd.items()
                if hashlib.md5(v.upper().encode()).hexdigest() in h_rem}
        genes = Counter()
        for l in open(gff):
            if l.startswith("#"):
                continue
            c = l.split("\t")
            if len(c) >= 9 and c[2] == "gene":
                genes[c[0]] += 1
        t = sum(genes.values())
        g = sum(n for k, n in genes.items() if k in cont)
        res[S] = f"{g}/{t} genes ({100*g/t if t else 0:.1f}%) em {len(cont)} contigs contaminantes"
        linhas.append((S, len(sortd), len(cont), t, g))
    with open(f"{out}/genes_em_contig_contaminante.tsv", "w") as fh:
        fh.write("amostra\tcontigs\tcontigs_contaminantes\tgenes\tgenes_contaminantes\n")
        for r in linhas:
            fh.write("\t".join(str(x) for x in r) + "\n")
    if not res:
        raise FileNotFoundError("montagens ordenadas / removidos / GFF")
    return res


@medicao("via_metanol", "Via de utilizacao de metanol por amostra",
         ["provenance/anotacao/via_metanol_SF109.tsv"])
def m_metanol(p, out):
    res = {}
    linhas = []
    for S in ("SF109", "SF104", "SF118"):
        f = f"provenance/anotacao/via_metanol_{S}.tsv"
        if not os.path.exists(f):
            continue
        melhor = {}
        for l in open(f):
            c = l.rstrip("\n").split("\t")
            if len(c) < 8:
                continue
            gene = c[0].split("__")[0]
            bits = float(c[7])
            if gene not in melhor or bits > melhor[gene][1]:
                melhor[gene] = (float(c[2]), bits, c[1])
        for g, (pid, _, hit) in sorted(melhor.items()):
            linhas.append((S, g, f"{pid:.1f}", hit))
        res[S] = (f"{len(melhor)}/7 enzimas; AOX "
                  + ("presente %.1f%%" % melhor["AOX_alcool_oxidase"][0]
                     if "AOX_alcool_oxidase" in melhor else "AUSENTE"))
    with open(f"{out}/via_metanol.tsv", "w") as fh:
        fh.write("amostra\tenzima\tpct_identidade\tmelhor_hit\n")
        for r in linhas:
            fh.write("\t".join(r) + "\n")
    if not res:
        raise FileNotFoundError("tabelas de BLAST da via de metanol")
    return res


@medicao("estratos_cobertura", "Estratos de cobertura de SF072",
         ["results/02_assembly/SF072/final_assembly.fasta"])
def m_estratos(p, out):
    RE = re.compile(r"_cov_([0-9.]+)")
    tam, cov = {}, {}
    cur = None
    for l in open(p[0]):
        if l.startswith(">"):
            cur = l[1:].split()[0]
            m = RE.search(cur)
            cov[cur] = float(m.group(1)) if m else 0.0
            tam[cur] = 0
        elif cur:
            tam[cur] += len(l.strip())
    faixas = [(0, 1.5), (1.5, 6), (6, 20), (20, 35), (35, 60), (60, 1e9)]
    linhas, res = [], {}
    for lo, hi in faixas:
        sel = [c for c in tam if lo <= cov[c] < hi]
        if not sel:
            continue
        g1 = [c for c in sel if tam[c] >= 1000]
        rot = f"{lo}-{hi}x" if hi < 1e9 else f">{lo}x"
        linhas.append((rot, len(sel), sum(tam[c] for c in sel), len(g1),
                       sum(tam[c] for c in g1)))
        res[rot] = f"{len(sel)} contigs, {sum(tam[c] for c in sel):,} nt"
    with open(f"{out}/estratos_cobertura_SF072.tsv", "w") as fh:
        fh.write("faixa\tcontigs\tbases\tcontigs_1kb\tbases_1kb\n")
        for r in linhas:
            fh.write("\t".join(str(x) for x in r) + "\n")
    return res


@medicao("painel", "Cobertura do painel de material-tipo",
         ["data/marcadores_tipo/painel_norm/painel_normalizado.tsv"])
def m_painel(p, out):
    rows = list(csv.DictReader(open(p[0]), delimiter="\t"))
    por_mk = defaultdict(set); tipo = defaultdict(set)
    for r in rows:
        por_mk[r["marcador"]].add(r["especie"])
        if r["classe"] == "tipo":
            tipo[r["marcador"]].add(r["especie"])
    with open(f"{out}/painel_cobertura.tsv", "w") as fh:
        fh.write("marcador\tespecies\tde_material_tipo\n")
        for mk in por_mk:
            fh.write(f"{mk}\t{len(por_mk[mk])}\t{len(tipo[mk])}\n")
    todas = set().union(*por_mk.values())
    return {"especies_distintas": len(todas),
            **{mk: f"{len(por_mk[mk])} ({len(tipo[mk])} de tipo)" for mk in sorted(por_mk)}}


@medicao("decomposicao_NM", "Decomposicao do NM: substituicao x indel x gap de scaffold",
         ["results/07_hibridacao/reconciliacao/limpo.paf"])
def m_nm(p, out):
    RE = re.compile(r"([:*+-])([0-9]+|[A-Za-z]+)")
    sub = ins_ev = del_ev = ins_bp = del_bp = n_bp = aln = nm_tot = 0
    for l in open(p[0]):
        c = l.rstrip("\n").split("\t")
        if len(c) < 12 or int(c[10]) < 20000:
            continue
        aln += int(c[10])
        nm_tot += next((int(x[5:]) for x in c[12:] if x.startswith("NM:i:")), 0)
        cs = next((x[5:] for x in c[12:] if x.startswith("cs:Z:")), "")
        for op, val in RE.findall(cs):
            if op == "*":
                sub += 1
            elif op == "+":
                ins_ev += 1; ins_bp += len(val); n_bp += val.lower().count("n")
            elif op == "-":
                del_ev += 1; del_bp += len(val); n_bp += val.lower().count("n")
    with open(f"{out}/decomposicao_NM.tsv", "w") as fh:
        fh.write("componente\tvalor\n")
        for k, v in (("alinhado_nt", aln), ("NM_somado", nm_tot),
                     ("substituicoes", sub), ("insercoes_eventos", ins_ev),
                     ("insercoes_bp", ins_bp), ("delecoes_eventos", del_ev),
                     ("delecoes_bp", del_bp), ("bases_de_indel_que_sao_n", n_bp)):
            fh.write(f"{k}\t{v}\n")
    ibp = ins_bp + del_bp
    return {"alinhado_nt": aln, "NM_somado": nm_tot, "substituicoes": sub,
            "pct_substituicao": round(100 * sub / aln, 5) if aln else 0,
            "indels_eventos": ins_ev + del_ev, "indels_bp": ibp,
            "pct_de_indel_que_e_gap_de_scaffold": round(100 * n_bp / ibp, 1) if ibp else 0}


# ------------------------------------------------------------------------ main

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default="provenance/medicoes")
    ap.add_argument("--apenas", help="subconjunto separado por virgula")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    quais = ([q.strip() for q in args.apenas.split(",")] if args.apenas
             else list(MEDICOES))
    L = ["# Medicoes recalculadas", "",
         "Gerado por `scripts/medicoes/recalcula_medicoes.py`. Cada numero dos",
         "relatorios tem aqui o seu calculo e o seu arquivo de dado.", ""]
    feitas = pulos = 0
    for nome in quais:
        cfg = MEDICOES.get(nome)
        if cfg is None:
            print(f"[AVISO] medicao desconhecida: {nome}", file=sys.stderr)
            continue
        faltam = [f for f in cfg["precisa"] if not os.path.exists(f)]
        L += [f"## {nome} — {cfg['desc']}", ""]
        if faltam:
            L += [f"**PULADA.** Faltam: `{'`, `'.join(faltam)}`", ""]
            print(f"[PULA] {nome}: falta {faltam[0]}", file=sys.stderr)
            pulos += 1
            continue
        try:
            res = cfg["fn"](cfg["precisa"], args.out)
        except Exception as exc:                        # noqa: BLE001
            L += [f"**FALHOU:** `{exc}`", ""]
            print(f"[FALHA] {nome}: {exc}", file=sys.stderr)
            pulos += 1
            continue
        L.append("| metrica | valor |")
        L.append("|---|---|")
        for k, v in res.items():
            L.append(f"| {k} | {v} |")
        L.append("")
        print(f"[OK]   {nome}", file=sys.stderr)
        feitas += 1

    L += ["---", "",
          f"{feitas} medicoes recalculadas, {pulos} puladas.", "",
          "Medicao pulada precisa de saida da pipeline que vive em `results/` e",
          "nao e' versionada - rodar na maquina onde a pipeline rodou."]
    open(f"{args.out}/MEDICOES.md", "w").write("\n".join(L) + "\n")
    print(f"\n{feitas} feitas, {pulos} puladas -> {args.out}/MEDICOES.md", file=sys.stderr)


if __name__ == "__main__":
    main()
