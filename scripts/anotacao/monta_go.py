#!/usr/bin/env python3
"""Monta as anotacoes de Gene Ontology a partir do eggNOG e do InterProScan.

POR QUE ESTE SCRIPT EXISTE
--------------------------
A coluna `GO Terms` da tabela do funannotate saiu ZERADA nas tres amostras,
mesmo depois de rodar eggNOG-mapper e InterProScan. Diagnostico, por eliminacao:

  1. O funannotate 1.8.9 **nao extrai GO de nenhuma das duas fontes**. Medido nos
     arquivos intermediarios: annotations.iprscan.txt vira so `db_xref` (18.964
     acessos IPR em SF104) e annotations.eggnog.txt vira `note` + `EC_number`. A
     coluna existe no formato de saida, mas esta versao nunca a preenche.

  2. O InterProScan so emite GO com a flag `--goterms`, que faltou na primeira
     execucao. Sem ela a coluna 14 do TSV sai "-" em todas as linhas, e o XML
     tambem nao traz nenhum <go-xref>.

  3. O eggNOG-mapper, esse SIM, trouxe GO - 4.022 proteinas em SF104, na coluna
     `GOs` do .emapper.annotations.

REFAZER O InterProScan COM --goterms CUSTARIA 4-10 h POR AMOSTRA, E NAO E'
PRECISO: o GO que o InterProScan reporta vem de um mapeamento IPR -> GO, e esse
mapeamento esta' em data/dbs/funannotate/interpro.xml (29.922 classificacoes GO),
que ja' temos. Mapear offline a partir dos acessos IPR que ja' foram detectados
da' o mesmo resultado, de graca.

A flag --goterms foi acrescentada a regra para execucoes futuras, mas as
amostras atuais nao precisam ser reprocessadas.

SAIDA
-----
  1. Tabela por proteina (GO, categoria, fonte) - serve para analise de
     enriquecimento, que e' o uso real do GO.
  2. Arquivo no formato `--annotations` do funannotate (GeneID, `go_terms`,
     GO:xxxxxxx), para o GO entrar na anotacao oficial e nos arquivos de
     submissao.

     TRES exigencias, cada uma descoberta por uma corrida que falhou em
     silencio ou tarde demais - ver os comentarios junto da escrita:
       - tipo go_function / go_process / go_component, conforme a categoria;
       - identificador do TRANSCRITO (com -T1), nao do gene;
       - valor no formato `nome do termo|id sem prefixo||IEA`.

A FONTE DE CADA TERMO E' REGISTRADA, de proposito. Termo vindo das duas fontes e'
evidencia mais forte que termo vindo de uma; somar tudo numa lista unica
destruiria essa distincao.
"""
import argparse
import csv
import gzip
import re
import sys
from collections import defaultdict

CATEGORIA_PARA_FEATURE = {
    "molecular_function": "go_function",
    "biological_process": "go_process",
    "cellular_component": "go_component",
}

RE_OBO_ID = re.compile(r"^id:\s+(GO:\d+)")
RE_OBO_NS = re.compile(r"^namespace:\s+(\w+)")

RE_IPR = re.compile(rb'<interpro id="(IPR\d+)"')
RE_GO = re.compile(rb'<classification id="(GO:\d+)" class_type="GO"')
RE_CAT = re.compile(rb"<category>(\w+)</category>")


def abre(caminho):
    return gzip.open(caminho, "rb") if caminho.endswith(".gz") else open(caminho, "rb")


def mapa_ipr_para_go(caminho):
    """IPR -> {GO: categoria}, lendo o interpro.xml em fluxo.

    Leitura por varredura de linha em vez de parser XML: o arquivo tem 284 MB e
    so precisamos de dois elementos. Carregar a arvore inteira gastaria alguns GB
    para devolver a mesma informacao.
    """
    mapa = defaultdict(dict)
    atual, go_pend = None, None
    with abre(caminho) as fh:
        for linha in fh:
            m = RE_IPR.search(linha)
            if m:
                atual = m.group(1).decode()
                go_pend = None
                continue
            m = RE_GO.search(linha)
            if m:
                go_pend = m.group(1).decode()
                continue
            if go_pend and atual:
                m = RE_CAT.search(linha)
                if m:
                    mapa[atual][go_pend] = m.group(1).decode()
                    go_pend = None
    return mapa


RE_OBO_NAME = re.compile(r"^name:\s+(.+)$")


def termos_do_obo(caminho):
    """GO -> (namespace, nome), lido do go.obo.

    O interpro.xml tambem traz categoria, mas SO para os termos que o InterPro
    usa. Na primeira versao deste script a categoria vinha dali, e 275.051 pares
    sairam como "desconhecida" - todos vindos do eggNOG, que usa o GO inteiro. O
    go.obo e' a ontologia completa e resolve todos.
    """
    saida, atual, nome = {}, None, None
    with open(caminho) as fh:
        for linha in fh:
            linha = linha.rstrip("\n")
            m = RE_OBO_ID.match(linha)
            if m:
                atual, nome = m.group(1), None
                continue
            if atual:
                m = RE_OBO_NAME.match(linha)
                if m:
                    nome = m.group(1)
                    continue
                m = RE_OBO_NS.match(linha)
                if m:
                    saida[atual] = (m.group(1), nome or atual)
                    atual = None
    return saida


def go_do_eggnog(caminho):
    """proteina -> conjunto de GO, da coluna 'GOs' do .emapper.annotations."""
    saida = defaultdict(set)
    with open(caminho) as fh:
        cabecalho = None
        for linha in fh:
            if linha.startswith("#query"):
                cabecalho = linha.lstrip("#").rstrip("\n").split("\t")
                continue
            if linha.startswith("#") or not linha.strip():
                continue
            if cabecalho is None:
                sys.exit(f"ERRO: {caminho} sem linha de cabecalho '#query'")
            campos = linha.rstrip("\n").split("\t")
            reg = dict(zip(cabecalho, campos))
            gos = (reg.get("GOs") or "-").strip()
            if gos and gos != "-":
                saida[reg["query"]].update(g for g in gos.split(",") if g.startswith("GO:"))
    return saida


def ipr_por_proteina(caminho_tsv):
    """proteina -> conjunto de acessos IPR, da coluna 12 do TSV do InterProScan."""
    saida = defaultdict(set)
    with open(caminho_tsv) as fh:
        for linha in fh:
            campos = linha.rstrip("\n").split("\t")
            if len(campos) > 11 and campos[11].startswith("IPR"):
                saida[campos[0]].add(campos[11])
    return saida


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--eggnog", required=True, help=".emapper.annotations")
    ap.add_argument("--iprscan-tsv", required=True, help="TSV do InterProScan")
    ap.add_argument("--interpro-xml", required=True,
                    help="interpro.xml do banco do funannotate (mapa IPR->GO)")
    ap.add_argument("--go-obo", required=True,
                    help="go.obo, para a categoria (namespace) de cada termo")
    ap.add_argument("--out-tabela", required=True, help="TSV por proteina")
    ap.add_argument("--out-annotations", required=True,
                    help="formato --annotations do funannotate")
    args = ap.parse_args()

    print("lendo o mapa IPR -> GO...", file=sys.stderr)
    mapa = mapa_ipr_para_go(args.interpro_xml)
    n_go = sum(len(v) for v in mapa.values())
    print(f"  {len(mapa)} entradas IPR com GO, {n_go} pares IPR-GO", file=sys.stderr)

    egg = go_do_eggnog(args.eggnog)
    iprs = ipr_por_proteina(args.iprscan_tsv)

    # proteina -> GO -> conjunto de fontes
    por_prot = defaultdict(lambda: defaultdict(set))
    for prot, gos in egg.items():
        for g in gos:
            por_prot[prot][g].add("eggnog")
    sem_mapa = set()
    for prot, acessos in iprs.items():
        for ipr in acessos:
            if ipr not in mapa:
                sem_mapa.add(ipr)
                continue
            for g in mapa[ipr]:
                por_prot[prot][g].add("interpro")

    # categoria E nome vem do go.obo (ontologia completa), nao do interpro.xml
    obo = termos_do_obo(args.go_obo)
    categoria = {k: v[0] for k, v in obo.items()}
    print(f"  {len(obo)} termos GO no go.obo", file=sys.stderr)

    linhas, sem_categoria = [], set()
    for prot in sorted(por_prot):
        for go in sorted(por_prot[prot]):
            cat = categoria.get(go)
            if cat is None:
                sem_categoria.add(go)
            linhas.append({
                "proteina": prot,
                "go": go,
                "categoria": cat or "desconhecida",
                "feature": CATEGORIA_PARA_FEATURE.get(cat, ""),
                "fontes": "+".join(sorted(por_prot[prot][go])),
            })

    with open(args.out_tabela, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["proteina", "go", "categoria",
                                           "feature", "fontes"], delimiter="\t")
        w.writeheader()
        w.writerows(linhas)

    # --- formato do funannotate ---------------------------------------------
    # SO os termos ancorados num dominio detectado NAQUELA proteina, ou seja, os
    # que vieram do InterPro (sozinho ou junto com o eggNOG).
    #
    # Por que os de eggNOG-SO ficam de fora: a coluna GOs do emapper traz o FECHO
    # ANCESTRAL propagado - ~93 termos por proteina, 372.405 pares so em SF104.
    # Isso e' correto para analise de enriquecimento, que espera o fecho, mas nao
    # e' anotacao direta: despejar 380 mil linhas no .gbk de submissao afirmaria
    # uma precisao que o dado nao tem.
    #
    # Eles NAO se perdem - seguem na tabela completa, que e' o entregavel de
    # analise, com a fonte registrada em cada linha.
    n_annot = 0
    with open(args.out_annotations, "w") as fh:
        for r in linhas:
            if not r["feature"] or "interpro" not in r["fontes"]:
                continue
            # DUAS exigencias que custaram uma corrida cada para descobrir:
            #
            # 1. ID DO TRANSCRITO, com o -T1. O updateTBL (library.py:2282) faz
            #    duas buscas no dicionario: pelo locusTag do gene, de onde
            #    escreve SO o 'product', e pelo ID do transcrito, de onde escreve
            #    TODA chave. Com o -T1 removido o GO caia no primeiro e sumia.
            #
            # 2. VALOR no formato 'nome|id_sem_prefixo||IEA'. O updateTBL escreve
            #    chave e valor literalmente, e depois o tbl2dict (library.py:2819)
            #    rele a linha fazendo split('|')[1] para recuperar o id. Com o
            #    valor 'GO:0030170' cru nao ha '|' e o funannotate estoura com
            #    IndexError DEPOIS de toda a anotacao pronta, ao converter para
            #    GenBank.
            nome = obo.get(r["go"], (None, r["go"]))[1]
            valor = f"{nome}|{r['go'].replace('GO:', '')}||IEA"
            fh.write(f"{r['proteina']}\t{r['feature']}\t{valor}\n")
            n_annot += 1

    # --- relatorio -----------------------------------------------------------
    so_egg = sum(1 for r in linhas if r["fontes"] == "eggnog")
    so_ipr = sum(1 for r in linhas if r["fontes"] == "interpro")
    ambos = sum(1 for r in linhas if r["fontes"] == "eggnog+interpro")
    prots = len(por_prot)

    print(f"\n  proteinas com ao menos um GO : {prots}")
    print(f"  pares proteina-GO            : {len(linhas)}")
    print(f"    so eggNOG                  : {so_egg}")
    print(f"    so InterPro                : {so_ipr}")
    print(f"    AMBOS (evidencia dupla)    : {ambos}")
    print(f"  linhas para o funannotate    : {n_annot}  "
          f"(so ancoradas em dominio InterPro)")
    for c in ("molecular_function", "biological_process", "cellular_component",
              "desconhecida"):
        n = sum(1 for r in linhas if r["categoria"] == c)
        if n:
            print(f"    {c:<22} {n}")
    if sem_mapa:
        print(f"\n  [nota] {len(sem_mapa)} acessos IPR sem GO no interpro.xml "
              f"(normal: nem toda entrada InterPro tem GO atribuido)")
    if sem_categoria:
        print(f"  [nota] {len(sem_categoria)} termos GO sem categoria conhecida "
              f"- ficam na tabela, fora do arquivo do funannotate")

    print(f"\n-> {args.out_tabela}\n-> {args.out_annotations}", file=sys.stderr)


if __name__ == "__main__":
    main()
