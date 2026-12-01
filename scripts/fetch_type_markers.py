#!/usr/bin/env python3
"""Coleta sequencias de marcadores de material-tipo no GenBank para um genero.

Monta o painel multi-locos usado para posicionar um genoma contra as especies
descritas. Prioriza sequencias marcadas pelo NCBI como derivadas de material-
tipo (filtro ``sequence_from_type``), porque sao as unicas que ancoram um nome
de especie; quando a especie nao tem tipo depositado para o marcador, registra
os candidatos nao-tipo em separado, nunca misturados.

Saida:
  <out>/<marcador>.tipo.fa        FASTA das sequencias de tipo
  <out>/<marcador>.naotipo.fa     FASTA das demais (segunda classe)
  <out>/painel_marcadores.tsv     inventario: especie x marcador x acesso
"""
import argparse
import os
import re
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

# Exclusao aplicada a TODOS os marcadores. A comparacao e' contra uma regiao
# GENOMICA do genoma montado; um mRNA processado e' a molecula errada e alinha
# cheio de gaps nos limites de exon. O filtro biomol_mrna e' o teste certo -
# e' tipo de molecula, nao palavra no titulo.
#
# Alem disso, "small subunit" no titulo tambem casa PROTEINA. O registro
# XM_014081673.1, "Mitochondrial ribosomal component of the small subunit
# (HPODL_02062), partial mRNA", entrou no painel de SSU mitocondrial como se
# fosse o rRNA: e' uma proteina mitorribossomal codificada no nucleo, outra
# molecula. Resultado: Ogataea parapolymorpha com ramo de 0,94 na arvore,
# contra mediana de 0,014.
EXCLUSAO_GLOBAL = ('NOT biomol_mrna[PROP] '
                   'NOT "ribosomal protein"[Title] '
                   'NOT "ribosomal component"[Title]')

# Os quatro marcadores do padrao multigene da literatura de Ogataea
# (Kurtzman & Robnett 2010; Naumov et al. 2018), mais o ITS, que e o unico
# que discriminou neste caso.
MARCADORES = {
    "LSU": {
        "termos": '("large subunit ribosomal RNA"[Title] OR 28S[Title] OR 26S[Title])',
        # Exclusao obrigatoria: registros de rDNA citam VARIOS marcadores no
        # titulo ("18S parcial; ITS1 e 5.8S completos; ITS2 parcial; 28S
        # parcial"), e a busca por titulo os trazia como se fossem LSU. Eram
        # 17 das 58 entradas, com identidade de 77-82% contra 97-99,7% das LSU
        # de verdade - divergencia de marcador errado, nao de taxonomia.
        # Nao se perde especie: quem so tem registro de ITS segue no painel de
        # ITS, onde pertence, e entra como gap na supermatriz.
        "nao_termos": '"internal transcribed spacer"[Title]',
        "slen": (250, 4000),
        "descricao": "LSU 26S/28S rRNA (contem o dominio D1/D2)",
    },
    "ITS": {
        "termos": '("internal transcribed spacer"[Title] OR ITS1[Title] OR ITS2[Title])',
        "slen": (300, 1400),
        "descricao": "ITS1 + 5.8S + ITS2",
    },
    "SSU": {
        "termos": '("small subunit ribosomal RNA"[Title] OR 18S[Title])',
        # Mesmo problema da LSU, e mais grave: um registro de ITS carrega
        # apenas o flanco parcial do 18S. Eram 15 das 53. Foi assim que
        # Ogataea cecidiorum ganhou um ramo de comprimento 0,555 na arvore,
        # quando todos os demais ficam entre 0,003 e 0,07.
        "nao_termos": '"internal transcribed spacer"[Title]',
        "slen": (400, 2500),
        "descricao": "SSU 18S rRNA nuclear",
    },
    "TEF1": {
        "termos": '("translation elongation factor"[Title] OR "elongation factor 1"[Title] '
                  'OR TEF1[Title] OR EF-1[Title] OR EF1[Title])',
        "slen": (200, 3000),
        "descricao": "fator de alongamento da traducao 1-alfa (EF-1a)",
    },
    "mtSSU": {
        "termos": '(mitochondrial[Title] AND ("small subunit"[Title] OR 16S[Title] '
                  'OR 12S[Title] OR SSU[Title]))',
        "slen": (200, 2500),
        "descricao": "SSU rRNA mitocondrial",
    },
}


def eutils(endpoint, **params):
    """Chamada a E-utilities com retentativa. Respeita o limite de 3 req/s."""
    params.setdefault("tool", "GenomasLBCM")
    params.setdefault("email", os.environ.get("NCBI_EMAIL", "paulorangelschreiner@gmail.com"))
    if os.environ.get("NCBI_API_KEY"):
        params["api_key"] = os.environ["NCBI_API_KEY"]
    url = f"{EUTILS}/{endpoint}?" + urllib.parse.urlencode(params)
    ultimo = None
    for tentativa in range(4):
        try:
            with urllib.request.urlopen(url, timeout=90) as fh:
                return fh.read().decode("utf-8", "replace")
        except Exception as exc:          # noqa: BLE001 - rede e flaky
            ultimo = exc
            time.sleep(2 ** tentativa)
    raise RuntimeError(f"E-utilities falhou em {endpoint}: {ultimo}")


def buscar(termo, retmax=5000):
    xml = eutils("esearch.fcgi", db="nuccore", term=termo, retmax=retmax)
    raiz = ET.fromstring(xml)
    return [e.text for e in raiz.findall("./IdList/Id")]


def resumir(uids, lote=200):
    """esummary em lotes -> lista de dicts com acesso, titulo, organismo, tamanho."""
    saida = []
    for i in range(0, len(uids), lote):
        xml = eutils("esummary.fcgi", db="nuccore", id=",".join(uids[i:i + lote]),
                     version="2.0")
        raiz = ET.fromstring(xml)
        for doc in raiz.iter("DocumentSummary"):
            def campo(nome):
                el = doc.find(nome)
                return el.text if el is not None and el.text else ""
            saida.append({
                "acesso": campo("AccessionVersion") or campo("Caption"),
                "titulo": campo("Title"),
                "organismo": campo("Organism"),
                "tamanho": int(campo("Slen") or 0),
            })
        time.sleep(0.4)
    return saida


def baixar_fasta(acessos, lote=100):
    partes = []
    for i in range(0, len(acessos), lote):
        partes.append(eutils("efetch.fcgi", db="nuccore", id=",".join(acessos[i:i + lote]),
                             rettype="fasta", retmode="text"))
        time.sleep(0.4)
    return "".join(partes)


RE_SP = re.compile(r"^([A-Z][a-z]+ [a-z-]+)")


def binomio(organismo):
    """Reduz o campo organismo ao binomio. 'Ogataea sp. X' vira 'Ogataea sp.'."""
    organismo = organismo.strip()
    if re.match(r"^[A-Z][a-z]+ (sp\.|cf\.|aff\.)", organismo):
        return " ".join(organismo.split()[:2])
    m = RE_SP.match(organismo)
    return m.group(1) if m else organismo


def melhor_por_especie(registros):
    """Uma sequencia por especie: a mais longa. Marcadores sao de copia unica e
    o criterio de comprimento maximiza as colunas informativas do alinhamento."""
    por_sp = {}
    for r in registros:
        sp = binomio(r["organismo"])
        if sp.endswith(("sp.", "cf.", "aff.")):
            continue                      # nao ancora nome; nao entra no painel
        atual = por_sp.get(sp)
        if atual is None or r["tamanho"] > atual["tamanho"]:
            por_sp[sp] = r
    return por_sp


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genero", default="Ogataea")
    ap.add_argument("--out", required=True)
    ap.add_argument("--marcadores", default=",".join(MARCADORES),
                    help="subconjunto separado por virgula")
    args = ap.parse_args()

    os.makedirs(args.out, exist_ok=True)
    quais = [m.strip() for m in args.marcadores.split(",") if m.strip()]
    linhas = []

    for nome in quais:
        cfg = MARCADORES[nome]
        lo, hi = cfg["slen"]
        base = (f'"{args.genero}"[Organism] AND {cfg["termos"]} '
                f'AND {lo}:{hi}[SLEN] {EXCLUSAO_GLOBAL}')
        if cfg.get("nao_termos"):
            base += f' NOT {cfg["nao_termos"]}'

        for classe, extra in (("tipo", " AND sequence_from_type[filter]"), ("naotipo", "")):
            uids = buscar(base + extra)
            registros = resumir(uids) if uids else []
            por_sp = melhor_por_especie(registros)

            if classe == "naotipo":
                # so interessa especie que NAO tem tipo para este marcador
                com_tipo = {l["especie"] for l in linhas
                            if l["marcador"] == nome and l["classe"] == "tipo"}
                por_sp = {k: v for k, v in por_sp.items() if k not in com_tipo}

            print(f"{nome:6s} {classe:7s} {len(uids):5d} registros -> "
                  f"{len(por_sp):3d} especies", file=sys.stderr)

            if not por_sp:
                continue
            acessos = [r["acesso"] for r in por_sp.values()]
            fasta = baixar_fasta(acessos)
            with open(os.path.join(args.out, f"{nome}.{classe}.fa"), "w") as fh:
                fh.write(fasta)
            for sp, r in sorted(por_sp.items()):
                linhas.append({"marcador": nome, "classe": classe, "especie": sp,
                               "acesso": r["acesso"], "tamanho": r["tamanho"],
                               "titulo": r["titulo"]})

    tsv = os.path.join(args.out, "painel_marcadores.tsv")
    with open(tsv, "w") as fh:
        fh.write("marcador\tclasse\tespecie\tacesso\ttamanho\ttitulo\n")
        for l in linhas:
            fh.write("{marcador}\t{classe}\t{especie}\t{acesso}\t{tamanho}\t{titulo}\n"
                     .format(**l))
    print(f"\n{len(linhas)} entradas -> {tsv}", file=sys.stderr)


if __name__ == "__main__":
    main()
