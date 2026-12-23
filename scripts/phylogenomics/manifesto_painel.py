#!/usr/bin/env python3
"""Registra de onde veio cada genoma dos paineis filogenomicos.

POR QUE EXISTE, E POR QUE SO AGORA
----------------------------------
Os paineis foram montados baixando genomas do NCBI, mas o **acesso de montagem**
(GCA_/GCF_) nao ficou registrado em lugar nenhum - so tres aparecem em
config.yaml, de 57 genomas. Sem eles nao da' para remontar os paineis: o rotulo
`REF_Isabelozyma_heimii` nao diz QUAL montagem daquela especie foi usada, e
varias tem mais de uma no NCBI, as vezes com versoes diferentes do mesmo GCA.

E' uma lacuna de reprodutibilidade que so se fecha ENQUANTO OS ARQUIVOS EXISTEM.
Depois que o servidor sair do ar, o rotulo vira um nome sem procedencia.

COMO RECUPERA
-------------
O primeiro cabecalho de cada FASTA traz o acesso da primeira SEQUENCIA
(`NC_012963.1`, `JAASFG010000001.1`...). O NCBI liga sequencia -> montagem pelo
elink, e dai sai o GCA/GCF, o nome do organismo e a cepa.

Grava tambem o **md5 do conteudo descompactado** e a contagem de contigs e bases.
Com isso da' para conferir que um download futuro e' bit a bit a mesma montagem -
reacesso pelo GCA nao garante isso sozinho, porque o NCBI pode substituir a
versao sob o mesmo numero (aconteceu com Isabelozyma gotoi, que tem .1 e .2).
"""
import argparse
import gzip
import hashlib
import os
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"


def eutils(endpoint, **params):
    params.setdefault("tool", "GenomasLBCM")
    params.setdefault("email", os.environ.get("NCBI_EMAIL",
                                              "paulorangelschreiner@gmail.com"))
    if os.environ.get("NCBI_API_KEY"):
        params["api_key"] = os.environ["NCBI_API_KEY"]
    url = f"{EUTILS}/{endpoint}?" + urllib.parse.urlencode(params)
    ultimo = None
    for tentativa in range(4):
        try:
            with urllib.request.urlopen(url, timeout=60) as fh:
                return fh.read().decode("utf-8", "replace")
        except Exception as exc:                      # noqa: BLE001
            ultimo = exc
            time.sleep(2 ** tentativa)
    raise RuntimeError(f"E-utilities falhou em {endpoint}: {ultimo}")


def primeiro_acesso(caminho):
    abrir = gzip.open if caminho.endswith(".gz") else open
    with abrir(caminho, "rt") as fh:
        for linha in fh:
            if linha.startswith(">"):
                return linha[1:].split()[0]
    return None


def resume_fasta(caminho):
    """md5 do conteudo descompactado, contagem de contigs e de bases."""
    h = hashlib.md5()
    contigs = bases = 0
    abrir = gzip.open if caminho.endswith(".gz") else open
    with abrir(caminho, "rb") as fh:
        for linha in fh:
            h.update(linha)
            if linha.startswith(b">"):
                contigs += 1
            else:
                bases += len(linha.strip())
    return h.hexdigest(), contigs, bases


def montagem_do_acesso(acesso):
    """acesso de sequencia -> (GCA/GCF, organismo, cepa). None se nao resolver."""
    xml = eutils("esearch.fcgi", db="nuccore", term=f"{acesso}[Accession]")
    ids = [e.text for e in ET.fromstring(xml).findall("./IdList/Id")]
    if not ids:
        return None
    time.sleep(0.4)
    # linkname EXPLICITO: sem ele o elink nao devolve LinkSetDb nenhum e o
    # acesso sai como NAO_RESOLVIDO para todos os 57 genomas - foi o que
    # aconteceu na primeira execucao.
    xml = eutils("elink.fcgi", dbfrom="nuccore", db="assembly", id=ids[0],
                 linkname="nuccore_assembly")
    alvo = [e.text for e in ET.fromstring(xml).findall(".//Link/Id")]
    if not alvo:
        return None
    time.sleep(0.4)
    xml = eutils("esummary.fcgi", db="assembly", id=alvo[0])
    def campo(nome):
        for linha in xml.split("<"):
            if linha.startswith(nome + ">"):
                return linha.split(">", 1)[1].replace("&amp;", "&").strip()
        return ""
    return campo("AssemblyAccession"), campo("Organism"), campo("Biosource")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raiz", required=True,
                    help="data/phylogenomics (com <clado>/genomes/*.fa.gz)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--sem-rede", action="store_true",
                    help="so md5/contagem, sem consultar o NCBI")
    args = ap.parse_args()

    linhas = []
    for clado in sorted(os.listdir(args.raiz)):
        gdir = os.path.join(args.raiz, clado, "genomes")
        if not os.path.isdir(gdir):
            continue
        for nome in sorted(os.listdir(gdir)):
            if not nome.endswith((".fa.gz", ".fna.gz", ".fa", ".fna")):
                continue
            caminho = os.path.join(gdir, nome)
            rotulo = nome.split(".fa")[0].split(".fna")[0]
            acesso_seq = primeiro_acesso(caminho)
            md5, contigs, bases = resume_fasta(caminho)
            gca = organismo = cepa = ""
            if not args.sem_rede and acesso_seq:
                try:
                    r = montagem_do_acesso(acesso_seq)
                    if r:
                        gca, organismo, cepa = r
                except Exception as exc:              # noqa: BLE001
                    print(f"  [aviso] {rotulo}: {exc}", file=sys.stderr)
            linhas.append({
                "clado": clado, "rotulo": rotulo,
                "acesso_montagem": gca or "NAO_RESOLVIDO",
                "organismo_ncbi": organismo, "cepa": cepa,
                "primeiro_acesso_seq": acesso_seq or "",
                "md5_descompactado": md5,
                "contigs": contigs, "bases": bases,
            })
            print(f"  {clado:<20} {rotulo:<52} {gca or '-':<18} {contigs:>5} contigs",
                  flush=True)

    campos = list(linhas[0].keys())
    with open(args.out, "w") as fh:
        fh.write("\t".join(campos) + "\n")
        for r in linhas:
            fh.write("\t".join(str(r[c]) for c in campos) + "\n")

    nao = [r for r in linhas if r["acesso_montagem"] == "NAO_RESOLVIDO"]
    dup = {}
    for r in linhas:
        dup.setdefault((r["clado"], r["md5_descompactado"]), []).append(r["rotulo"])
    repetidos = {k: v for k, v in dup.items() if len(v) > 1}

    print(f"\n{len(linhas)} genomas em {len(set(r['clado'] for r in linhas))} clados")
    print(f"acesso resolvido: {len(linhas) - len(nao)}/{len(linhas)}")
    if nao:
        print("NAO resolvidos (anotar a mao antes do servidor sair do ar):")
        for r in nao:
            print(f"  {r['clado']}/{r['rotulo']}  seq={r['primeiro_acesso_seq']}")
    if repetidos:
        print("\n[ATENCAO] md5 REPETIDO dentro do mesmo clado - duas pontas identicas "
              "na arvore seriam artefato:")
        for (c, _), rots in repetidos.items():
            print(f"  {c}: {', '.join(rots)}")
    else:
        print("sem md5 repetido dentro de clado nenhum")
    print(f"\n-> {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
