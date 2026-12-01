#!/usr/bin/env python3
"""Baixa genomas de referencia do NCBI por taxon, para ANI e filogenomica.

Usa a API datasets v2 do NCBI para listar montagens e o FTP para baixar.
Prioriza montagens marcadas como reference/representative e, entre as demais,
as de melhor contiguidade (maior N50 de scaffold).

Uso:
    python3 scripts/fetch_reference_genomes.py \\
        --taxon Metschnikowia --n 5 --outdir data/referencias/metschnikowia
"""

import argparse
import json
import os
import re
import sys
import urllib.request
from pathlib import Path

API = "https://api.ncbi.nlm.nih.gov/datasets/v2alpha"


def get(url):
    req = urllib.request.Request(url, headers={"Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.load(r)


def listar(taxon, limite):
    """Montagens do taxon, ordenadas por prioridade de qualidade."""
    url = (f"{API}/genome/taxon/{urllib.parse.quote(taxon)}/dataset_report"
           f"?page_size=200")
    try:
        d = get(url)
    except Exception as e:
        raise SystemExit(f"[ERRO] consulta ao NCBI falhou: {e}")
    reports = d.get("reports") or []
    if not reports:
        raise SystemExit(f"[ERRO] nenhuma montagem para o taxon '{taxon}'")

    def chave(r):
        ai = r.get("assembly_info") or {}
        refcat = ai.get("refseq_category") or ""
        prio = 0 if refcat else 1   # reference/representative primeiro
        stats = r.get("assembly_stats") or {}
        n50 = int(stats.get("scaffold_n50") or 0)
        return (prio, -n50)

    reports.sort(key=chave)
    return reports[:limite]


def ftp_url(acc, nome):
    """Monta a URL do FTP a partir do accession (GCF_000146045.2 -> .../000/146/045/)."""
    pref, resto = acc.split("_", 1)
    num = resto.split(".")[0]
    partes = "/".join(num[i:i+3] for i in range(0, len(num), 3))
    base = f"https://ftp.ncbi.nlm.nih.gov/genomes/all/{pref}/{partes}/{acc}_{nome}"
    return f"{base}/{acc}_{nome}_genomic.fna.gz"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--taxon", required=True)
    ap.add_argument("--n", type=int, default=5)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--lista", help="TSV de saida com o que foi baixado")
    args = ap.parse_args()

    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    reports = listar(args.taxon, args.n)

    linhas = ["accession\torganismo\tn50_scaffold\tcategoria\tarquivo"]
    print(f"[INFO] taxon '{args.taxon}': {len(reports)} montagens selecionadas")
    for r in reports:
        acc = r.get("accession")
        org = ((r.get("organism") or {}).get("organism_name") or "?")
        ai = r.get("assembly_info") or {}
        nome = ai.get("assembly_name", "").replace(" ", "_")
        cat = ai.get("refseq_category") or "-"
        n50 = (r.get("assembly_stats") or {}).get("scaffold_n50") or 0
        safe = re.sub(r"[^A-Za-z0-9]+", "_", org).strip("_")
        destino = out / f"{safe}__{acc}.fna.gz"

        if destino.exists() and destino.stat().st_size > 1000:
            print(f"  [SKIP] {org} ({acc}) ja presente")
        else:
            url = ftp_url(acc, nome)
            print(f"  [GET ] {org} ({acc}) n50={n50}")
            try:
                urllib.request.urlretrieve(url, destino)
            except Exception as e:
                print(f"         FALHOU: {e}", file=sys.stderr)
                destino.unlink(missing_ok=True)
                continue
        linhas.append(f"{acc}\t{org}\t{n50}\t{cat}\t{destino.name}")

    if args.lista:
        Path(args.lista).parent.mkdir(parents=True, exist_ok=True)
        Path(args.lista).write_text("\n".join(linhas) + "\n")
    print(f"[OK] {len(linhas)-1} genomas em {out}")


if __name__ == "__main__":
    import urllib.parse
    main()
