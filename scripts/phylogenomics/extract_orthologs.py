#!/usr/bin/env python3
"""Extrai ortologos BUSCO single-copy compartilhados e monta uma matriz por gene.

Entrada: um diretorio de resultado BUSCO por taxon (todos rodados contra a MESMA
lineage - ver nota em phylogenomics.smk sobre por que isso e' obrigatorio).
Saida:   um FASTA por gene BUSCO, com um header por taxon, pronto para alinhar.

Dois filtros, nessa ordem:
  1. completude do taxon  - genoma com BUSCO baixo entra com muitos genes
     faltando e derruba a ocupancia da matriz inteira; melhor excluir o taxon.
  2. ocupancia do gene    - gene presente em poucos taxons gera coluna quase
     vazia na supermatriz e ramo sem suporte na arvore por gene.

Apenas proteina (.faa): BUSCO 6 usa miniprot e nao exporta mais .fna nas
sequencias single-copy, so .faa + .gff.
"""

import argparse
import os
import re
import sys
from collections import defaultdict
from pathlib import Path


def find_single_copy_dir(busco_dir):
    """Localiza run_<lineage>/busco_sequences/single_copy_busco_sequences."""
    hits = sorted(Path(busco_dir).glob("run_*/busco_sequences/single_copy_busco_sequences"))
    if not hits:
        return None
    if len(hits) > 1:
        # mais de uma lineage no mesmo diretorio: ambiguo, nao adivinhar
        raise SystemExit(
            f"[ERRO] {busco_dir} tem {len(hits)} runs de lineage diferentes:\n  "
            + "\n  ".join(str(h) for h in hits)
            + "\n[DICA] rode o BUSCO da filogenomica num diretorio limpo por clado."
        )
    return hits[0]


def read_completeness(busco_dir):
    """Le a completude (C:) do short_summary. Devolve None se nao achar."""
    for summary in sorted(Path(busco_dir).glob("short_summary.specific.*.txt")):
        with open(summary) as fh:
            for line in fh:
                if "C:" in line and "%" in line:
                    m = re.search(r"C:([\d.]+)%", line)
                    if m:
                        return float(m.group(1))
    return None


def read_fasta_single(path):
    """Le um FASTA de sequencia unica e devolve so a sequencia (sem header)."""
    seq = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                continue
            seq.append(line.strip())
    return "".join(seq)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--busco-dir", nargs="+", required=True,
                    help="diretorios de resultado BUSCO, um por taxon")
    ap.add_argument("--out-dir", required=True,
                    help="destino dos FASTAs por gene")
    ap.add_argument("--min-taxa", type=int, default=4,
                    help="gene so entra se presente em >= N taxons (default: 4)")
    ap.add_argument("--min-completeness", type=float, default=50.0,
                    help="taxon excluido se BUSCO C%% < este valor (default: 50)")
    ap.add_argument("--gene-report", help="TSV com ocupancia por gene")
    ap.add_argument("--taxon-report", help="TSV com status por taxon")
    args = ap.parse_args()

    # ---- filtro 1: completude por taxon -------------------------------------
    kept, dropped = [], []
    for d in args.busco_dir:
        taxon = Path(d).name
        comp = read_completeness(d)
        if comp is None:
            dropped.append((taxon, "N/A", "sem short_summary legivel"))
            continue
        if comp < args.min_completeness:
            dropped.append((taxon, f"{comp:.1f}", f"completude < {args.min_completeness}"))
            continue
        kept.append((taxon, d, comp))

    if args.taxon_report:
        Path(args.taxon_report).parent.mkdir(parents=True, exist_ok=True)
        with open(args.taxon_report, "w") as fh:
            fh.write("taxon\tbusco_completeness_pct\tstatus\tmotivo\n")
            for t, d, c in kept:
                fh.write(f"{t}\t{c:.1f}\tINCLUIDO\t-\n")
            for t, c, why in dropped:
                fh.write(f"{t}\t{c}\tEXCLUIDO\t{why}\n")

    for t, c, why in dropped:
        print(f"[AVISO] taxon excluido: {t} (C={c}%) - {why}", file=sys.stderr)

    if len(kept) < args.min_taxa:
        raise SystemExit(
            f"[ERRO] so {len(kept)} taxons passaram o filtro de completude, "
            f"mas --min-taxa={args.min_taxa}.\n"
            f"[DICA] baixe --min-completeness ou inclua mais genomas de referencia."
        )

    # ---- coleta dos ortologos ----------------------------------------------
    # gene_id -> {taxon: sequencia}
    genes = defaultdict(dict)
    for taxon, d, _comp in kept:
        sc_dir = find_single_copy_dir(d)
        if sc_dir is None:
            print(f"[AVISO] {taxon}: single_copy_busco_sequences ausente, ignorado",
                  file=sys.stderr)
            continue
        for faa in sc_dir.glob("*.faa"):
            gene_id = faa.stem
            seq = read_fasta_single(faa)
            if seq:
                genes[gene_id][taxon] = seq

    # ---- filtro 2: ocupancia por gene --------------------------------------
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    n_written = 0
    rows = []
    for gene_id, per_taxon in sorted(genes.items()):
        n = len(per_taxon)
        ok = n >= args.min_taxa
        rows.append((gene_id, n, "USADO" if ok else "DESCARTADO",
                     ",".join(sorted(per_taxon))))
        if not ok:
            continue
        with open(out_dir / f"{gene_id}.faa", "w") as fh:
            for taxon in sorted(per_taxon):
                fh.write(f">{taxon}\n{per_taxon[taxon]}\n")
        n_written += 1

    if args.gene_report:
        Path(args.gene_report).parent.mkdir(parents=True, exist_ok=True)
        with open(args.gene_report, "w") as fh:
            fh.write("busco_id\tn_taxa\tstatus\ttaxa\n")
            for r in rows:
                fh.write("\t".join(map(str, r)) + "\n")

    n_taxa = len(kept)
    print(f"[OK] taxons incluidos : {n_taxa}")
    print(f"[OK] genes candidatos : {len(genes)}")
    print(f"[OK] genes retidos    : {n_written} (presentes em >= {args.min_taxa} taxons)")
    if n_written == 0:
        raise SystemExit(
            "[ERRO] nenhum gene sobreviveu ao filtro de ocupancia.\n"
            "[DICA] verifique se todos os taxons foram rodados contra a MESMA "
            "lineage BUSCO - ortologos de lineages diferentes nao se cruzam."
        )


if __name__ == "__main__":
    main()
