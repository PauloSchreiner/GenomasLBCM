#!/bin/bash
# Kit de estudo: traz do servidor os arquivos PEQUENOS e de alto valor, os que
# permitem refazer tudo que vem DEPOIS da montagem e conferir cada numero.
#
# O que fica de fora, de proposito:
#   .sqn        arquivo de submissao ao NCBI, grande e inutil para estudo
#   .ckp.gz     checkpoint do IQ-TREE, so serve para retomar corrida interrompida
#   *.super.fa  supermatriz de 1,38 M de colunas (centenas de MB); se precisar,
#               e' reconstruida pelo concat_alignments.py a partir dos alinhamentos
#   bancos      110 GB, todos re-baixaveis pelo setup.sh
set -uo pipefail
S=paulo@143.54.32.89
R=GenomasLBCM/results
D="$(cd "$(dirname "$0")" && pwd)"

baixa() {  # baixa <subpasta local> <padrao remoto...>
    local destino="$D/$1"; shift
    mkdir -p "$destino"
    rsync -az --info=progress2 --prune-empty-dirs "$@" "$destino/" 2>&1 | tail -2
}

echo "=== 1/8 montagens (bruta e descontaminada) ==="
# As quatro montagens brutas se chamam TODAS final_assembly.fasta. Copiadas para
# um destino unico, uma sobrescreve a outra em silencio - foi o que aconteceu na
# primeira versao deste script, e sobrou um arquivo so. Por isso, uma a uma, com
# o nome da amostra no destino.
mkdir -p "$D/montagens"
for S_ in SF104 SF118 SF109 SF072; do
    scp -q "$S:$R/02_assembly/$S_/final_assembly.fasta" \
        "$D/montagens/${S_}_bruta.fasta" && echo "  ${S_}_bruta.fasta"
done
baixa montagens "$S:$R/08_descontaminacao/*_limpo.fasta"
mkdir -p "$D/descontaminacao"
rsync -az --prune-empty-dirs --include="*/" --include="*.tsv" \
    --include="*.txt" --include="*_removidos.fasta" --exclude="*" \
    "$S:$R/08_descontaminacao/" "$D/descontaminacao/" 2>&1 | tail -1

echo "=== 2/8 proteomas, CDS e GFF ==="
baixa anotacao "$S:$R/03_annotation/*/*.proteins.fa" \
               "$S:$R/03_annotation/*/*.cds.fa" \
               "$S:$R/03_annotation/*/*.gff3" \
               "$S:$R/03_annotation/*/*_traducao.txt"

echo "=== 3/8 tabelas de anotacao funcional (sem .sqn) ==="
for S_ in SF104 SF118 SF109; do
    mkdir -p "$D/anotacao_funcional/$S_"
    rsync -az --prune-empty-dirs \
        --include="*/" --include="*.annotations.txt" --include="*.gff3" \
        --include="*.stats.json" --include="*.tbl" --include="Gene2Products*" \
        --exclude="*" \
        "$S:$R/03_annotation/$S_/05_annotate_completo/annotate_results/" \
        "$D/anotacao_funcional/$S_/" 2>&1 | tail -1
done

echo "=== 4/8 Gene Ontology ==="
baixa go "$S:$R/04_funcional/*/go/*"

echo "=== 5/8 eggNOG e InterProScan (TSV, sem XML) ==="
baixa eggnog_ipr "$S:$R/04_funcional/*/eggnog/*.annotations" \
                 "$S:$R/04_funcional/*/iprscan/*.tsv"

echo "=== 6/8 antiSMASH (so os .gbk de regiao e o resumo) ==="
for S_ in SF104 SF118 SF109; do
    mkdir -p "$D/antismash/$S_"
    rsync -az --prune-empty-dirs \
        --include="*/" --include="*region*.gbk" --include="*.json" \
        --include="index.html" --exclude="*" \
        "$S:$R/04_funcional/$S_/antismash/" "$D/antismash/$S_/" 2>&1 | tail -1
done

echo "=== 7/8 filogenomica (arvores e concordancia, sem supermatriz) ==="
for C in ogataea phaffomycetales debaryomycetaceae; do
    mkdir -p "$D/filogenomica/$C"
    rsync -az --prune-empty-dirs \
        --include="*/" --include="*.treefile" --include="*.contree" \
        --include="*.iqtree" --include="*.log" --include="concord.*" \
        --include="*.particoes.txt" --include="summary.txt" \
        --include="reports/***" --exclude="*" \
        "$S:$R/phylogenomics/$C/" "$D/filogenomica/$C/" 2>&1 | tail -1
done

echo "=== 8/10 mitogenoma e teste de hibridacao ==="
# Ficaram de fora da primeira versao deste script e so apareceram na varredura
# final, horas antes de o servidor ser desligado. Os dois diretorios somam 1,3 GB,
# mas o que interessa sao poucos MB: no mitogenoma, o FASTA circular de 45 kb do
# R0003; na hibridacao, as tabelas de espectro alelico e blocos de divergencia.
mkdir -p "$D/mitogenoma" "$D/hibridacao"
rsync -az --prune-empty-dirs --include="*/" --include="*.fasta" \
    --include="*.log.txt" --include="*.txt" --exclude="*" \
    "$S:$R/05_mitogenoma/" "$D/mitogenoma/" 2>&1 | tail -1
rsync -az --prune-empty-dirs --max-size=6M --include="*/" --include="*.txt" \
    --include="*.tsv" --include="*.paf" --include="*.vcf.gz*" --exclude="*" \
    "$S:$R/07_hibridacao/" "$D/hibridacao/" 2>&1 | tail -1

echo "=== 9/10 run_logs e historico do Snakemake ==="
# run_logs tem os COMANDOS de lancamento; .snakemake/log tem o que cada corrida
# de fato executou. Os dois sao ignorados pelo git, entao so existem aqui.
mkdir -p "$D/run_logs" "$D/snakemake_logs"
rsync -az "$S:GenomasLBCM/run_logs/" "$D/run_logs/" 2>&1 | tail -1
rsync -az "$S:GenomasLBCM/.snakemake/log/" "$D/snakemake_logs/" 2>&1 | tail -1

echo "=== 10/10 marcadores, QC e LOGS (os logs sao o registro dos comandos) ==="
baixa marcadores "$S:$R/06_marcadores/"
baixa qc "$S:$R/qc_reports/"
baixa logs "$S:$R/logs/"

echo
echo "=== total baixado ==="
du -sh "$D"
