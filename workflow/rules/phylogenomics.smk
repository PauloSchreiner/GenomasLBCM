# ==============================================================================
# phylogenomics.smk
# Reconstrucao filogenomica a partir de ortologos BUSCO single-copy.
# Chamado pelo snakefile.
#
# ESTRUTURA: um "clado" = uma analise independente, com sua propria lineage
# BUSCO, seu conjunto de referencias e seu outgroup. Os 4 isolados do LBCM
# caem em clados bem distantes (Saccharomycetes, Tremellales, Kriegeriales),
# entao cada um vira uma analise separada - nao da' para fazer uma arvore so.
#
# Layout esperado em data/phylogenomics/<clado>/genomes/:
#   SAMPLE_<nome>.fa.gz      montagem gerada por esta pipeline
#   REF_<taxon>.fa.gz        referencia publica (ingroup)
#   OUTGROUP_<taxon>.fa.gz   referencia para enraizar (>= 1 obrigatorio)
# O prefixo faz parte do rotulo nas arvores: da' para abrir o .treefile e ver
# na hora quais pontas sao suas amostras.
#
# POR QUE UM BUSCO PROPRIO, e nao o do modulo de montagem:
# a filogenomica exige que TODOS os taxons sejam avaliados contra a MESMA
# lineage, senao os conjuntos de ortologos nao se cruzam. O modulo de montagem
# usa lineage por amostra (saccharomycetes_odb12 para SF104, microbotryomycetes
# _odb12 para SF109, ...), que e' o certo para medir qualidade mas inutil para
# construir uma matriz conjunta.
#
# NIVEL DE PROTEINA apenas: o BUSCO 6 usa miniprot e nao exporta mais .fna nas
# sequencias single-copy (so .faa + .gff). Para divergencia profunda proteina e'
# preferivel de todo modo; para separar especies proximas a resolucao e' menor.
# ==============================================================================

import os
from pathlib import Path

PHYLO_ROOT = Path("data/phylogenomics")
PHYLO_OUT = "results/phylogenomics"
PHYLO_ROLES = ("SAMPLE_", "REF_", "OUTGROUP_")


def phylo_clades():
    """Clados vindos do config (fonte da verdade), nao do filesystem.

    Config explicito evita o KeyError de um diretorio sem entrada
    correspondente, e deixa 'snakemake phylogenomics' deterministico.
    """
    return sorted((config.get("clades") or {}).keys())


def phylo_taxa(clade):
    """Rotulos dos taxons de um clado, a partir dos FASTAs presentes."""
    pattern = str(PHYLO_ROOT / clade / "genomes" / "{taxon}.fa.gz")
    return sorted(glob_wildcards(pattern).taxon)


def phylo_outgroups(clade):
    return [t for t in phylo_taxa(clade) if t.startswith("OUTGROUP_")]


# Parametros numericos. A coercao de tipo e' obrigatoria: o --config do
# Snakemake entrega TODO escalar como string, enquanto o config.yaml vem
# tipado pelo YAML. Sem isso, 'min_taxa_per_gene' vindo da linha de comando
# chega como "3" e qualquer comparacao numerica estoura com TypeError.
PHYLO_INT_KEYS = {"min_taxa_per_gene", "ultrafast_bootstrap", "alrt"}
PHYLO_FLOAT_KEYS = {"min_busco_completeness"}


def phylo_clade_cfg(clade, key):
    """Valor de um parametro: entrada do clado sobrescreve o default global."""
    cfg = (config.get("clades") or {}).get(clade) or {}
    if key in cfg:
        val = cfg[key]
    elif key in (config.get("phylogenomics") or {}):
        val = config["phylogenomics"][key]
    else:
        # Erro aqui em vez de KeyError cru: esta funcao e' chamada durante a
        # construcao do DAG (nos lambdas de input), ou seja ANTES de
        # phylo_validate_layout rodar - sem isso a mensagem seria opaca.
        raise ValueError(
            f"Clado '{clade}': parametro obrigatorio '{key}' nao definido.\n"
            f"Defina em config.yaml sob clades.{clade}.{key}, "
            f"ou um default sob phylogenomics.{key}."
        )
    if key in PHYLO_INT_KEYS:
        return int(val)
    if key in PHYLO_FLOAT_KEYS:
        return float(val)
    return val


# ------------------------------------------------------------------------------
# 1) Validacao do layout - roda antes de qualquer coisa cara
# ------------------------------------------------------------------------------
rule phylo_validate_layout:
    input:
        genomes = lambda w: expand(
            str(PHYLO_ROOT / "{clade}" / "genomes" / "{taxon}.fa.gz"),
            clade=[w.clade], taxon=phylo_taxa(w.clade)),
    output:
        ok = f"{PHYLO_OUT}/{{clade}}/layout.ok"
    run:
        clade = wildcards.clade
        taxa = phylo_taxa(clade)

        if not taxa:
            raise ValueError(
                f"Clado '{clade}' nao tem nenhum genoma em "
                f"{PHYLO_ROOT / clade / 'genomes'}/.\n"
                f"Esperado: arquivos <PREFIXO>_<nome>.fa.gz com prefixo "
                f"SAMPLE_, REF_ ou OUTGROUP_."
            )

        bad = [t for t in taxa if not t.startswith(PHYLO_ROLES)]
        if bad:
            raise ValueError(
                f"Genomas sem prefixo de papel reconhecido em '{clade}': {bad}\n"
                f"Use SAMPLE_, REF_ ou OUTGROUP_."
            )

        if not phylo_outgroups(clade):
            raise ValueError(
                f"Clado '{clade}' nao tem nenhum OUTGROUP_*. A arvore nao pode "
                f"ser enraizada.\n"
                f"Adicione ao menos um genoma OUTGROUP_<taxon>.fa.gz."
            )

        min_taxa = phylo_clade_cfg(clade, "min_taxa_per_gene")
        if len(taxa) < min_taxa:
            raise ValueError(
                f"Clado '{clade}' tem {len(taxa)} taxons, mas "
                f"min_taxa_per_gene={min_taxa} - nenhum gene passaria o filtro "
                f"de ocupancia.\n"
                f"Inclua mais referencias ou baixe min_taxa_per_gene."
            )

        Path(output.ok).parent.mkdir(parents=True, exist_ok=True)
        with open(output.ok, "w") as fh:
            fh.write(f"clado: {clade}\n")
            fh.write(f"lineage: {phylo_clade_cfg(clade, 'busco_lineage')}\n")
            fh.write(f"taxons: {len(taxa)}\n")
            for t in taxa:
                fh.write(f"  {t}\n")


# ------------------------------------------------------------------------------
# 2) BUSCO por taxon, todos contra a mesma lineage do clado
# ------------------------------------------------------------------------------
rule phylo_busco:
    input:
        genome = str(PHYLO_ROOT / "{clade}" / "genomes" / "{taxon}.fa.gz"),
        lineage_db = lambda w: f"data/dbs/busco/lineages/{phylo_clade_cfg(w.clade, 'busco_lineage')}",
        # NAO usar ancient() aqui. A tentacao e' obvia: o layout e' um portao de
        # validacao, e como esta' a montante de tudo, regera-lo ao incluir um
        # taxon reexecuta os N BUSCOs ja calculados (24 em vez de 2, ~2 h em vez
        # de ~10 min, ao passar de 22 para 24 taxons em Debaryomycetaceae).
        # MEDIDO no snakemake 9.24.0: com ancient() o BUSCO que FALTA deixa de ser
        # construido. Pedindo o diretorio ausente como alvo explicito, o dry-run
        # planeja so o phylo_validate_layout e da' a corrida por completa - ou
        # seja, troca-se 2 h de recalculo por um painel silenciosamente incompleto.
        # Recalcular BUSCO e' deterministico e barato perto disso.
        layout = f"{PHYLO_OUT}/{{clade}}/layout.ok"
    output:
        outdir = directory(f"{PHYLO_OUT}/{{clade}}/busco/{{taxon}}")
    container:
        config["containers"]["busco"]
    params:
        out_path = f"{PHYLO_OUT}/{{clade}}/busco"
    threads: 8
    log:
        "results/logs/phylo/busco_{clade}_{taxon}.log"
    shell:
        """
        exec > {log} 2>&1
        set -euo pipefail
        export PYTHONUNBUFFERED=1
        export OMP_NUM_THREADS={threads}

        # BUSCO/miniprot nao le fasta comprimido: descomprime num temporario
        TMPFA=$(mktemp --suffix=.fna)
        trap 'rm -f "$TMPFA"' EXIT
        gzip -dc {input.genome} > "$TMPFA"

        # --skip_bbtools: evita a EXECUCAO do bbtools (java), cujas estatisticas
        # sao redundantes aqui - o QUAST ja as fornece.
        # ATENCAO: esta flag NAO evita o travamento do java. O BUSCO 6 chama
        # 'stats.sh --version' na inicializacao, antes da flag ter efeito, e o
        # java trava ao ler o JDK de um SIF montado por squashfuse_ll (FUSE
        # single-threaded nao aguenta as leituras concorrentes do java).
        # Quem resolve isso e' APPTAINER_UNSQUASH=1, definido em
        # run_detached.sh. Sem essa variavel, esta regra trava indefinidamente.
        busco -i "$TMPFA" \
              -l {input.lineage_db} \
              -o {wildcards.taxon} \
              --out_path {params.out_path} \
              --download_path data/dbs/busco \
              --offline --opt-out-run-stats --skip_bbtools \
              -m genome -c {threads} -f

        # --------------------------------------------------------------------
        # LIMPEZA: quase toda a saida do BUSCO e' intermediario descartavel.
        # Medido num genoma de levedura: 977 MB por taxon, dos quais o log
        # 'miniprot_align_*_out.log' sozinho tem 657 MB (despejo bruto do
        # alinhador) e tmp/ tem 175 MB; o que presta sao 18 MB. Preservamos os
        # arquivos pequenos de analise (short_summary 4 KB, full_table 348 KB,
        # missing_busco_list). Com 4 amostras e, depois, dezenas de taxons na
        # filogenomica, isso e' a diferenca entre caber e nao caber no disco.
        # --------------------------------------------------------------------
        OUT="{params.out_path}/{wildcards.taxon}"
        rm -f  "$OUT"/logs/miniprot_align_*_out.log
        rm -rf "$OUT"/tmp
        rm -rf "$OUT"/run_*/miniprot_output
        rm -rf "$OUT"/run_*/hmmer_output
        rm -rf "$OUT"/run_*/busco_sequences/multi_copy_busco_sequences
        rm -rf "$OUT"/run_*/busco_sequences/fragmented_busco_sequences
        # single_copy_busco_sequences e' PRESERVADO: e' a entrada de
        # phylo_extract_orthologs (~18 MB por taxon).
        echo "[INFO] BUSCO pos-limpeza: $(du -sh "$OUT" 2>/dev/null | cut -f1)"

        test -d {output.outdir}
        """


# ------------------------------------------------------------------------------
# 3) Extracao dos ortologos compartilhados
# ------------------------------------------------------------------------------
rule phylo_extract_orthologs:
    input:
        buscos = lambda w: expand(
            f"{PHYLO_OUT}/{{clade}}/busco/{{taxon}}",
            clade=[w.clade], taxon=phylo_taxa(w.clade))
    output:
        genes_dir = directory(f"{PHYLO_OUT}/{{clade}}/orthologs"),
        gene_report = f"{PHYLO_OUT}/{{clade}}/reports/genes.tsv",
        taxon_report = f"{PHYLO_OUT}/{{clade}}/reports/taxa.tsv"
    params:
        min_taxa = lambda w: phylo_clade_cfg(w.clade, "min_taxa_per_gene"),
        min_comp = lambda w: phylo_clade_cfg(w.clade, "min_busco_completeness")
    log:
        "results/logs/phylo/extract_{clade}.log"
    shell:
        """
        exec > {log} 2>&1
        python3 scripts/phylogenomics/extract_orthologs.py \
            --busco-dir {input.buscos} \
            --out-dir {output.genes_dir} \
            --min-taxa {params.min_taxa} \
            --min-completeness {params.min_comp} \
            --gene-report {output.gene_report} \
            --taxon-report {output.taxon_report}
        """


# ------------------------------------------------------------------------------
# 4) Alinhamento (MAFFT) - um job para todos os genes
# Milhares de alinhamentos minusculos: fazer um job Snakemake por gene custaria
# mais em overhead do que o alinhamento em si. Paraleliza com xargs dentro da
# regra. Mesma razao na regra de trimming.
# ------------------------------------------------------------------------------
rule phylo_align:
    input:
        genes_dir = f"{PHYLO_OUT}/{{clade}}/orthologs"
    output:
        aln_dir = directory(f"{PHYLO_OUT}/{{clade}}/alignments")
    container:
        config["containers"]["mafft"]
    params:
        mode = lambda w: phylo_clade_cfg(w.clade, "mafft_mode")
    threads: 8
    log:
        "results/logs/phylo/align_{clade}.log"
    shell:
        """
        exec > {log} 2>&1
        set -euo pipefail
        mkdir -p {output.aln_dir}

        N=$(ls {input.genes_dir}/*.faa 2>/dev/null | wc -l)
        echo "[INFO] alinhando $N genes com mafft {params.mode}"
        [ "$N" -gt 0 ] || {{ echo "[ERRO] nenhum .faa em {input.genes_dir}" >&2; exit 1; }}

        ls {input.genes_dir}/*.faa \
          | xargs -P {threads} -I{{}} sh -c \
            'mafft {params.mode} --quiet --thread 1 "$1" > "{output.aln_dir}/$(basename "$1")"' _ {{}}

        M=$(ls {output.aln_dir}/*.faa 2>/dev/null | wc -l)
        echo "[INFO] alinhamentos gerados: $M"
        [ "$M" -eq "$N" ] || {{ echo "[ERRO] esperado $N, saiu $M" >&2; exit 1; }}
        """


# ------------------------------------------------------------------------------
# 5) Trimming (ClipKIT, modo smart-gap)
# ------------------------------------------------------------------------------
rule phylo_trim:
    input:
        aln_dir = f"{PHYLO_OUT}/{{clade}}/alignments"
    output:
        trim_dir = directory(f"{PHYLO_OUT}/{{clade}}/trimmed")
    container:
        config["containers"]["clipkit"]
    params:
        mode = lambda w: phylo_clade_cfg(w.clade, "clipkit_mode")
    threads: 8
    log:
        "results/logs/phylo/trim_{clade}.log"
    shell:
        """
        exec > {log} 2>&1
        set -euo pipefail
        # Os alinhamentos vao num SUBdiretorio 'aln/', nao na raiz do output.
        # Motivo: o Snakemake cria um .snakemake_timestamp dentro de todo output
        # directory(), e o IQ-TREE, ao receber um diretorio em -p/-S, tenta ler
        # TODO arquivo dele como alinhamento e aborta no timestamp.
        mkdir -p {output.trim_dir}/aln

        ls {input.aln_dir}/*.faa \
          | xargs -P {threads} -I{{}} sh -c \
            'clipkit "$1" -m {params.mode} -o "{output.trim_dir}/aln/$(basename "$1")" > /dev/null' _ {{}}

        M=$(ls {output.trim_dir}/aln/*.faa 2>/dev/null | wc -l)
        echo "[INFO] alinhamentos trimados: $M"
        [ "$M" -gt 0 ] || {{ echo "[ERRO] trimming nao produziu nada" >&2; exit 1; }}

        # ClipKIT pode zerar um alinhamento muito gappy; remove os vazios para
        # nao quebrar o IQ-TREE mais adiante
        for f in {output.trim_dir}/aln/*.faa; do
            if ! grep -q '[A-Za-z]' "$f"; then
                echo "[AVISO] alinhamento vazio apos trimming, removido: $(basename $f)"
                rm -f "$f"
            fi
        done
        echo "[INFO] restantes: $(ls {output.trim_dir}/aln/*.faa 2>/dev/null | wc -l)"
        """


# ------------------------------------------------------------------------------
# 6) Arvore concatenada (supermatriz particionada)
# O IQ-TREE aceita um DIRETORIO em -p: ele mesmo concatena e monta as particoes,
# uma por gene. Nao precisa de script de supermatriz.
# ------------------------------------------------------------------------------
# Construcao da supermatriz em regra SEPARADA, e SEM container, de proposito.
# O bloco shell de uma regra com `container:` roda DENTRO do container, e a
# imagem do IQ-TREE nao tem interprete Python - chamar o script de dentro dela
# falha com `python3: command not found`. Mesma armadilha dos BioContainers de
# blast e emboss, que tambem nao tem Python.
rule phylo_supermatrix:
    input:
        trim_dir = f"{PHYLO_OUT}/{{clade}}/trimmed"
    output:
        fasta = f"{PHYLO_OUT}/{{clade}}/trees/concat.super.fa",
        particoes = f"{PHYLO_OUT}/{{clade}}/trees/concat.particoes.txt"
    log:
        "results/logs/phylo/supermatriz_{clade}.log"
    shell:
        """
        exec > {log} 2>&1
        set -euo pipefail
        mkdir -p $(dirname {output.fasta})
        python3 scripts/phylogenomics/concat_alignments.py \
            --aln-dir {input.trim_dir}/aln \
            --out-fasta {output.fasta} \
            --out-particoes {output.particoes}
        """


rule phylo_tree_concat:
    input:
        fasta = f"{PHYLO_OUT}/{{clade}}/trees/concat.super.fa",
        particoes = f"{PHYLO_OUT}/{{clade}}/trees/concat.particoes.txt"
    output:
        treefile = f"{PHYLO_OUT}/{{clade}}/trees/concat.treefile"
    container:
        config["containers"]["iqtree"]
    params:
        prefix = f"{PHYLO_OUT}/{{clade}}/trees/concat",
        model = lambda w: phylo_clade_cfg(w.clade, "iqtree_model"),
        ufboot = lambda w: phylo_clade_cfg(w.clade, "ultrafast_bootstrap"),
        alrt = lambda w: phylo_clade_cfg(w.clade, "alrt"),
        outgroup = lambda w: ",".join(phylo_outgroups(w.clade)),
        particionado = lambda w: phylo_clade_cfg(w.clade, "concat_partitioned")
    threads: 8
    resources:
        mem_mb = 20000
    log:
        "results/logs/phylo/iqtree_concat_{clade}.log"
    shell:
        """
        exec > {log} 2>&1
        set -euo pipefail
        mkdir -p $(dirname {params.prefix})

        # -p (uma particao por gene) e' mais rigoroso e pode ser PROIBITIVO.
        # Medido aqui com 17 taxons e 2.295 genes: gastou ~6 h de CPU e
        # estourou 24 GB, morto pelo OOM killer na criacao dos valores de
        # bootstrap, depois de concluir a busca de ML e o SH-aLRT. A mesma
        # matriz sem particionar rodou em minutos e deu topologia IDENTICA,
        # com 13 dos 14 nos em 100/100. Default desligado por isso.
        if [ "{params.particionado}" = "True" ]; then
            echo "[INFO] modo PARTICIONADO (uma particao por gene)."
            echo "[AVISO] custo de memoria cresce com o numero de genes;"
            echo "[AVISO] com milhares de particoes isto ja estourou 24 GB aqui."
            MODO="-p {input.particoes} -s {input.fasta}"
        else
            echo "[INFO] modo NAO PARTICIONADO (modelo unico na supermatriz)."
            MODO="-s {input.fasta}"
        fi

        iqtree3 $MODO \
                -m {params.model} \
                -B {params.ufboot} \
                --alrt {params.alrt} \
                -o {params.outgroup} \
                -T {threads} \
                --prefix {params.prefix} \
                -redo

        test -s {output.treefile}
        """


# ------------------------------------------------------------------------------
# 7) Arvores por gene (-S) + 8) coalescencia (ASTRAL)
# Duas abordagens independentes: concatenacao assume uma historia unica,
# coalescencia acomoda conflito entre genes (ILS). Discordancia entre as duas
# arvores e' informacao, nao erro.
# ------------------------------------------------------------------------------
rule phylo_gene_trees:
    input:
        trim_dir = f"{PHYLO_OUT}/{{clade}}/trimmed"
    output:
        treefile = f"{PHYLO_OUT}/{{clade}}/trees/genetrees.treefile"
    container:
        config["containers"]["iqtree"]
    params:
        prefix = f"{PHYLO_OUT}/{{clade}}/trees/genetrees",
        model = lambda w: phylo_clade_cfg(w.clade, "iqtree_model")
    threads: 8
    log:
        "results/logs/phylo/iqtree_genetrees_{clade}.log"
    shell:
        """
        exec > {log} 2>&1
        set -euo pipefail
        mkdir -p $(dirname {params.prefix})

        # -S = uma arvore por alinhamento, sem particionar
        iqtree3 -S {input.trim_dir}/aln \
                -m {params.model} \
                -T {threads} \
                --prefix {params.prefix} \
                -redo

        test -s {output.treefile}
        """


rule phylo_astral:
    input:
        genetrees = f"{PHYLO_OUT}/{{clade}}/trees/genetrees.treefile"
    output:
        tree = f"{PHYLO_OUT}/{{clade}}/trees/astral.treefile"
    container:
        config["containers"]["aster"]
    threads: 4
    log:
        "results/logs/phylo/astral_{clade}.log"
    shell:
        """
        exec > {log} 2>&1
        set -euo pipefail
        astral -t {threads} -o {output.tree} {input.genetrees}
        test -s {output.tree}
        """


# ------------------------------------------------------------------------------
# 9) Resumo legivel do clado
# ------------------------------------------------------------------------------
rule phylo_summary:
    input:
        layout = f"{PHYLO_OUT}/{{clade}}/layout.ok",
        taxa = f"{PHYLO_OUT}/{{clade}}/reports/taxa.tsv",
        genes = f"{PHYLO_OUT}/{{clade}}/reports/genes.tsv",
        concat = f"{PHYLO_OUT}/{{clade}}/trees/concat.treefile",
        astral = f"{PHYLO_OUT}/{{clade}}/trees/astral.treefile"
    output:
        summary = f"{PHYLO_OUT}/{{clade}}/summary.txt"
    run:
        used = sum(1 for i, l in enumerate(open(input.genes)) if i and l.split("\t")[2] == "USADO")
        inc = [l.split("\t")[0] for i, l in enumerate(open(input.taxa))
               if i and l.split("\t")[2] == "INCLUIDO"]
        exc = [l.split("\t")[0] for i, l in enumerate(open(input.taxa))
               if i and l.split("\t")[2] == "EXCLUIDO"]
        with open(output.summary, "w") as fh:
            fh.write("=" * 54 + "\n")
            fh.write(f" FILOGENOMICA - CLADO: {wildcards.clade.upper()}\n")
            fh.write("=" * 54 + "\n\n")
            fh.write(f"Lineage BUSCO        : {phylo_clade_cfg(wildcards.clade, 'busco_lineage')}\n")
            fh.write(f"Modelo IQ-TREE       : {phylo_clade_cfg(wildcards.clade, 'iqtree_model')}\n")
            fh.write(f"Outgroup(s)          : {', '.join(phylo_outgroups(wildcards.clade))}\n\n")
            fh.write(f"Taxons incluidos     : {len(inc)}\n")
            for t in inc:
                fh.write(f"  + {t}\n")
            if exc:
                fh.write(f"Taxons excluidos     : {len(exc)}\n")
                for t in exc:
                    fh.write(f"  - {t}\n")
            fh.write(f"\nGenes na supermatriz : {used}\n\n")
            fh.write("Arvores:\n")
            # O rotulo acompanha o modo REALMENTE usado. Fixo em
            # "(particionada)" ele mentia: o default passou a ser nao
            # particionado depois do OOM, e o resumo e' o que alguem le para
            # saber o que foi feito.
            modo = ("particionada, uma particao por gene"
                    if phylo_clade_cfg(wildcards.clade, "concat_partitioned")
                    else "nao particionada, modelo unico")
            fh.write(f"  concatenada ({modo}) : {input.concat}\n")
            fh.write(f"  coalescencia (ASTRAL)      : {input.astral}\n")
            fh.write("\nNOTA: divergencia entre as duas topologias e' informacao\n")
            fh.write("biologica (ILS, introgressao), nao necessariamente erro.\n")
            fh.write("=" * 54 + "\n")


# ==============================================================================
# BARCODES TAXONOMICOS (ITS e D1/D2)
# Independente da filogenomica e muito mais barato. Para descricao de especie
# nova de levedura, a D1/D2 da LSU (26S) e o ITS sao os marcadores padrao -
# e' o que permite comparar diretamente com a literatura e com as bases de
# colecao (CBS/Westerdijk), onde a maioria das especies so tem esses loci.
#
# Opera por AMOSTRA da pipeline, nao por clado.
#
# Limitacao conhecida: o cluster de rDNA e' altamente repetitivo e montador de
# short read costuma colapsa-lo ou fragmenta-lo. Se a SSU e a LSU cairem em
# contigs diferentes, o ITS nao e' extraivel - o script reporta isso em vez de
# inventar uma sequencia.
# ==============================================================================
rule barcode_rrna:
    input:
        assembly = "results/02_assembly/{sample}/final_assembly.fasta"
    output:
        gff = "results/qc_reports/barcodes/{sample}/{sample}_rrna.gff",
        rrna = "results/qc_reports/barcodes/{sample}/{sample}_rrna.fa"
    container:
        config["containers"]["barrnap"]
    params:
        # barrnap 1.10.6 aceita bac|arc|fun (nao existe 'euk' como na 0.9).
        # 'fun' e' o banco de fungos - exatamente o caso aqui.
        kingdom = "fun"
    # barrnap 1.10 usa nhmmer e leva minutos num genoma de levedura; vale
    # dar threads de verdade
    threads: 8
    log:
        "results/logs/phylo/barrnap_{sample}.log"
    shell:
        """
        set -euo pipefail
        mkdir -p $(dirname {output.gff})
        barrnap --kingdom {params.kingdom} \
                --threads {threads} \
                --outseq {output.rrna} \
                {input.assembly} \
                > {output.gff} 2> {log}
        test -s {output.gff}
        """


rule barcode_extract:
    input:
        assembly = "results/02_assembly/{sample}/final_assembly.fasta",
        gff = "results/qc_reports/barcodes/{sample}/{sample}_rrna.gff"
    output:
        d1d2 = "results/qc_reports/barcodes/{sample}/{sample}_D1D2.fa",
        its = "results/qc_reports/barcodes/{sample}/{sample}_ITS.fa",
        report = "results/qc_reports/barcodes/{sample}/{sample}_barcodes.txt"
    params:
        d1d2_len = config["phylogenomics"]["d1d2_length"]
    log:
        "results/logs/phylo/barcodes_{sample}.log"
    shell:
        """
        exec > {log} 2>&1
        python3 scripts/phylogenomics/extract_barcodes.py \
            --assembly {input.assembly} \
            --gff {input.gff} \
            --sample {wildcards.sample} \
            --out-d1d2 {output.d1d2} \
            --out-its {output.its} \
            --report {output.report} \
            --d1d2-length {params.d1d2_len}
        """


# ==============================================================================
# IDENTIDADE DE AMOSTRA
# Confere que a montagem contem a D1/D2 obtida por Sanger para o isolado.
#
# POR QUE E' IMPORTANTE: a atribuicao taxonomica foi feita sobre o Sanger, nao
# sobre o genoma. Uma troca de tubo entre a PCR do marcador e o envio para
# sequenciamento nao da erro nenhum e invalida tudo o que vem depois. Esta
# regra e' o elo que liga as duas evidencias.
#
# Amostra sem D1/D2 cadastrada passa com aviso de "sem verificacao" - a
# ausencia de Sanger nao e' falha. Divergencia real, sim: a regra falha.
# ==============================================================================
rule verify_sample_identity:
    input:
        assembly = "results/02_assembly/{sample}/final_assembly.fasta",
        sanger = "data/barcodes/sanger_d1d2.fa"
    output:
        report = "results/qc_reports/identidade/{sample}_identidade.txt"
    log:
        "results/logs/00_identidade_{sample}.log"
    shell:
        """
        exec > {log} 2>&1
        python3 scripts/verify_sample_identity.py \
            --assembly {input.assembly} \
            --sanger {input.sanger} \
            --sample {wildcards.sample} \
            --report {output.report}
        """
