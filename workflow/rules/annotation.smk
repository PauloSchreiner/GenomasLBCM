# ==============================================================================
# annotation.smk
# Anotacao estrutural e funcional com funannotate. Chamado pelo snakefile.
#
# SEM RNA-seq a predicao se apoia em evidencia PROTEICA e em preditores ab
# initio treinados no proprio genoma. Isso condiciona duas escolhas:
#
# 1) SEMENTE DO AUGUSTUS por amostra. Ascomiceto de levedura e' pobre em
#    intron (~5% dos genes em S. cerevisiae); basidiomiceto e' rico (~5-6 por
#    gene). Preditor treinado num erra no outro, logo nao se usa uma semente
#    unica. Definida em config.yaml -> annotation.per_sample.
#
# 2) CODIGO GENETICO por amostra. O funannotate 1.8.9 NAO tem opcao de tabela
#    de traducao e assume o padrao. Isolados do clado CUG-Ser1 usam a tabela
#    12 (CUG = Ser). Resolvido re-traduzindo o CDS depois da predicao - valido
#    porque CUG e' codon de sentido nos dois codigos, logo a estrutura dos
#    genes nao muda, so a traducao.
#
# O QC que de fato mede anotacao e' BUSCO em modo PROTEINA sobre o proteoma
# predito. O BUSCO do modulo de montagem roda em modo genoma e mede a montagem.
# ==============================================================================

import os


def annot_cfg(sample, key):
    """Parametro de anotacao: entrada da amostra sobrescreve o default."""
    a = config["annotation"]
    por = (a.get("per_sample") or {}).get(sample) or {}
    if key in por:
        return por[key]
    if key in a.get("defaults", {}):
        return a["defaults"][key]
    raise ValueError(
        f"Parametro de anotacao '{key}' nao definido para '{sample}'.\n"
        f"Defina em config.yaml sob annotation.per_sample.{sample}.{key} "
        f"ou um default em annotation.defaults.{key}."
    )


# Preambulo comum aos passos do funannotate.
# FUNANNOTATE_DB e AUGUSTUS_CONFIG_PATH precisam ser exportados DENTRO do
# container: a imagem nao as define, e o 'setup' aborta com KeyError sem a
# segunda. O caminho do Augustus e' uma copia GRAVAVEL no host, porque o
# funannotate escreve ali ao treinar especie nova.
FUN_ENV = """
        export FUNANNOTATE_DB="$PWD/{fundb}"
        # Copia GRAVAVEL do config do Augustus: o funannotate escreve ali ao
        # treinar especie nova, e o config da imagem e' somente-leitura.
        export AUGUSTUS_CONFIG_PATH="$PWD/{augcfg}"
        # O container NAO exporta estas variaveis, e o funannotate aborta sem
        # elas ("$EVM_HOME environmental variable not found"). Descobertas por
        # glob em vez de caminho fixo, para nao quebrar se a versao do
        # container mudar. PASAHOME e TRINITYHOME so sao usadas com RNA-seq,
        # mas defini-las e' inofensivo e evita abortos futuros.
        export EVM_HOME=$(ls -d /usr/local/opt/evidencemodeler-* 2>/dev/null | head -1)
        export PASAHOME=$(ls -d /usr/local/opt/pasa-* 2>/dev/null | head -1)
        export TRINITYHOME=$(ls -d /usr/local/opt/trinity-* 2>/dev/null | head -1)
        export TMPDIR="$PWD/results/03_annotation/tmp"
        mkdir -p "$TMPDIR"
        echo "[INFO] EVM_HOME=$EVM_HOME"
""".format(fundb=config["annotation"]["funannotate_db"],
           augcfg=config["annotation"]["augustus_config"])


# ------------------------------------------------------------------------------
# 1) Ordena e renomeia contigs (requisito do NCBI para submissao)
# ------------------------------------------------------------------------------
# A anotacao parte da montagem DESCONTAMINADA, nao da bruta. Anotar sequencia
# que vai ser removida na submissao gera gene que depois precisa sair do GFF -
# retrabalho e risco de inconsistencia entre arquivos. Em SF118 sao 1,1 Mb de
# bacteria e 38 kb de metazoario.
def assembly_para_anotar(wildcards):
    limpa = f"results/08_descontaminacao/{wildcards.sample}_limpo.fasta"
    return limpa if os.path.exists(limpa) else \
        f"results/02_assembly/{wildcards.sample}/final_assembly.fasta"


rule funannotate_sort:
    input:
        assembly = assembly_para_anotar
    output:
        sorted = "results/03_annotation/{sample}/01_sorted.fasta"
    container:
        config["containers"]["funannotate"]
    log:
        "results/logs/04_fun_sort_{sample}.log"
    shell:
        """
        exec > {log} 2>&1
        set -euo pipefail
""" + FUN_ENV + """
        funannotate sort -i {input.assembly} -o {output.sorted} -b contig
        test -s {output.sorted}
        echo "[OK] contigs ordenados: $(grep -c '^>' {output.sorted})"
        """


# ------------------------------------------------------------------------------
# 2) Mascaramento de repeticoes
# ------------------------------------------------------------------------------
rule funannotate_mask:
    input:
        sorted = "results/03_annotation/{sample}/01_sorted.fasta"
    output:
        masked = "results/03_annotation/{sample}/02_masked.fasta"
    container:
        config["containers"]["funannotate"]
    params:
        method = config["annotation"]["mask_method"]
    threads: 6
    log:
        "results/logs/04_fun_mask_{sample}.log"
    shell:
        """
        exec > {log} 2>&1
        set -euo pipefail
""" + FUN_ENV + """
        funannotate mask -i {input.sorted} -o {output.masked} \\
            --method {params.method} --cpus {threads}
        test -s {output.masked}
        # fracao mascarada = letras minusculas no FASTA
        python3 - <<'PY'
seq = "".join(l.strip() for l in open("{output.masked}") if not l.startswith(">"))
low = sum(1 for c in seq if c.islower())
print(f"[OK] mascarado: {{100*low/len(seq):.2f}}% de {{len(seq)}} nt")
PY
        """


# ------------------------------------------------------------------------------
# 3) Predicao de genes
# ------------------------------------------------------------------------------
rule funannotate_predict:
    input:
        masked = "results/03_annotation/{sample}/02_masked.fasta"
    output:
        outdir = directory("results/03_annotation/{sample}/03_predict")
    container:
        config["containers"]["funannotate"]
    params:
        seed = lambda w: annot_cfg(w.sample, "augustus_seed"),
        busco_db = config["annotation"]["busco_db"],
        locus = lambda w: f"LBCM{w.sample}_"
    threads: 6
    resources:
        mem_mb = 16000
    log:
        "results/logs/04_fun_predict_{sample}.log"
    shell:
        """
        exec > {log} 2>&1
        set -euo pipefail
""" + FUN_ENV + """
        echo "[INFO] semente do Augustus: {params.seed}"
        # sem --rna_bam nem --transcript_evidence: nao ha RNA-seq. A evidencia
        # proteica default do funannotate (uniprot/swissprot do banco) e' usada.
        funannotate predict \\
            -i {input.masked} \\
            -o {output.outdir} \\
            -s {wildcards.sample} \\
            --name {params.locus} \\
            --busco_seed_species {params.seed} \\
            --busco_db {params.busco_db} \\
            --organism fungus \\
            --EVM_HOME "$EVM_HOME" \\
            --cpus {threads}
        test -d {output.outdir}/predict_results
        echo "[OK] arquivos gerados:"
        ls -1 {output.outdir}/predict_results | sed 's/^/    /'
        """


# ------------------------------------------------------------------------------
# 4) Normaliza as saidas e traduz o CDS com a tabela da amostra
# ------------------------------------------------------------------------------
rule annotation_proteome:
    input:
        predict = "results/03_annotation/{sample}/03_predict"
    output:
        gff = "results/03_annotation/{sample}/{sample}.gff3",
        cds = "results/03_annotation/{sample}/{sample}.cds.fa",
        prot = "results/03_annotation/{sample}/{sample}.proteins.fa",
        report = "results/03_annotation/{sample}/{sample}_traducao.txt"
    params:
        table = lambda w: annot_cfg(w.sample, "genetic_code")
    log:
        "results/logs/04_proteome_{sample}.log"
    shell:
        """
        exec > {log} 2>&1
        set -euo pipefail
        P={input.predict}/predict_results

        # localiza por padrao em vez de nome fixo: o funannotate deriva o nome
        # dos arquivos da especie passada em -s, e variacoes de versao mudariam
        # o nome esperado
        GFF=$(ls $P/*.gff3 | head -1)
        CDS=$(ls $P/*.cds-transcripts.fa 2>/dev/null | head -1 || ls $P/*cds*.fa | head -1)
        cp "$GFF" {output.gff}
        cp "$CDS" {output.cds}
        echo "[INFO] gff: $GFF"
        echo "[INFO] cds: $CDS"

        # traducao com a tabela da amostra (12 para CUG-Ser1, 1 para o resto)
        python3 scripts/translate_cds.py \\
            --cds {output.cds} --out {output.prot} \\
            --table {params.table} --report {output.report}
        echo "[OK] genes: $(grep -c '^>' {output.prot})"
        """


# ------------------------------------------------------------------------------
# 5) ANOTACAO FUNCIONAL basica (funannotate annotate)
#
# Atribui Pfam, CAZy, MEROPS, SwissProt, GO e produto a cada gene, e gera os
# arquivos de submissao (.gbk, .tbl, .sqn).
#
# ATENCAO AO CODIGO GENETICO. O funannotate NAO tem opcao de tabela de
# traducao - nem em `predict`, nem em `annotate` - e trabalha sempre em tabela
# 1. Para amostra de tabela 12 isso tem duas consequencias de peso bem
# diferente:
#
#   a) As BUSCAS funcionais correm sobre a traducao de tabela 1. Medido em
#      SF104: 59,9% das proteinas diferem, mas apenas **0,313% dos residuos**
#      (9.113 de 2.909.745), mediana de 2 CUGs por proteina afetada. Deteccao
#      de dominio por HMM e homologia por diamond toleram essa taxa, logo a
#      anotacao resultante e' substancialmente correta.
#
#   b) O .gbk e o .tbl saem com a traducao ERRADA. Esses sao justamente os
#      arquivos de submissao, e submeter assim publicaria 3.204 proteinas
#      incorretas. O proteoma correto e' {sample}.proteins.fa, gerado pela
#      regra annotation_proteome com a tabela da amostra.
#
# A regra avisa em voz alta quando genetic_code != 1 e grava uma sentinela no
# diretorio de saida, para o aviso nao depender de alguem ter lido o log.
# ------------------------------------------------------------------------------
rule funannotate_annotate:
    input:
        predict = "results/03_annotation/{sample}/03_predict",
        # Dependencia explicita do proteoma correto: garante que ele exista
        # antes de qualquer uso a jusante, e deixa a relacao visivel no DAG.
        prot = "results/03_annotation/{sample}/{sample}.proteins.fa"
    output:
        outdir = directory("results/03_annotation/{sample}/04_annotate")
    container:
        config["containers"]["funannotate"]
    params:
        especie = lambda w: annot_cfg(w.sample, "species"),
        # default vazio no config -> cai para o nome da amostra
        isolado = lambda w: annot_cfg(w.sample, "isolate") or w.sample,
        busco_db = config["annotation"]["busco_db"],
        tabela = lambda w: annot_cfg(w.sample, "genetic_code")
    threads: 6
    resources:
        mem_mb = 12000
    log:
        "results/logs/04_fun_annotate_{sample}.log"
    shell:
        """
        exec > {log} 2>&1
        set -euo pipefail
""" + FUN_ENV + """
        echo "[INFO] especie: {params.especie} | isolado: {params.isolado}"
        echo "[INFO] tabela de traducao da amostra: {params.tabela}"

        # --gff/--fasta em vez de -i: com `-i <pasta do predict>` o funannotate
        # IGNORA o -o e escreve annotate_results/ dentro da propria pasta de
        # entrada, que e' output de OUTRA regra. A execucao termina dizendo
        # "completed successfully" e a regra falha no test do diretorio
        # declarado - o que esconde a causa real.
        GFF=$(ls {input.predict}/predict_results/*.gff3 | head -1)
        FA=$(ls {input.predict}/predict_results/*.scaffolds.fa | head -1)
        echo "[INFO] gff  : $GFF"
        echo "[INFO] fasta: $FA"

        funannotate annotate \
            --gff "$GFF" --fasta "$FA" \
            -o {output.outdir} \
            -s "{params.especie}" \
            --isolate "{params.isolado}" \
            --busco_db {params.busco_db} \
            --cpus {threads}

        # O funannotate DERIVA a pasta de saida da localizacao do GFF e ignora
        # o -o nos dois modos (-i e --gff/--fasta). Entao nao se luta contra
        # isso: localiza-se annotate_results/ onde ele caiu e move-se para o
        # diretorio declarado. Sem isto a regra falha depois de a ferramenta
        # dizer "completed successfully", o que esconde a causa.
        mkdir -p {output.outdir}
        if [ ! -d {output.outdir}/annotate_results ]; then
            ORIG=$(dirname "$GFF")/../annotate_results
            if [ -d "$ORIG" ]; then
                echo "[INFO] movendo $ORIG -> {output.outdir}/"
                mv "$ORIG" {output.outdir}/
                MISC=$(dirname "$GFF")/../annotate_misc
                [ -d "$MISC" ] && mv "$MISC" {output.outdir}/ || true
            fi
        fi
        test -d {output.outdir}/annotate_results || {{
            echo "[ERRO] annotate_results nao encontrado. Procurando:"
            find results/03_annotation/{wildcards.sample} -maxdepth 3 -name annotate_results
            exit 1
        }}

        if [ "{params.tabela}" != "1" ]; then
            AVISO={output.outdir}/LEIA-ME_TRADUCAO.txt
            {{
              echo "AVISO - NAO SUBMETER O .gbk/.tbl DESTE DIRETORIO COMO ESTA"
              echo
              echo "Esta amostra usa a tabela de traducao {params.tabela}, mas o"
              echo "funannotate nao tem opcao de codigo genetico e trabalha sempre"
              echo "em tabela 1. Logo:"
              echo
              echo "  - as BUSCAS funcionais (Pfam, CAZy, MEROPS, SwissProt) correm"
              echo "    sobre a traducao de tabela 1. Em SF104 isso afeta 0,313% dos"
              echo "    residuos, taxa que HMM e diamond toleram - a anotacao"
              echo "    resultante e' substancialmente correta;"
              echo
              echo "  - o .gbk e o .tbl carregam a traducao ERRADA. Submeter assim"
              echo "    publicaria proteinas incorretas."
              echo
              echo "O proteoma CORRETO e':"
              echo "  results/03_annotation/{wildcards.sample}/{wildcards.sample}.proteins.fa"
              echo
              echo "Antes de submeter, substituir as traducoes no .tbl pelas desse"
              echo "arquivo, ou regerar o .sqn com table2asn passando -J/-c e as"
              echo "proteinas corretas."
            }} > "$AVISO"
            echo "[AVISO] tabela {params.tabela}: gravado $AVISO"
            cat "$AVISO"
        fi

        echo "[OK] arquivos gerados:"
        ls -1 {output.outdir}/annotate_results | sed 's/^/    /'
        """


# ------------------------------------------------------------------------------
# 5) QC DA ANOTACAO: BUSCO em modo proteina sobre o proteoma predito
# ------------------------------------------------------------------------------
rule busco_proteome:
    input:
        prot = "results/03_annotation/{sample}/{sample}.proteins.fa",
        lineage_db = lambda w: f"data/dbs/busco/lineages/{samples_df.loc[w.sample, 'busco_lineage']}"
    output:
        summary = "results/qc_reports/busco_proteoma/{sample}/resumo.txt"
    container:
        config["containers"]["busco"]
    params:
        out_path = "results/qc_reports/busco_proteoma"
    threads: 6
    log:
        "results/logs/04_busco_prot_{sample}.log"
    shell:
        """
        exec > {log} 2>&1
        set -euo pipefail
        export PYTHONUNBUFFERED=1
        # modo proteina: mede a ANOTACAO. O modo genoma, no modulo de montagem,
        # mede a montagem - sao perguntas diferentes.
        busco -i {input.prot} \\
              -l {input.lineage_db} \\
              -o {wildcards.sample}_prot \\
              --out_path {params.out_path} \\
              --download_path data/dbs/busco \\
              --offline --opt-out-run-stats --skip_bbtools \\
              -m proteins -c {threads} -f
        D={params.out_path}/{wildcards.sample}_prot
        cp $(ls $D/short_summary.specific.*.txt | head -1) {output.summary}
        grep -E "C:" {output.summary}
        # limpeza: a saida do BUSCO e' quase toda intermediario descartavel
        rm -f  "$D"/logs/*_out.log
        rm -rf "$D"/tmp "$D"/run_*/hmmer_output "$D"/run_*/busco_sequences
        """


# ------------------------------------------------------------------------------
# 6) Resumo legivel por amostra
# ------------------------------------------------------------------------------
rule annotation_summary:
    input:
        prot = "results/03_annotation/{sample}/{sample}.proteins.fa",
        trad = "results/03_annotation/{sample}/{sample}_traducao.txt",
        busco = "results/qc_reports/busco_proteoma/{sample}/resumo.txt",
        masked = "results/03_annotation/{sample}/02_masked.fasta"
    output:
        summary = "results/qc_reports/{sample}_annotation_summary.txt"
    params:
        seed = lambda w: annot_cfg(w.sample, "augustus_seed"),
        table = lambda w: annot_cfg(w.sample, "genetic_code")
    run:
        import re
        prot = open(input.prot).read()
        n_genes = prot.count(">")
        # tamanho de cada proteina: descarta a linha de cabecalho de cada bloco
        lens = [len("".join(b.split("\n")[1:])) for b in prot.split(">")[1:]]
        seq = "".join(l.strip() for l in open(input.masked) if not l.startswith(">"))
        mask_pct = 100 * sum(1 for c in seq if c.islower()) / max(1, len(seq))
        busco_line = next((l.strip() for l in open(input.busco) if "C:" in l), "n/d")
        trad = open(input.trad).read()
        difere = next((l for l in trad.splitlines() if "DIFEREM" in l), "")

        with open(output.summary, "w") as f:
            f.write("=" * 54 + "\n")
            f.write(f" ANOTACAO - {wildcards.sample}\n")
            f.write("=" * 54 + "\n\n")
            f.write("[ PARAMETROS ]\n")
            f.write(f"Semente do Augustus       : {params.seed}\n")
            f.write(f"Tabela de traducao        : {params.table}")
            f.write("  (CUG = Ser)\n" if int(params.table) == 12 else "  (padrao)\n")
            f.write(f"Repeticoes mascaradas     : {mask_pct:.2f}%\n\n")
            f.write("[ GENES PREDITOS ]\n")
            f.write(f"Total de genes            : {n_genes}\n")
            if lens:
                f.write(f"Tamanho medio da proteina : {sum(lens)/len(lens):.0f} aa\n")
                f.write(f"Maior proteina            : {max(lens)} aa\n")
            if difere:
                f.write(f"{difere.strip()}\n")
            f.write("\n[ QC DA ANOTACAO (BUSCO modo proteina) ]\n")
            f.write(f"{busco_line}\n\n")
            f.write("NOTA: sem RNA-seq, UTRs e splicing alternativo nao sao\n")
            f.write("recuperaveis, e os limites de intron tem erro residual.\n")
            f.write("=" * 54 + "\n")
