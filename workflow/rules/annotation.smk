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


# ==============================================================================
# 7) ANOTACAO FUNCIONAL PESADA
#
# Plano, custos e medicao do ganho marginal: docs/PLANO_ANOTACAO_FUNCIONAL.md
#
# LINHA DE BASE medida em 19/12/2026, antes destas regras: 76,7% / 79,2% / 82,6%
# das proteinas de SF104 / SF118 / SF109 sao "hypothetical protein". Ja estavam
# anotados PFAM, BUSCO, MEROPS e CAZyme (dbCAN 14.0); InterPro, EggNog, COG, GO,
# EC, Secreted e Membrane estavam TODOS zerados.
#
# QUAL PROTEOMA ALIMENTA AS BUSCAS: {sample}.proteins.fa, que e' traduzido com a
# TABELA DA AMOSTRA (12 para SF104). O funannotate gera internamente um proteoma
# em tabela 1, e usa-lo faria as buscas correrem sobre 3.204 proteinas com
# residuos errados em SF104. Os identificadores dos dois batem exatamente (5.348
# em comum, conferido), entao o funannotate reconsolida sem problema.
#
# A ANOTACAO BASICA (04_annotate) NAO E' SOBRESCRITA. A versao completa vai para
# 05_annotate_completo, de proposito: a basica e' a linha de base contra a qual o
# ganho marginal e' medido, e apaga-la destruiria a medicao.
# ==============================================================================

def func_cfg(chave):
    return config["annotation"]["funcional"][chave]


# ------------------------------------------------------------------------------
# 7a) eggNOG-mapper - funcao por ORTOLOGIA
#
# Encontra o grupo de ortologos da proteina e herda dele nome, COG, GO e EC. E' o
# que mais reduz "hypothetical", porque nao exige dominio reconhecivel - basta
# ter parente anotado.
#
# --dbmem carregaria os 39 GB do eggnog.db em RAM e aceleraria muito a fase de
# anotacao, mas fica DESLIGADO de proposito: o InterProScan roda em paralelo e a
# maquina tem 91 GB. Ja fomos mortos pelo OOM killer neste projeto.
# ------------------------------------------------------------------------------
rule eggnog_mapper:
    input:
        prot = "results/03_annotation/{sample}/{sample}.proteins.fa",
        db = lambda w: func_cfg("eggnog_db")
    output:
        annots = "results/04_funcional/{sample}/eggnog/{sample}.emapper.annotations",
        hits = "results/04_funcional/{sample}/eggnog/{sample}.emapper.hits"
    container:
        config["containers"]["eggnog_mapper"]
    params:
        escopo = lambda w: func_cfg("eggnog_taxid_escopo"),
        outdir = "results/04_funcional/{sample}/eggnog"
    threads: 10
    log:
        "results/logs/07a_eggnog_{sample}.log"
    shell:
        """
        exec > {log} 2>&1
        set -euo pipefail
        mkdir -p {params.outdir}
        emapper.py \\
            -i {input.prot} --itype proteins \\
            -o {wildcards.sample} --output_dir {params.outdir} \\
            --data_dir {input.db} \\
            --tax_scope {params.escopo} \\
            --go_evidence all \\
            --cpu {threads} --override
        echo "[OK] anotadas: $(grep -vc '^#' {output.annots}) de \
$(grep -c '^>' {input.prot}) proteinas"
        """


# ------------------------------------------------------------------------------
# 7b) antiSMASH - agrupamentos de metabolito secundario
#
# Pergunta DIFERENTE das outras: nao anota proteina isolada, anota REGIAO - genes
# fisicamente vizinhos que juntos produzem um composto. Nao reduz "hypothetical",
# e e' a unica etapa que pode render um achado biotecnologico direto.
#
# --genefinding-tool none: os genes ja' vem preditos no .gbk; deixar o antiSMASH
# repredizer produziria coordenadas divergentes da nossa anotacao.
#
# A VERSAO DO BANCO NAO ERA O PROBLEMA. A suspeita registrada aqui antes era
# incompatibilidade entre o banco (tem 'mite' da v8, mas pfam 35.0 da v7) e a
# imagem. MEDIDO em 19/12: o antiSMASH 8.0.4 aceitou o banco sem reclamar. O que
# quebrou foi outra coisa:
#
#   OSError: [Errno 30] Read-only file system:
#   '/usr/local/.../antismash/modules/lanthipeptides/data/lanthipeptide.scaler.pkl'
#
# O antiSMASH TREINA classificadores SVM na inicializacao (modulos de
# lantipeptideo, tiopeptideo e afins) e grava os pickles DENTRO do proprio
# pacote - que num container e' somente-leitura. Mesma classe do problema do
# Augustus, ja documentado em config.yaml.
#
# PRIMEIRA TENTATIVA DE SOLUCAO, QUE FALHOU: `apptainer --writable-tmpfs`. Ele
# de fato permite escrita, mas a camada tem tamanho fixo pequeno (definido por
# 'sessiondir max size' no apptainer.conf, fora do nosso alcance) e os pickles
# estouraram:
#
#   OSError: [Errno 28] No space left on device
#
# SOLUCAO EM USO: o pacote inteiro do antiSMASH (284 MB) foi EXTRAIDO da imagem
# para data/dbs/antismash_pkg/ e e' montado por cima do caminho original. Sem
# limite de tamanho, e os classificadores treinados PERSISTEM entre corridas em
# vez de serem refeitos toda vez. E' exatamente o padrao ja' usado para o config
# do Augustus (ver config.yaml).
#
#   apptainer exec -B .../antismash_pkg:/usr/local/lib/python3.11/site-packages/antismash
#
# MANTER EM SINCRONIA: a copia veio da MESMA tag fixada em config.yaml. Se a tag
# mudar, a copia fica velha e o antiSMASH roda codigo antigo sem avisar. A regra
# aborta se o diretorio nao existir, mas nao tem como detectar copia defasada -
# ao trocar a tag, apagar data/dbs/antismash_pkg e extrair de novo:
#
#   apptainer exec -B data/dbs/antismash_pkg:/saida <IMAGEM> \
#       cp -a /usr/local/lib/python3.11/site-packages/antismash/. /saida/
#
# POR QUE A REGRA NAO USA `container:`: o bind precisa valer SO aqui, e o
# Snakemake nao permite bind por regra.
# ------------------------------------------------------------------------------
rule antismash_clusters:
    input:
        annotate = "results/03_annotation/{sample}/04_annotate",
        db = lambda w: func_cfg("antismash_db")
    output:
        outdir = directory("results/04_funcional/{sample}/antismash")
    params:
        imagem = config["containers"]["antismash"]
    threads: 8
    log:
        "results/logs/07b_antismash_{sample}.log"
    shell:
        """
        exec > {log} 2>&1
        set -euo pipefail
        GBK=$(ls {input.annotate}/annotate_results/*.gbk | head -1)
        echo "[INFO] entrada: $GBK"
        rm -rf {output.outdir}
        PKG=$(readlink -f data/dbs/antismash_pkg)
        [ -d "$PKG/modules" ] || {{
            echo "[ERRO] data/dbs/antismash_pkg ausente ou incompleto."
            echo "       Extrair da imagem fixada em config.yaml:"
            echo "       apptainer exec -B data/dbs/antismash_pkg:/saida \\"
            echo "         {params.imagem} \\"
            echo "         cp -a /usr/local/lib/python3.11/site-packages/antismash/. /saida/"
            exit 1
        }}

        apptainer exec \\
            -B "$PKG:/usr/local/lib/python3.11/site-packages/antismash" \\
            -B /tmp:/tmp -B "$PWD:$PWD" --pwd "$PWD" {params.imagem} \\
            antismash \\
              --taxon fungi \\
              --genefinding-tool none \\
              --databases {input.db} \\
              --output-dir {output.outdir} \\
              --cpus {threads} \\
              "$GBK"
        echo "[OK] regioes: $(ls {output.outdir}/*region*.gbk 2>/dev/null | wc -l)"
        """


# ------------------------------------------------------------------------------
# 7c) InterProScan - assinaturas de dominio de treze bancos
#
# SEM container, de proposito: o biocontainers so tem 5.59-91.0 e os dados
# baixados sao 5.78-109.0. Rodar a versao antiga sobre dados novos nao funciona.
# A distribuicao extraida traz interproscan.sh, lib/ e data/ proprios, e o host
# tem Java 21 - que e' a forma de execucao suportada pelo projeto InterProScan.
#
# PRE-REQUISITO ja' cumprido (19/12): `python3 setup.py -f interproscan.properties`
# comprime os modelos HMM. A distribuicao vem com 4.333 .hmm e apenas 2 .h3f; sem
# isso o InterProScan falha ou roda absurdamente devagar. Verificado depois com o
# teste embutido (test_all_appl.fasta), que completou em 12 s.
#
# --goterms: SEM ESTA FLAG O GO NAO SAI. Faltou na primeira execucao (19/12) e a
# coluna 14 do TSV veio "-" em todas as linhas, com o XML tambem sem nenhum
# <go-xref>. As amostras atuais NAO foram reprocessadas por causa disso: o GO que
# o InterProScan reporta vem de um mapeamento IPR -> GO que ja' temos em
# data/dbs/funannotate/interpro.xml, e scripts/anotacao/monta_go.py o reconstroi
# offline. Reprocessar custaria 4-10 h por amostra para o mesmo resultado.
#
# --disable-precalc: as nossas proteinas sao ineditas e nao estao no servico de
# pre-calculo do EBI. Consultar o servico so gastaria tempo e rede para receber
# "nao encontrado" 5.348 vezes - e vazaria as sequencias para fora.
# ------------------------------------------------------------------------------
rule interproscan:
    input:
        prot = "results/03_annotation/{sample}/{sample}.proteins.fa",
        ipr = lambda w: func_cfg("interproscan_dir")
    output:
        xml = "results/04_funcional/{sample}/iprscan/{sample}.xml",
        tsv = "results/04_funcional/{sample}/iprscan/{sample}.tsv"
    params:
        appl = lambda w: func_cfg("interproscan_appl"),
        base = "results/04_funcional/{sample}/iprscan/{sample}"
    threads: 12
    log:
        "results/logs/07c_interproscan_{sample}.log"
    shell:
        """
        exec > {log} 2>&1
        set -euo pipefail
        mkdir -p $(dirname {params.base})
        TMP=$(mktemp -d)
        trap 'rm -rf "$TMP"' EXIT

        # o InterProScan precisa de caminho ABSOLUTO: ele faz cd para o proprio
        # diretorio de instalacao antes de rodar, e caminho relativo se perde
        ABS_IN=$(readlink -f {input.prot})
        ABS_BASE=$(readlink -f $(dirname {params.base}))/{wildcards.sample}

        ( cd {input.ipr} && ./interproscan.sh \\
            -i "$ABS_IN" \\
            -b "$ABS_BASE" \\
            -f XML,TSV \\
            -appl {params.appl} \\
            -T "$TMP" \\
            --goterms --pathways \\
            --disable-precalc \\
            --cpu {threads} )

        echo "[OK] assinaturas: $(wc -l < {output.tsv}) linhas, \
$(cut -f1 {output.tsv} | sort -u | wc -l) proteinas com acerto"
        """


# ------------------------------------------------------------------------------
# 7d) Reconsolidacao: funannotate annotate com TODA a evidencia
#
# Sem esta regra, as tres analises acima ficam como arquivos soltos e NAO entram
# na anotacao oficial do genoma nem nos arquivos de submissao.
#
# ARMADILHA JA' DOCUMENTADA, e que morde de novo: o funannotate 1.8.9 IGNORA o
# `-o` e deriva o diretorio de saida da localizacao do GFF, enquanto imprime
# "completed successfully". A regra realoca annotate_results, como a 04 faz.
# ------------------------------------------------------------------------------
rule funannotate_annotate_completo:
    input:
        predict = "results/03_annotation/{sample}/03_predict",
        masked = "results/03_annotation/{sample}/02_masked.fasta",
        eggnog = "results/04_funcional/{sample}/eggnog/{sample}.emapper.annotations",
        iprscan = "results/04_funcional/{sample}/iprscan/{sample}.xml",
        antismash = "results/04_funcional/{sample}/antismash",
        go = "results/04_funcional/{sample}/go/{sample}_go.annotations.txt",
        db = lambda w: config["annotation"]["funannotate_db"]
    output:
        outdir = directory("results/03_annotation/{sample}/05_annotate_completo")
    container:
        config["containers"]["funannotate"]
    params:
        especie = lambda w: annot_cfg(w.sample, "species"),
        isolado = lambda w: annot_cfg(w.sample, "isolate") or w.sample,
        busco_db = config["annotation"]["busco_db"],
        tabela = lambda w: annot_cfg(w.sample, "genetic_code")
    threads: 10
    log:
        "results/logs/07d_annotate_completo_{sample}.log"
    shell:
        """
        exec > {log} 2>&1
        set -euo pipefail
""" + FUN_ENV + """
        # O preambulo FUN_ENV acima nao e' opcional. Esta regra foi escrita sem
        # ele e falhou no ULTIMO passo, depois de ja ter feito todo o trabalho
        # caro: "AUGUSTUS_CONFIG_PATH environmental variable not set, exiting".
        # O funannotate anota proteina com modelos BUSCO no fim, e esse passo
        # chama o Augustus - mesmo sem predicao de gene nenhuma.
        rm -rf {output.outdir}
        mkdir -p {output.outdir}

        GFF=$(ls {input.predict}/predict_results/*.gff3 | head -1)
        AS=$(ls {input.antismash}/*region*.gbk 2>/dev/null | head -1 || true)
        ARGS_AS=""
        if [ -n "$AS" ]; then
            ARGS_AS="--antismash $(ls {input.antismash}/*.gbk | head -1)"
            echo "[INFO] antismash: $ARGS_AS"
        else
            echo "[AVISO] nenhuma regiao de metabolito secundario encontrada;"
            echo "        seguindo SEM --antismash. Isso e' resultado, nao erro:"
            echo "        levedura costuma ter pouquissimo metabolismo secundario."
        fi

        funannotate annotate \\
            --gff "$GFF" --fasta {input.masked} \\
            --species "{params.especie}" --isolate "{params.isolado}" \\
            --eggnog {input.eggnog} \\
            --iprscan {input.iprscan} \\
            --annotations {input.go} \\
            $ARGS_AS \\
            --busco_db {params.busco_db} \\
            --cpus {threads} \\
            -o {output.outdir}

        # o -o e' ignorado: localiza onde o funannotate REALMENTE escreveu
        if [ ! -d {output.outdir}/annotate_results ]; then
            REAL=$(dirname "$GFF")/../annotate_results
            [ -d "$REAL" ] || REAL=$(find results/03_annotation/{wildcards.sample} \\
                -maxdepth 3 -name annotate_results -newer {input.eggnog} | head -1)
            [ -n "$REAL" ] && [ -d "$REAL" ] \\
                || {{ echo "[ERRO] annotate_results nao encontrado"; exit 1; }}
            echo "[INFO] realocando de $REAL"
            mv "$REAL" {output.outdir}/annotate_results
            mv "$(dirname "$REAL")/annotate_misc" {output.outdir}/ 2>/dev/null || true
        fi

        if [ "{params.tabela}" != "1" ]; then
            cat > {output.outdir}/LEIA-ME_TRADUCAO.txt <<'AVISO'
ATENCAO: esta amostra usa tabela de traducao {params.tabela} (CUG=Ser), mas o
funannotate trabalha sempre em tabela 1. As BUSCAS funcionais correram sobre o
proteoma CORRETO ({wildcards.sample}.proteins.fa, tabela da amostra) - isto foi garantido
de proposito. Mas o .gbk e o .tbl aqui dentro saem com a traducao de tabela 1 e
NAO devem ser submetidos como estao.
AVISO
            echo "[AVISO] tabela {params.tabela}: sentinela gravada"
        fi
        echo "[OK] $(ls {output.outdir}/annotate_results | wc -l) arquivos"
        """


# ------------------------------------------------------------------------------
# 7e) Gene Ontology, montado a partir do eggNOG e do InterProScan
#
# POR QUE E' UMA REGRA SEPARADA, e nao algo que o funannotate faz: ele NAO faz. A
# coluna `GO Terms` da tabela saiu zerada nas tres amostras mesmo com as duas
# ferramentas rodadas. Medido nos arquivos intermediarios: annotations.iprscan.txt
# vira so `db_xref` e annotations.eggnog.txt vira `note` + `EC_number`. A coluna
# existe no formato de saida, mas o funannotate 1.8.9 nunca a preenche.
#
# DUAS SAIDAS, com publicos diferentes:
#   - a TABELA traz todos os pares proteina-GO (382 mil em SF104), que e' o fecho
#     ancestral propagado do eggNOG. E' o que analise de enriquecimento espera.
#   - o arquivo de --annotations traz SO os termos ancorados num dominio InterPro
#     detectado naquela proteina (9.733 em SF104). Despejar o fecho inteiro no
#     .gbk de submissao afirmaria precisao que o dado nao tem.
#
# SEM container: o script e' Python puro do host e le dois arquivos do banco do
# funannotate (interpro.xml para o mapa IPR->GO, go.obo para a categoria).
# ------------------------------------------------------------------------------
rule go_terms:
    input:
        eggnog = "results/04_funcional/{sample}/eggnog/{sample}.emapper.annotations",
        iprscan = "results/04_funcional/{sample}/iprscan/{sample}.tsv",
        db = lambda w: config["annotation"]["funannotate_db"]
    output:
        tabela = "results/04_funcional/{sample}/go/{sample}_go.tsv",
        annots = "results/04_funcional/{sample}/go/{sample}_go.annotations.txt"
    log:
        "results/logs/07e_go_{sample}.log"
    shell:
        """
        exec > {log} 2>&1
        set -euo pipefail
        mkdir -p $(dirname {output.tabela})
        python3 scripts/anotacao/monta_go.py \\
            --eggnog {input.eggnog} \\
            --iprscan-tsv {input.iprscan} \\
            --interpro-xml {input.db}/interpro.xml \\
            --go-obo {input.db}/go.obo \\
            --out-tabela {output.tabela} \\
            --out-annotations {output.annots}
        """
