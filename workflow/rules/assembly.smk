# ==============================================================================
# assembly.smk 
# contains the rules necessary for QC and assembly. gets called by snakefile
# ==============================================================================

import os


# downloads busco lineage db for lineages specified in samples.tsv
# A data de release NAO pode ser hardcoded: o ezlab republica as lineages
# periodicamente (odb12 ja convive com odb10), entao ela e' resolvida
# dinamicamente a partir do manifest file_versions.tsv.
rule download_busco_lineage:
    output:
        lineage_dir = directory("data/dbs/busco/lineages/{lineage}")
    params:
        manifest = "data/dbs/busco/file_versions.tsv",
        mirrors  = "https://busco-data.ezlab.org/v5/data https://busco-data2.ezlab.org/v5/data"
    log:
        "results/logs/dbs/busco_download_{lineage}.log"
    shell:
        """
        exec > {log} 2>&1
        set -euo pipefail
        mkdir -p data/dbs/busco/lineages

        # 1) manifest de versoes, com fallback entre mirrors
        if [ ! -s "{params.manifest}" ]; then
            for M in {params.mirrors}; do
                echo "[INFO] baixando manifest de $M"
                wget -q -O "{params.manifest}" "$M/file_versions.tsv" && break || true
            done
        fi
        if [ ! -s "{params.manifest}" ]; then
            echo "[ERRO] nao foi possivel obter file_versions.tsv de nenhum mirror" >&2
            exit 1
        fi

        # 2) resolve a data de release desta lineage no manifest
        DATE=$(awk -F'\t' -v l="{wildcards.lineage}" '$1==l {{print $2; exit}}' "{params.manifest}")
        if [ -z "$DATE" ]; then
            echo "[ERRO] lineage '{wildcards.lineage}' nao consta no manifest BUSCO." >&2
            echo "[DICA] lineages disponiveis com prefixo parecido:" >&2
            awk -F'\t' -v p="$(echo {wildcards.lineage} | cut -c1-6)" \
                'index($1,p)==1 {{print "       " $1 "  (" $2 ")"}}' "{params.manifest}" >&2
            echo "[DICA] se a lineage e' nova, apague {params.manifest} para rebaixar o manifest." >&2
            exit 1
        fi
        echo "[INFO] {wildcards.lineage} -> release $DATE"

        # 3) download + extracao, com fallback entre mirrors
        OK=0
        for M in {params.mirrors}; do
            URL="$M/lineages/{wildcards.lineage}.${{DATE}}.tar.gz"
            echo "[INFO] tentando $URL"
            if wget -qO- "$URL" | tar -xz -C data/dbs/busco/lineages/; then
                OK=1
                break
            fi
            echo "[AVISO] falhou em $M"
        done
        [ "$OK" -eq 1 ] || {{ echo "[ERRO] download da lineage falhou em todos os mirrors" >&2; exit 1; }}

        test -s "{output.lineage_dir}/dataset.cfg"
        echo "[OK] {output.lineage_dir} pronto"
        """


# Entrega de sequenciamento usa .fq.gz ou .fastq.gz conforme o fornecedor.
# Em vez de editar a pipeline a cada dataset, a ENTRADA aceita as duas e as
# saidas internas ficam numa convencao canonica (.fastq.gz) - assim nenhum
# passo seguinte precisa saber como o arquivo original se chamava.
RAW_EXTS = (".fq.gz", ".fastq.gz")


def get_raw_read(sample, mate):
    """Localiza data/raw/<sample>_<mate>.{fq,fastq}.gz, exigindo exatamente um."""
    hits = [f"data/raw/{sample}_{mate}{e}" for e in RAW_EXTS
            if os.path.exists(f"data/raw/{sample}_{mate}{e}")]
    if len(hits) > 1:
        raise ValueError(
            f"Amostra '{sample}' mate {mate} existe em mais de uma extensao: "
            f"{hits}\nRemova a duplicata - nao da' para saber qual e' a correta."
        )
    if not hits:
        # devolve o nome canonico para o Snakemake reportar MissingInput normalmente
        return f"data/raw/{sample}_{mate}.fastq.gz"
    return hits[0]


# ==============================================================================
# PROVENIENCIA: registra o md5 das entradas brutas.
# Calcular hash de arquivo NAO depende de formato - le bytes e devolve o
# digest. Isso vale para qualquer sequenciador, hoje e depois.
#
# O que varia entre fornecedores e' o arquivo de checksums DELES (nome,
# ordem das colunas, caminhos). Por isso a conferencia contra o fornecedor
# fica em scripts/verify_delivery.sh, fora do DAG: se o proximo fornecedor
# usar outro layout, a pipeline nao para por causa disso.
#
# Custo: segundos por amostra em NVMe. O valor e' poder provar, depois da
# publicacao, exatamente quais bytes entraram na analise.
# ==============================================================================
rule record_input_checksums:
    input:
        r1 = lambda wildcards: get_raw_read(wildcards.sample, 1),
        r2 = lambda wildcards: get_raw_read(wildcards.sample, 2)
    output:
        md5 = "provenance/checksums/{sample}.md5"
    log:
        "results/logs/00_checksum_{sample}.log"
    shell:
        """
        exec > {log} 2>&1
        set -euo pipefail
        mkdir -p $(dirname {output.md5})
        md5sum {input.r1} {input.r2} > {output.md5}
        cat {output.md5}
        """


# trimming and pre-processing
rule fastp:
    input:
        r1 = lambda wildcards: get_raw_read(wildcards.sample, 1),
        r2 = lambda wildcards: get_raw_read(wildcards.sample, 2)
    output:
        r1_clean = "results/01_clean_data/{sample}_1.fastq.gz",
        r2_clean = "results/01_clean_data/{sample}_2.fastq.gz",
        html_report = "results/qc_reports/fastp/{sample}_fastp.html",
        json_report = "results/qc_reports/fastp/{sample}_fastp.json"
    params:
        qual = config["fastp"]["qual_threshold"],
        length = config["fastp"]["min_length"]
    container:
        config["containers"]["fastp"]
    threads: 4
    log:
        "results/logs/01_fastp_{sample}.log"
    shell:
        """
        fastp \
            -i {input.r1} -I {input.r2} \
            -o {output.r1_clean} -O {output.r2_clean} \
            -h {output.html_report} -j {output.json_report} \
            -q {params.qual} -l {params.length} \
            --detect_adapter_for_pe \
            -c \
            --thread {threads} \
            2> {log}
        """


# DECONTAMINATION ROUTING
# Evaluates 'decontaminate_human' column in samples.tsv to determine input path.
def get_clean_reads(wildcards):
    """
    Dynamically routes clean FASTQs depending on whether host decontamination
    was requested for the given sample.

    Consumida por downsample_reads e por kmc_histogram: ambas querem "as reads
    limpas, ja depletadas de hospedeiro se a amostra pediu".
    """
    host_status = str(samples_df.loc[wildcards.sample, "decontaminate_human"]).strip().lower()
    
    if host_status in ["human", "yes", "true"]:
        # Hostile appends '.clean_1' and '.clean_2' to the original input basenames
        return {
            "r1": f"results/01b_decontam/{wildcards.sample}_1.clean_1.fastq.gz",
            "r2": f"results/01b_decontam/{wildcards.sample}_2.clean_2.fastq.gz"
        }
    else:
        # Bypass decontamination and consume fastp clean reads directly
        return {
            "r1": f"results/01_clean_data/{wildcards.sample}_1.fastq.gz",
            "r2": f"results/01_clean_data/{wildcards.sample}_2.fastq.gz"
        }


# Retorna o JSON do hostile apenas se a amostra pediu depleção de hospedeiro.
# Usado como input condicional de custom_report: torna a dependencia explicita
# no DAG em vez de o script remontar o caminho na mao.
def get_hostile_json(wildcards):
    host_status = str(samples_df.loc[wildcards.sample, "decontaminate_human"]).strip().lower()
    if host_status in ["human", "yes", "true"]:
        return [f"results/qc_reports/hostile/{wildcards.sample}_hostile.json"]
    return []


# HOSTILE DECONTAMINATION
# Removes human host reads using masked T2T-CHM13v2.0 index and Bowtie2.
rule hostile_decontam:
    input:
        r1 = "results/01_clean_data/{sample}_1.fastq.gz",
        r2 = "results/01_clean_data/{sample}_2.fastq.gz"
    output:
        r1 = "results/01b_decontam/{sample}_1.clean_1.fastq.gz",
        r2 = "results/01b_decontam/{sample}_2.clean_2.fastq.gz",
        json_log = "results/qc_reports/hostile/{sample}_hostile.json"
    container:
        config["containers"]["hostile"]
    params:
        cache_dir = "data/dbs/hostile",
        index = "human-t2t-hla",
        out_dir = "results/01b_decontam"
    threads: 8
    log:
        "results/logs/01b_hostile_{sample}.log"
    shell:
        """
        # Override default user home cache directory to project workspace
        export HOSTILE_CACHE_DIR="{params.cache_dir}"

        hostile clean \
            --fastq1 {input.r1} \
            --fastq2 {input.r2} \
            --aligner bowtie2 \
            --index {params.index} \
            --output {params.out_dir} \
            --threads {threads} \
            --airplane \
            --force \
            > {output.json_log} 2> {log}
        """


# DOWNSAMPLING
# Normalizes sequencing depth across samples prior to de novo assembly.
rule downsample_reads:
    input:
        unpack(get_clean_reads)
    output:
        r1 = "results/01c_downsample/{sample}_1.fastq.gz",
        r2 = "results/01c_downsample/{sample}_2.fastq.gz"
    container:
        config["containers"]["seqtk"]
    params:
        target = lambda wildcards: samples_df.loc[wildcards.sample, "downsample_to"],
        # Caminhos relativos calculados em Python: o 'ln' do container seqtk e'
        # BusyBox e nao suporta --relative. Symlink relativo mantem results/ relocavel.
        rel_r1 = lambda wildcards, input, output: os.path.relpath(input.r1, os.path.dirname(output.r1)),
        rel_r2 = lambda wildcards, input, output: os.path.relpath(input.r2, os.path.dirname(output.r2))
    threads: 2
    log:
        "results/logs/01c_downsample_{sample}.log"
    shell:
        """
        if [ "{params.target}" == "none" ]; then
            ln -sf {params.rel_r1} {output.r1}
            ln -sf {params.rel_r2} {output.r2}
        else
            # Sample reads randomly with fixed seed (42) for reproducibility
            seqtk sample -s 42 {input.r1} {params.target} | gzip > {output.r1}
            seqtk sample -s 42 {input.r2} {params.target} | gzip > {output.r2}
        fi
        """

# ==============================================================================
# CARACTERIZACAO DO GENOMA POR K-MEROS (pre-montagem)
# Com especie inedita nao se sabe o tamanho esperado do genoma nem a heterozigose,
# entao nao existe baseline para dizer se a montagem saiu certa. O espectro de
# k-meros das reads responde isso SEM depender da montagem: tamanho haploide,
# heterozigose, fracao repetitiva e cobertura.
#
# Roda sobre as reads limpas COMPLETAS, nao as downsampled: subamostrar desloca
# os picos de cobertura do espectro e invalida o ajuste do modelo.
# ==============================================================================
rule kmc_histogram:
    input:
        unpack(get_clean_reads)
    output:
        histo = "results/qc_reports/genomescope/{sample}/{sample}.histo"
    container:
        config["containers"]["kmc"]
    params:
        k = config["genomescope"]["kmer"],
        max_count = config["genomescope"]["max_kmer_count"],
        mem_gb = config["genomescope"]["kmc_mem_gb"],
        tmpdir = "results/qc_reports/genomescope/{sample}/kmc_tmp",
        prefix = "results/qc_reports/genomescope/{sample}/kmc_{sample}"
    threads: 8
    resources:
        mem_mb = config["genomescope"]["kmc_mem_gb"] * 1024
    log:
        "results/logs/01d_kmc_{sample}.log"
    shell:
        """
        exec > {log} 2>&1
        set -euo pipefail
        mkdir -p {params.tmpdir}

        # KMC le fastq.gz nativamente; recebe a lista de arquivos via @arquivo
        FILELIST={params.tmpdir}/input_files.txt
        printf '%s\n%s\n' {input.r1} {input.r2} > $FILELIST

        # -ci1 mantem k-meros de frequencia 1 (o pico de erro e' necessario para
        #      o GenomeScope separar erro de sinal real)
        # -cs  teto de contagem: sem ele a cauda repetitiva satura
        kmc -k{params.k} -t{threads} -m{params.mem_gb} \
            -ci1 -cs{params.max_count} \
            @$FILELIST {params.prefix} {params.tmpdir}

        kmc_tools transform {params.prefix} histogram {output.histo} -cx{params.max_count}

        rm -rf {params.tmpdir} {params.prefix}.kmc_pre {params.prefix}.kmc_suf
        test -s {output.histo}
        echo "[OK] histograma de {params.k}-meros gerado"
        """


# Ajusta o modelo de GenomeScope2 ao espectro de k-meros.
# NAO e' fatal se o modelo nao convergir: cobertura baixa ou espectro atipico
# fazem o ajuste falhar, e isso nao pode derrubar a run inteira. Nesse caso
# grava um summary marcado como nao-convergido e a pipeline segue.
rule genomescope:
    input:
        histo = "results/qc_reports/genomescope/{sample}/{sample}.histo"
    output:
        summary = "results/qc_reports/genomescope/{sample}/summary.txt"
    container:
        config["containers"]["genomescope2"]
    params:
        outdir = "results/qc_reports/genomescope/{sample}",
        k = config["genomescope"]["kmer"],
        ploidy = config["genomescope"]["ploidy"]
    log:
        "results/logs/01e_genomescope_{sample}.log"
    shell:
        """
        exec > {log} 2>&1
        set -uo pipefail
        # sem -n: os arquivos saem com nome padrao (summary.txt, plot.png),
        # o diretorio ja identifica a amostra
        if genomescope2 -i {input.histo} -o {params.outdir} \
                        -k {params.k} -p {params.ploidy}; then
            echo "[OK] modelo ajustado (k={params.k}, ploidia={params.ploidy})"
        else
            echo "[AVISO] GenomeScope2 nao convergiu para {wildcards.sample}."
            echo "[AVISO] Causas comuns: cobertura insuficiente, excesso de erro,"
            echo "[AVISO] ou ploidia diferente de {params.ploidy}."
        fi

        # garante o output mesmo sem convergencia, para nao derrubar o relatorio
        if [ ! -s {output.summary} ]; then
            echo "GenomeScope2 did not converge" > {output.summary}
        fi
        """


# assembly
rule spades:
    input:
        r1 = "results/01c_downsample/{sample}_1.fastq.gz",
        r2 = "results/01c_downsample/{sample}_2.fastq.gz"
    output:
        contigs = "results/02_assembly/{sample}/contigs.fasta",
        scaffolds = "results/02_assembly/{sample}/scaffolds.fasta"
    container:
        config["containers"]["spades"]
    params:
        outdir = "results/02_assembly/{sample}",
        # locates mode from samples.tsv
        mode = lambda wildcards: samples_df.loc[wildcards.sample, "spades_mode"],
        # selects k-mer sizes from samples.tsv. works for both auto and specified k values
        kmers = lambda wildcards: "" if str(samples_df.loc[wildcards.sample, "spades_k"]).strip() == "auto" else f"-k {samples_df.loc[wildcards.sample, 'spades_k']}",
        # Lógica para corte de cobertura ()
        cov = lambda wildcards: "" if str(samples_df.loc[wildcards.sample, "cov_cutoff"]).strip() == "auto" else f"--cov-cutoff {samples_df.loc[wildcards.sample, 'cov_cutoff']}",
        mem_gb = config["spades"]["mem_gb"]
    threads: 8
    # Declarar mem_mb permite ao Snakemake serializar as montagens em vez de
    # rodar varias em paralelo e estourar a RAM:
    #   snakemake ... --cores 8 --resources mem_mb=5500
    resources:
        mem_mb = config["spades"]["mem_gb"] * 1024
    log:
        "results/logs/02_spades_{sample}.log"
    shell:
        """
        spades.py \
            -1 {input.r1} -2 {input.r2} \
            -o {params.outdir} \
            -t {threads} \
            -m {params.mem_gb} \
            {params.mode} \
            {params.kmers} \
            {params.cov} \
            > {log} 2>&1
        """

# REMOVE CONTIGS PEQUENAS (MENORES DE 500pb) 
rule filter_contigs:
    input:
        scaffolds = "results/02_assembly/{sample}/scaffolds.fasta"
    output:
        filtered = "results/02_assembly/{sample}/scaffolds_filtered.fasta"
    container:
        config["containers"]["seqtk"]
    params:
        min_len = lambda wildcards: samples_df.loc[wildcards.sample, "filter_len"]
    log:
        "results/logs/02b_filter_{sample}.log"
    shell:
        """
        seqtk seq -L {params.min_len} {input.scaffolds} > {output.filtered} 2> {log}
        """


# POLISHING
# Refines the assembly by correcting base errors and small indels using the original short reads.
rule pypolca:
    input:
        assembly = "results/02_assembly/{sample}/scaffolds_filtered.fasta",
        r1 = "results/01c_downsample/{sample}_1.fastq.gz",
        r2 = "results/01c_downsample/{sample}_2.fastq.gz"
    output:
        corrected = "results/02_assembly/{sample}/pypolca/{sample}_corrected.fasta",
        report = "results/02_assembly/{sample}/pypolca/{sample}.report"
    container:
        config["containers"]["pypolca"]
    params:
        outdir = "results/02_assembly/{sample}/pypolca",
        prefix = "{sample}"
    threads: 8
    log:
        "results/logs/02c_pypolca_{sample}.log"
    shell:
        """
        pypolca run \
            -a {input.assembly} \
            -1 {input.r1} \
            -2 {input.r2} \
            -t {threads} \
            -o {params.outdir} \
            -p {params.prefix} \
            --careful \
            -f \
            > {log} 2>&1
        """


# Chamada so se a amostra tiver algo diferente de "none" na coluna "reference_genome" em samples.tsv
# RagTag usa um genoma de referência pra montar os scaffolds
rule ragtag_scaffold:
    input:
        assembly = "results/02_assembly/{sample}/pypolca/{sample}_corrected.fasta", # << AQUI
        reference = lambda wildcards: samples_df.loc[wildcards.sample, "reference_genome"]
    output:
        scaffolded = "results/02_assembly/{sample}/ragtag_output/ragtag.scaffold.fasta"
    container:
        config["containers"]["ragtag"]
    params:
        outdir = "results/02_assembly/{sample}/ragtag_output"
    threads: 4
    log:
        "results/logs/02c_ragtag_{sample}.log"
    shell:
        """
        ragtag.py scaffold {input.reference} {input.assembly} -o {params.outdir} -t {threads} -u > {log} 2>&1
        """

# Padroniza o nome do arquivo final pra aceitar tanto 
# o resultado do RagTag quanto do seqtk 
rule unify_assembly:
    input:
        # se for "none", pega do seqtk. Se não, pega do RagTag
        lambda wildcards: (
            "results/02_assembly/{sample}/ragtag_output/ragtag.scaffold.fasta"
            if str(samples_df.loc[wildcards.sample, "reference_genome"]).strip().lower() != "none"
            else "results/02_assembly/{sample}/pypolca/{sample}_corrected.fasta" # << AQUI
        )
    output:
        final_assembly = "results/02_assembly/{sample}/final_assembly.fasta"
    params:
        rel_src = lambda wildcards, input, output: os.path.relpath(input[0], os.path.dirname(output.final_assembly))
    shell:
        """
        # Symlink relativo com nome unificado (relativo => results/ pode ser movido)
        ln -sf {params.rel_src} {output.final_assembly}
        """


# Checks for contamination 
rule kraken2:
    input:
        assembly = "results/02_assembly/{sample}/final_assembly.fasta"
    output:
        report = "results/qc_reports/kraken2/{sample}_kraken2_report.txt",
        output_txt = "results/qc_reports/kraken2/{sample}_kraken2_output.txt"
    container:
        config["containers"]["kraken2"]
    params:
        db = config["kraken2"]["db"],
        mem = config["kraken2"]["mem"]
    threads: 4
    log:
        "results/logs/03b_kraken2_{sample}.log"
    shell:
        """
        kraken2 \
            --db {params.db} \
            --threads {threads} \
            {params.mem} \
            --report {output.report} \
            --output {output.output_txt} \
            {input.assembly} \
            > {log} 2>&1
        """

rule quast:
    input:
        assembly = "results/02_assembly/{sample}/final_assembly.fasta"
    output:
        report = "results/qc_reports/quast/{sample}/report.tsv"
    container:
        config["containers"]["quast"]
    params:
        outdir = "results/qc_reports/quast/{sample}"
    threads: 4
    log:
        "results/logs/03_quast_{sample}.log"
    shell:
        """
        quast.py {input.assembly} \
                 -o {params.outdir} \
                 -t {threads} \
                 --eukaryote \
                 > {log} 2>&1
        """



rule busco:
    input:
        assembly = "results/02_assembly/{sample}/final_assembly.fasta",
        lineage_db = lambda wildcards: f"data/dbs/busco/lineages/{samples_df.loc[wildcards.sample, 'busco_lineage']}"
    output:
        summary = "results/qc_reports/busco/{sample}/short_summary.specific.{lineage}.{sample}.txt"
    container:
        config["containers"]["busco"]
    params:
        out_path = "results/qc_reports/busco",
        lineage = lambda wildcards: samples_df.loc[wildcards.sample, "busco_lineage"]
    threads: 8
    log:
        "results/logs/03_busco_{sample}_{lineage}.log"
    shell:
        """
        # Force Python unbuffered logging and limit OpenMP threads to prevent deadlocks
        export PYTHONUNBUFFERED=1
        export OMP_NUM_THREADS={threads}

        # --skip_bbtools: evita a EXECUCAO do bbtools (java), cujas estatisticas
        # sao redundantes aqui - o QUAST ja as fornece.
        # ATENCAO: esta flag NAO evita o travamento do java. O BUSCO 6 chama
        # 'stats.sh --version' na inicializacao, antes da flag ter efeito, e o
        # java trava ao ler o JDK de um SIF montado por squashfuse_ll (FUSE
        # single-threaded nao aguenta as leituras concorrentes do java).
        # Quem resolve isso e' APPTAINER_UNSQUASH=1, definido em
        # run_detached.sh. Sem essa variavel, esta regra trava indefinidamente.
        busco -i {input.assembly} \
              -l {input.lineage_db} \
              -o {wildcards.sample} \
              --out_path {params.out_path} \
              --download_path data/dbs/busco \
              --offline \
              --opt-out-run-stats \
              --skip_bbtools \
              -m genome \
              -c {threads} \
              -f \
              > {log} 2>&1

        # --------------------------------------------------------------------
        # LIMPEZA: quase toda a saida do BUSCO e' intermediario descartavel.
        # Medido num genoma de levedura: 977 MB por taxon, dos quais o log
        # 'miniprot_align_*_out.log' sozinho tem 657 MB (despejo bruto do
        # alinhador) e tmp/ tem 175 MB; o que presta sao 18 MB. Preservamos os
        # arquivos pequenos de analise (short_summary 4 KB, full_table 348 KB,
        # missing_busco_list). Com 4 amostras e, depois, dezenas de taxons na
        # filogenomica, isso e' a diferenca entre caber e nao caber no disco.
        # --------------------------------------------------------------------
        OUT="{params.out_path}/{wildcards.sample}"
        rm -f  "$OUT"/logs/miniprot_align_*_out.log
        rm -rf "$OUT"/tmp
        rm -rf "$OUT"/run_*/miniprot_output
        rm -rf "$OUT"/run_*/hmmer_output
        rm -rf "$OUT"/run_*/busco_sequences/multi_copy_busco_sequences
        rm -rf "$OUT"/run_*/busco_sequences/fragmented_busco_sequences
        # este modulo nao consome as sequencias, apenas o short_summary
        rm -rf "$OUT"/run_*/busco_sequences
        echo "[INFO] BUSCO pos-limpeza: $(du -sh "$OUT" 2>/dev/null | cut -f1)"
        """

        
rule multiqc:
    input:
        fastp = expand("results/qc_reports/fastp/{sample}_fastp.json", sample=SAMPLES),
        quast = expand("results/qc_reports/quast/{sample}/report.tsv", sample=SAMPLES),
        busco = BUSCO_OUTPUTS,
        kraken = expand("results/qc_reports/kraken2/{sample}_kraken2_report.txt", sample=SAMPLES)
    output:
        report = "results/qc_reports/multiqc/multiqc_report.html"
    container:
        config["containers"]["multiqc"]
    params:
        search_dir = "results/qc_reports",
        outdir = "results/qc_reports/multiqc"
    log:
        "results/logs/05_multiqc.log"
    shell:
        """
        multiqc {params.search_dir} \
            -o {params.outdir} \
            -f \
            > {log} 2>&1
        """


# Apaga os arquivos intermediarios gerados pelo spades
# Eles ficam em pastas como K21/ e K33/
rule clean_spades_intermediates:
    input:
        "results/02_assembly/{sample}/scaffolds.fasta"
    output:
        # Cria um arquivo sinal
        touch("results/02_assembly/{sample}/.cleaned")
    log:
        "results/logs/02d_clean_spades_{sample}.log"
    shell:
        """
        exec > {log} 2>&1
        rm -rvf results/02_assembly/{wildcards.sample}/K[0-9]*
        rm -rvf results/02_assembly/{wildcards.sample}/tmp
        """



# Generates both a human-readable text report and a programmatic TSV line for each sample.
# Aggregating metrics across multiple tools (Fastp, Quast, Kraken, BUSCO) into a single 
# step ensures that downstream analysis doesn't require parsing raw tool outputs manually.
rule custom_report:
    input:
        quast = "results/qc_reports/quast/{sample}/report.tsv",
        busco = lambda wildcards: f"results/qc_reports/busco/{wildcards.sample}/short_summary.specific.{samples_df.loc[wildcards.sample, 'busco_lineage']}.{wildcards.sample}.txt",
        fastp = "results/qc_reports/fastp/{sample}_fastp.json",
        kraken = "results/qc_reports/kraken2/{sample}_kraken2_report.txt",
        pypolca = "results/02_assembly/{sample}/pypolca/{sample}.report",
        genomescope = "results/qc_reports/genomescope/{sample}/summary.txt",
        hostile = get_hostile_json
    output:
        report = "results/qc_reports/{sample}_assembly_summary.txt",
        tsv_line = "results/qc_reports/{sample}_summary_line.tsv"
    params:
        mode = lambda wildcards: samples_df.loc[wildcards.sample, "spades_mode"],
        kmers = lambda wildcards: samples_df.loc[wildcards.sample, "spades_k"],
        filter_len = lambda wildcards: samples_df.loc[wildcards.sample, "filter_len"],
        host = lambda wildcards: samples_df.loc[wildcards.sample, "decontaminate_human"],
        downsample = lambda wildcards: samples_df.loc[wildcards.sample, "downsample_to"],
        # "NONE" quando a amostra nao passou por depleção de hospedeiro
        hostile_json = lambda wildcards, input: (input.hostile[0] if input.hostile else "NONE")
    log:
        "results/logs/04_custom_report_{sample}.log"
    shell:
        """
        python3 scripts/generate_summary.py \
            {input.quast} \
            {input.busco} \
            {input.fastp} \
            {input.kraken} \
            {output.report} \
            {output.tsv_line} \
            {wildcards.sample} \
            {params.mode} \
            "{params.kmers}" \
            {params.filter_len} \
            {params.host} \
            {params.downsample} \
            {input.pypolca} \
            {params.hostile_json} \
            {input.genomescope} \
            2> {log}
        """


# Implements a persistent data-logging architecture. 
# Bioinformatics working directories (like results/) are ephemeral and often deleted 
# to save storage. This rule captures a permanent snapshot of the run's metadata, 
# configurations, and metrics in the project root, enabling longitudinal performance 
# tracking across different pipeline executions without risking data loss.
rule compile_run_history:
    input:
        txts = expand("results/qc_reports/{sample}_assembly_summary.txt", sample=SAMPLES),
        tsvs = expand("results/qc_reports/{sample}_summary_line.tsv", sample=SAMPLES)
    output:
        stamp = "run_history/run_latest.stamp",
        dashboard = "results/full_report.html"
    params:
        # arquiva o TSV de samples realmente usado na run (pode ser sobrescrito
        # por GENOMASLBCM_SAMPLES), nao o samples.tsv hardcoded
        samples_file = SAMPLES_FILE
    log:
        "results/logs/06_run_history.log"
    shell:
        """
        exec > {log} 2>&1
        mkdir -p run_history/capsules
        DATE_TAG=$(date +"%Y-%m-%d_%H-%M-%S")
        CAPSULE_DIR="run_history/capsules/run_${{DATE_TAG}}"
        mkdir -p $CAPSULE_DIR

        MASTER_TSV="run_history/master_assembly_log.tsv"
        HEADER="Sample\tRun_Timestamp\tHost_Remove\tHost_Removed_Reads\tDownsample_To\tSpades_Mode\tKmers\tMin_Contig\tReads_Raw\tReads_Clean\tQ30_Pct\tInsert_Size\tPolca_SNPs\tPolca_Indels\tPolca_QV\tGS_Haploid_Length\tGS_Heterozygosity\tGS_Repeat_Length\tGS_Model_Fit\tGS_Ploidy\tGS_Confidence\tAsm_vs_GS_Ratio\tUnclassified_Pct\tTop_Hit_1\tTop_Hit_2\tTotal_Length_bp\tContigs_>1k\tLargest_Contig\tN50\tL50\tGC_Pct\tBUSCO_C\tBUSCO_S\tBUSCO_D\tBUSCO_F\tBUSCO_M\tBUSCO_E"
        if [ ! -f "$MASTER_TSV" ]; then
            echo -e "$HEADER" > $MASTER_TSV
        fi

        # Guarda contra corrupcao silenciosa: se o header existente tem numero
        # de colunas diferente das linhas novas (p.ex. a pipeline passou a
        # registrar metricas novas), rotaciona o log antigo em vez de misturar
        # esquemas incompativeis no mesmo arquivo.
        # awk (nao head): com varias amostras {input.tsvs} e' multiplo e o head
        # imprimiria os separadores "==> arquivo <==" em vez do conteudo.
        NEW_COLS=$(awk -F'\t' 'FNR==1 {{print NF; exit}}' {input.tsvs})
        OLD_COLS=$(head -1 "$MASTER_TSV" | awk -F'\t' '{{print NF; exit}}')
        if [ "$OLD_COLS" != "$NEW_COLS" ]; then
            ROTATED="run_history/master_assembly_log.$(date +%Y-%m-%d_%H-%M-%S).cols${{OLD_COLS}}.tsv"
            echo "[AVISO] esquema do log mudou ($OLD_COLS -> $NEW_COLS colunas)."
            echo "[AVISO] log antigo preservado em $ROTATED"
            mv "$MASTER_TSV" "$ROTATED"
            echo -e "$HEADER" > $MASTER_TSV
        fi

        cat {input.tsvs} >> $MASTER_TSV

        cp {params.samples_file} $CAPSULE_DIR/
        cp config.yaml $CAPSULE_DIR/
        cp {input.txts} $CAPSULE_DIR/
        
        # Gera o Dashboard HTML interativo
        python3 scripts/build_html_report.py $MASTER_TSV {output.dashboard} {input.txts}
        
        # Salva uma cópia do dashboard na cápsula do tempo
        cp {output.dashboard} $CAPSULE_DIR/

        touch {output.stamp}
        """

