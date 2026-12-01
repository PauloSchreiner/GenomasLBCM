# ==============================================================================
# characterization.smk
# Caracterizacao pos-montagem, independente da anotacao: telomeros, mitogenoma
# e ANI. Barata e da' resultado publicavel antes de a anotacao terminar.
# ==============================================================================

import os


def carac(secao, chave):
    return config["characterization"][secao][chave]


# ------------------------------------------------------------------------------
# TELOMEROS
# Com montagem contigua (SF104: N50 1,33 Mb), identificar quais contigs tem
# repeticao telomerica nas DUAS pontas muda a descricao de "33 contigs" para
# "N cromossomos completos + M fragmentos" - afirmacao bem mais forte.
#
# Dois passos: 'tidk explore' descobre o motivo DE NOVO (nao assume TTAGGG,
# que varia entre leveduras) e o script localiza as extremidades.
# ------------------------------------------------------------------------------
rule telomere_explore:
    input:
        assembly = "results/02_assembly/{sample}/final_assembly.fasta"
    output:
        motifs = "results/qc_reports/telomeros/{sample}_motivos.tsv"
    container:
        config["containers"]["tidk"]
    params:
        kmin = carac("telomero", "kmer_min"),
        kmax = carac("telomero", "kmer_max")
    log:
        "results/logs/05_tidk_explore_{sample}.log"
    shell:
        """
        exec > {log} 2>&1
        set -euo pipefail
        mkdir -p $(dirname {output.motifs})
        tidk explore --minimum {params.kmin} --maximum {params.kmax} \\
            {input.assembly} > {output.motifs}
        echo "[OK] candidatos encontrados:"
        head -5 {output.motifs}
        """


rule telomere_report:
    input:
        assembly = "results/02_assembly/{sample}/final_assembly.fasta",
        motifs = "results/qc_reports/telomeros/{sample}_motivos.tsv"
    output:
        report = "results/qc_reports/telomeros/{sample}_telomeros.txt"
    params:
        janela = carac("telomero", "janela"),
        minc = carac("telomero", "min_copias")
    log:
        "results/logs/05_telomeros_{sample}.log"
    shell:
        """
        exec > {log} 2>&1
        set -uo pipefail
        # primeira linha de dados do tidk explore = motivo mais frequente.
        # Se o tidk nao achar nada, cai para TTAGGG (motivo canonico) apenas
        # para produzir um relatorio negativo informativo, em vez de falhar.
        MOT=$(awk 'NR>1 && $1 ~ /^[ACGT]+$/ {{print $1; exit}}' {input.motifs})
        if [ -z "$MOT" ]; then
            echo "[AVISO] tidk explore nao encontrou motivo; usando TTAGGG"
            MOT=TTAGGG
        fi
        echo "[INFO] motivo: $MOT"
        python3 scripts/telomere_report.py \\
            --assembly {input.assembly} --motif "$MOT" \\
            --window {params.janela} --min-copies {params.minc} \\
            --report {output.report}
        """


# ------------------------------------------------------------------------------
# MITOGENOMA
# Montado das READS, nao da montagem nuclear: o mitocondrio tem cobertura muito
# mais alta e o GetOrganelle explora isso. Unidade publicavel por si e util em
# filogenia.
# ------------------------------------------------------------------------------
rule getorganelle_setup:
    output:
        marca = "data/dbs/getorganelle/.configurado"
    container:
        config["containers"]["getorganelle"]
    params:
        tipo = carac("mitogenoma", "tipo")
    log:
        "results/logs/05_getorganelle_setup.log"
    shell:
        """
        exec > {log} 2>&1
        set -euo pipefail
        mkdir -p data/dbs/getorganelle
        export GETORG_PATH="$PWD/data/dbs/getorganelle"
        get_organelle_config.py -a {params.tipo} --config-dir "$GETORG_PATH"
        touch {output.marca}
        """


rule mitogenome:
    input:
        r1 = "results/01_clean_data/{sample}_1.fastq.gz",
        r2 = "results/01_clean_data/{sample}_2.fastq.gz",
        marca = "data/dbs/getorganelle/.configurado"
    output:
        outdir = directory("results/05_mitogenoma/{sample}")
    container:
        config["containers"]["getorganelle"]
    params:
        tipo = carac("mitogenoma", "tipo")
    threads: 4
    resources:
        mem_mb = 8000
    log:
        "results/logs/05_mitogenoma_{sample}.log"
    shell:
        """
        exec > {log} 2>&1
        set -uo pipefail
        export GETORG_PATH="$PWD/data/dbs/getorganelle"
        # -R 10: limite de rodadas de extensao. O mitogenoma fungico e' pequeno
        # (~20-100 kb) e cobertura alta, nao precisa de muitas rodadas.
        get_organelle_from_reads.py \\
            -1 {input.r1} -2 {input.r2} \\
            -o {output.outdir} -F {params.tipo} \\
            -R 10 -t {threads} --overwrite
        RC=$?
        # NAO fatal: montagem de organela falha com frequencia (cobertura
        # insuficiente, semente distante) e isso nao pode derrubar a run.
        if [ $RC -ne 0 ]; then
            echo "[AVISO] GetOrganelle nao completou (exit=$RC)."
            echo "[AVISO] Causas comuns: cobertura mitocondrial baixa ou"
            echo "[AVISO] semente distante demais do organismo."
            mkdir -p {output.outdir}
            echo "GetOrganelle nao completou (exit=$RC)" > {output.outdir}/FALHOU.txt
        fi
        ls -1 {output.outdir} | sed 's/^/    /'
        """


# ------------------------------------------------------------------------------
# ANI genoma-inteiro contra congeneres
# Complementa os marcadores: ITS e D1/D2 resolvem genero, ANI resolve especie.
# ------------------------------------------------------------------------------
def ani_taxa(sample):
    """Taxon(s) de referencia. Aceita string unica ou lista de especies.

    Lista com UM representante por especie e' preferivel a "N melhores por
    N50" quando o objetivo e' resolver complexo criptico: com 24 montagens de
    uma unica especie no genero, o criterio por N50 encheria o painel com ela
    so, e a comparacao nao discriminaria nada.
    """
    v = carac("ani", "por_amostra")[sample]
    return [v] if isinstance(v, str) else list(v)


rule fetch_ani_refs:
    output:
        lista = "data/referencias/{sample}/lista.tsv"
    params:
        taxa = lambda w: " ".join(f'"{t}"' for t in ani_taxa(w.sample)),
        # lista explicita de especies -> 1 por especie basta
        # taxon unico (genero)        -> usa n_refs
        n = lambda w: 1 if len(ani_taxa(w.sample)) > 1 else carac("ani", "n_refs"),
        outdir = "data/referencias/{sample}"
    log:
        "results/logs/05_ani_refs_{sample}.log"
    shell:
        """
        exec > {log} 2>&1
        set -uo pipefail
        mkdir -p {params.outdir}
        : > {output.lista}.parcial
        FALHAS=0
        for T in {params.taxa}; do
            echo "=== $T ==="
            # um taxon que falhe nao derruba o painel inteiro
            if python3 scripts/fetch_reference_genomes.py \
                 --taxon "$T" --n {params.n} \
                 --outdir {params.outdir} --lista {params.outdir}/_tmp.tsv; then
                tail -n +2 {params.outdir}/_tmp.tsv >> {output.lista}.parcial
            else
                echo "[AVISO] taxon '$T' falhou; seguindo com os demais"
                FALHAS=$((FALHAS+1))
            fi
        done
        rm -f {params.outdir}/_tmp.tsv
        {{ echo -e "accession\torganismo\tn50_scaffold\tcategoria\tarquivo"; \
           sort -u {output.lista}.parcial; }} > {output.lista}
        rm -f {output.lista}.parcial
        N=$(($(wc -l < {output.lista}) - 1))
        echo "[OK] $N referencias obtidas ($FALHAS taxa falharam)"
        [ "$N" -gt 0 ] || {{ echo "[ERRO] nenhuma referencia obtida" >&2; exit 1; }}
        """


rule fastani:
    input:
        assembly = "results/02_assembly/{sample}/final_assembly.fasta",
        lista = "data/referencias/{sample}/lista.tsv"
    output:
        report = "results/qc_reports/ani/{sample}_ani.txt"
    container:
        config["containers"]["fastani"]
    params:
        refdir = "data/referencias/{sample}"
    threads: 4
    log:
        "results/logs/05_fastani_{sample}.log"
    shell:
        """
        exec > {log} 2>&1
        set -euo pipefail
        mkdir -p $(dirname {output.report}) results/qc_reports/ani/tmp_{wildcards.sample}
        T=results/qc_reports/ani/tmp_{wildcards.sample}
        # fastANI nao le gzip: descomprime para um temporario
        : > $T/refs.txt
        for g in {params.refdir}/*.fna.gz; do
            [ -e "$g" ] || continue
            b=$(basename "$g" .fna.gz)
            gzip -dc "$g" > "$T/$b.fna"
            echo "$T/$b.fna" >> $T/refs.txt
        done
        N=$(wc -l < $T/refs.txt)
        echo "[INFO] referencias: $N"
        [ "$N" -gt 0 ] || {{ echo "[ERRO] nenhuma referencia baixada" >&2; exit 1; }}

        fastANI -q {input.assembly} --rl $T/refs.txt \\
                -o $T/bruto.tsv -t {threads}

        {{
          echo "ANI - {wildcards.sample}"
          echo "======================================================"
          echo ""
          printf "%-46s %8s %10s\\n" "referencia" "ANI%" "fragmentos"
          sort -k3 -rn $T/bruto.tsv | awk -F'\\t' '{{
            n=split($2,p,"/"); ref=p[n]; sub(/\\.fna$/,"",ref)
            printf "%-46s %8.2f %6d/%d\\n", substr(ref,1,46), $3, $4, $5 }}'
          echo ""
          echo "Referencia de interpretacao: ANI >= 95% e' tipicamente a mesma"
          echo "especie; 80-95% indica mesmo genero ou proximo. Abaixo de ~80%"
          echo "o fastANI perde sentido - use filogenomica."
          echo "======================================================"
        }} > {output.report}
        cat {output.report}
        rm -rf $T
        """
