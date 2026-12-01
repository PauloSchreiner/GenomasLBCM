#!/bin/bash
# ==============================================================================
# Identificacao multi-locos de um genoma contra um painel de material-tipo.
#
# Pipeline completo: extracao por homologia -> identidade par-a-par ->
# alinhamento por marcador -> supermatriz particionada -> arvores.
#
# POR QUE E' UM SCRIPT E NAO UM MODULO SNAKEMAKE: os parametros (margem de
# extracao, -task do BLAST, piso de marcadores) ainda estao sendo ajustados
# contra o resultado. Congelar isso numa regra agora so dificultaria a
# iteracao. Depois de estabilizado, migra.
#
# PADRAO DE CONTAINER: o Python roda no HOST e cada ferramenta entra por um
# wrapper no PATH. A alternativa - Python dentro do container - nao funciona:
# os containers BioContainers do blast e do emboss nao tem interprete Python.
#
# APPTAINER_UNSQUASH fica DESLIGADO aqui de proposito. Ele e' obrigatorio para
# ferramenta em java (BUSCO/InterProScan travam lendo o JDK via squashfuse),
# mas nenhuma ferramenta deste script e' java, e com ele ligado cada uma das
# ~240 chamadas de alinhamento re-extrairia o SIF inteiro.
# ==============================================================================
set -uo pipefail

AMOSTRA="${1:?uso: run_identificacao.sh <AMOSTRA> <ROTULO_QUERY> <MITOGENOMA|none>}"
ROTULO="${2:?rotulo da query (ex. R0003)}"
MITO="${3:-none}"

cd "$HOME/GenomasLBCM" || exit 1
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda activate genomas
export APPTAINER_CACHEDIR="$PWD/data/containers"
unset APPTAINER_UNSQUASH

C_BLAST="docker://quay.io/biocontainers/blast:2.16.0--h66d330f_4"
C_EMBOSS="docker://quay.io/biocontainers/emboss:6.6.0--h0f19ade_14"
C_MAFFT="docker://quay.io/biocontainers/mafft:7.525--h031d066_1"
C_CLIPKIT="docker://quay.io/biocontainers/clipkit:2.7.0--pyhdfd78af_0"
C_IQTREE="docker://quay.io/biocontainers/iqtree:3.1.4--h8471819_0"
C_BARRNAP="docker://quay.io/biocontainers/barrnap:1.10.6--pl5321hdfd78af_0"

WRAP="$PWD/.wrappers"; rm -rf "$WRAP"; mkdir -p "$WRAP"
mkwrap() {   # mkwrap <container> <binario>...
    local img="$1"; shift
    for b in "$@"; do
        printf '#!/bin/bash\nexec apptainer exec -B /tmp:/tmp -B %s:%s --pwd %s %s %s "$@"\n' \
            "$PWD" "$PWD" "$PWD" "$img" "$b" > "$WRAP/$b"
        chmod +x "$WRAP/$b"
    done
}
mkwrap "$C_BLAST"   blastn makeblastdb
mkwrap "$C_EMBOSS"  needle
mkwrap "$C_MAFFT"   mafft
mkwrap "$C_CLIPKIT" clipkit
mkwrap "$C_IQTREE"  iqtree3
mkwrap "$C_BARRNAP" barrnap
export PATH="$WRAP:$HOME/miniforge3/envs/genomas/bin:$PATH"

LOGS="$PWD/results/logs/06_marcadores"; mkdir -p "$LOGS"

# Pre-baixa as imagens ANTES de qualquer etapa. Sem isso, o primeiro uso de
# cada container embute um pull dentro da etapa, e um pull que falha vira
# "ferramenta X falhou" - foi exatamente o que aconteceu com o ClipKIT.
echo "=============== 0. CONTAINERS"
for img in "$C_BLAST" "$C_EMBOSS" "$C_MAFFT" "$C_CLIPKIT" "$C_IQTREE" "$C_BARRNAP"; do
    apptainer exec "$img" true >> "$LOGS/pull.log" 2>&1 \
        || { echo "[ERRO] nao foi possivel obter $img (ver $LOGS/pull.log)"; exit 1; }
    echo "  ok $(echo "$img" | sed "s|.*/||")"
done

PAINEL=data/marcadores_tipo/painel_norm
NUC="results/02_assembly/${AMOSTRA}/final_assembly.fasta"
OUT="results/06_marcadores/${AMOSTRA}"
ALN="$OUT/aln"
mkdir -p "$OUT" "$ALN"

MK_NUC="LSU ITS SSU TEF1"
[ "$MITO" = none ] && MARCADORES="$MK_NUC" || MARCADORES="$MK_NUC mtSSU"

falhou() { echo "[ERRO] $*" >&2; exit 1; }

# -- 1. extracao dos marcadores ------------------------------------------------
# DUAS vias, de proposito:
#
#   rRNA (SSU, ITS, LSU) -> coordenadas do barrnap. O recorte fica no limite
#   biologico do marcador. Com recorte por homologia as regioes se sobrepunham
#   (a "SSU" extraida continha o ITS inteiro), e uma referencia de ITS casava
#   com 98% de cobertura dentro da suposta regiao SSU - numero errado com cara
#   de certo, que foi como Ogataea cecidiorum apareceu com o mesmo valor em
#   dois marcadores.
#
#   TEF1 e SSU mitocondrial -> homologia, por falta de alternativa: o TEF1 e'
#   codificante e o barrnap 1.10.6 nao tem reino mitocondrial.
#
# Remove resultado anterior antes de gerar: senao uma etapa que falha deixa o
# arquivo velho no lugar e ele passa por novo. Isso ja aconteceu neste projeto.
echo "=============== 1. EXTRACAO"
rm -f "$OUT"/${ROTULO}_*.fa "$OUT"/identidade_*.tsv

barrnap --kingdom fun --threads 4 "$NUC" > "$OUT/rrna.gff" 2> "$LOGS/barrnap.log" \
    || falhou "barrnap (ver $LOGS/barrnap.log)"
python3 scripts/phylogenomics/extract_barcodes.py \
    --assembly "$NUC" --gff "$OUT/rrna.gff" --sample "$ROTULO" \
    --out-d1d2 "$OUT/${ROTULO}_D1D2.fa" --out-its "$OUT/${ROTULO}_ITS.fa" \
    --out-ssu "$OUT/${ROTULO}_SSU.fa" --out-lsu "$OUT/${ROTULO}_LSU.fa" \
    --report "$OUT/${ROTULO}_rrna.report.txt" > /dev/null \
    || falhou "extracao do rRNA"

python3 scripts/markers/extract_by_homology.py \
    --painel "$PAINEL/TEF1.painel.fa" --genoma "$NUC" \
    --marcador TEF1 --amostra "$ROTULO" \
    --out "$OUT/${ROTULO}_TEF1.fa" --report "$OUT/${ROTULO}_TEF1.report.txt" \
    --threads 4 > /dev/null || falhou "extracao do TEF1"

if [ "$MITO" != none ]; then
    python3 scripts/markers/extract_by_homology.py \
        --painel "$PAINEL/mtSSU.painel.fa" --genoma "$MITO" \
        --marcador mtSSU --amostra "$ROTULO" \
        --out "$OUT/${ROTULO}_mtSSU.fa" --report "$OUT/${ROTULO}_mtSSU.report.txt" \
        --threads 4 > /dev/null || falhou "extracao do mtSSU"
fi

for MK in $MARCADORES; do
    N=$(grep -v '>' "$OUT/${ROTULO}_${MK}.fa" | tr -d '\n' | wc -c)
    [ "$N" -gt 100 ] || falhou "$MK extraido com apenas $N nt"
    printf "  %-6s %6d nt\n" "$MK" "$N"
done

# -- 2. identidade par-a-par ---------------------------------------------------
echo "=============== 2. IDENTIDADE (needle, semi-global)"
for MK in $MARCADORES; do
    python3 scripts/markers/identity_vs_panel.py \
        --query "$OUT/${ROTULO}_${MK}.fa" --painel "$PAINEL/${MK}.painel.fa" \
        --marcador "$MK" --aligner needle \
        --out "$OUT/identidade_${MK}.tsv" || falhou "identidade de $MK"
done

# -- 3. alinhamento por marcador ----------------------------------------------
# Alinhamentos vao para subdiretorio proprio: o IQ-TREE em modo multi-arquivo
# tenta ler TUDO no diretorio, inclusive o .snakemake_timestamp, e aborta.
echo "=============== 3. ALINHAMENTO + TRIMAGEM"
# O painel entra FILTRADO pelo guarda de conteudo da etapa 2. A busca por
# titulo no GenBank nao e' confiavel para rDNA - registros citam varios
# marcadores - e a exclusao textual em fetch_type_markers.py e' a primeira
# barreira, nao a unica. Uma referencia que nao alinha como bloco contiguo
# (span_suspeito) nao e' daquele marcador, e no alinhamento ela viraria ramo
# longo artificial: foi assim que Ogataea cecidiorum apareceu com ramo de
# 0,555 contra 0,003-0,07 dos demais.
for MK in $MARCADORES; do
    python3 - "$PAINEL/${MK}.painel.fa" "$OUT/identidade_${MK}.tsv" \
             > "$ALN/${MK}.in.fa" <<'PYFILTRO' || falhou "filtro do painel de $MK"
import csv, sys
painel, tsv = sys.argv[1], sys.argv[2]
excluir = {r["acesso"] for r in csv.DictReader(open(tsv), delimiter="\t")
           if r["span_suspeito"] == "sim"}
manter, n = True, 0
for linha in open(painel):
    if linha.startswith(">"):
        rot = linha[1:].split()[0]
        acesso = rot.split("__")[1] if "__" in rot else rot
        manter = acesso not in excluir
        n += manter
    if manter:
        sys.stdout.write(linha)
print(f"  {n} referencias no alinhamento ({len(excluir)} excluidas pelo guarda)",
      file=sys.stderr)
PYFILTRO
    sed "s/^>.*/>${ROTULO}/" "$OUT/${ROTULO}_${MK}.fa" >> "$ALN/${MK}.in.fa"
    mafft --auto --quiet --thread 4 "$ALN/${MK}.in.fa" > "$ALN/${MK}.aln.fa" \
        2>> "$LOGS/mafft.log" || falhou "mafft de $MK (ver $LOGS/mafft.log)"
    # smart-gap: escolhe o limiar de gap a partir da distribuicao do proprio
    # alinhamento, em vez de um corte fixo que seria arbitrario entre
    # marcadores de conservacao muito diferente (SSU vs ITS).
    clipkit "$ALN/${MK}.aln.fa" -m smart-gap -o "$ALN/${MK}.trim.fa" \
        >> "$LOGS/clipkit.log" 2>&1 || falhou "clipkit de $MK (ver $LOGS/clipkit.log)"
    printf "  %-6s %5d -> %5d colunas\n" "$MK" \
        "$(awk '/^>/{n++;next}{if(n==1)L+=length($0)}END{print L}' "$ALN/${MK}.aln.fa")" \
        "$(awk '/^>/{n++;next}{if(n==1)L+=length($0)}END{print L}' "$ALN/${MK}.trim.fa")"
done

# -- 4. supermatriz ------------------------------------------------------------
echo "=============== 4. SUPERMATRIZ"
ARGS=""
for MK in $MARCADORES; do ARGS="$ARGS ${MK}=$ALN/${MK}.trim.fa"; done
python3 scripts/markers/build_supermatrix.py --aln $ARGS \
    --query-label "$ROTULO" --min-marcadores 2 \
    --out-fasta "$OUT/supermatriz.fa" \
    --out-particoes "$OUT/supermatriz.particoes.txt" \
    --out-relatorio "$OUT/supermatriz.relatorio.txt" > /dev/null \
    || falhou "supermatriz"
tail -n 12 "$OUT/supermatriz.relatorio.txt"

# -- 5. arvores ----------------------------------------------------------------
# -p: particionada com taxas de evolucao proprias por marcador (modelo
# edge-linked). Obrigatorio aqui: o SSU e' muito mais conservado que o ITS, e
# um modelo unico para as duas particoes subestimaria a divergencia do ITS.
# -m MFP: selecao de modelo por particao. -B 1000: ultrafast bootstrap.
# --alrt 1000: teste SH-aLRT, suporte independente do bootstrap.
echo "=============== 5. ARVORES"
mkdir -p "$OUT/arvores"
iqtree3 -s "$OUT/supermatriz.fa" -p "$OUT/supermatriz.particoes.txt" \
    -m MFP -B 1000 --alrt 1000 -T 4 --seed 42 \
    --prefix "$OUT/arvores/concat" -quiet --redo \
    || echo "[AVISO] IQ-TREE da supermatriz falhou"
for MK in $MARCADORES; do
    iqtree3 -s "$ALN/${MK}.trim.fa" -m MFP -B 1000 -T 4 --seed 42 \
        --prefix "$OUT/arvores/${MK}" -quiet --redo \
        || echo "[AVISO] IQ-TREE de $MK falhou"
done

echo "=============== FEITO: $OUT"
