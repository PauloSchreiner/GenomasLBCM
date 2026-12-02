#!/bin/bash
# ==============================================================================
# Testa se uma amostra e' hibrido, mistura, ou genoma simples.
#
# Dois testes independentes:
#
#   1. ESPECTRO DE FREQUENCIA ALELICA - mapeia as reads de volta na PROPRIA
#      montagem. A posicao do pico do histograma separa as tres hipoteses:
#      pico em 0,5 = hibrido/diploide heterozigoto; pico na razao de abundancia
#      = mistura; sem pico intermediario = haploide ou homozigoto.
#
#   2. ESTRUTURA DA DIVERGENCIA EM JANELAS, contra uma montagem de referencia.
#      Uniforme = duas linhagens que divergiram independentemente. Em blocos =
#      introgressao ou ancestralidade recombinante.
#
# O teste 1 e' o decisivo para "e' hibrido?". O teste 2 responde a versao mais
# fina da pergunta: houve troca de material entre as linhagens?
#
# Padrao de container: Python no HOST, ferramenta por wrapper no PATH. Os
# BioContainers de minimap2/samtools/bcftools nao tem Python.
# APPTAINER_UNSQUASH desligado: nenhuma destas ferramentas e' java.
# ==============================================================================
set -uo pipefail

AMOSTRA="${1:?uso: run_teste_hibrido.sh <AMOSTRA> [REFERENCIA_PARA_BLOCOS]}"
REF_BLOCOS="${2:-}"

cd "$HOME/GenomasLBCM" || exit 1
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda activate genomas
export APPTAINER_CACHEDIR="$PWD/data/containers"
unset APPTAINER_UNSQUASH

C_MM2="docker://quay.io/biocontainers/minimap2:2.28--he4a0461_3"
C_SAM="docker://quay.io/biocontainers/samtools:1.21--h50ea8bc_0"
C_BCF="docker://quay.io/biocontainers/bcftools:1.21--h3a4d415_1"

WRAP="$PWD/.wrappers_hib"; rm -rf "$WRAP"; mkdir -p "$WRAP"
mkwrap() {
    local img="$1"; shift
    for b in "$@"; do
        printf '#!/bin/bash\nexec apptainer exec -B /tmp:/tmp -B %s:%s --pwd %s %s %s "$@"\n' \
            "$PWD" "$PWD" "$PWD" "$img" "$b" > "$WRAP/$b"
        chmod +x "$WRAP/$b"
    done
}
mkwrap "$C_MM2" minimap2
mkwrap "$C_SAM" samtools
mkwrap "$C_BCF" bcftools
export PATH="$WRAP:$HOME/miniforge3/envs/genomas/bin:$PATH"

OUT="results/07_hibridacao/${AMOSTRA}"; mkdir -p "$OUT"
LOGS="results/logs/07_hibridacao"; mkdir -p "$LOGS"
# Usa a montagem DESCONTAMINADA quando existe. Nao e' cosmetica: read
# bacteriana que se desencontra do seu proprio contig vai parar em regiao
# conservada da levedura e produz variante de frequencia BAIXA - exatamente a
# faixa do histograma onde vive a assinatura de "mistura". Deixar o
# contaminante na referencia contaminaria a leitura do teste.
ASM="results/08_descontaminacao/${AMOSTRA}_limpo.fasta"
if [ ! -s "$ASM" ]; then
    echo "[AVISO] sem montagem limpa; usando a montagem bruta."
    echo "[AVISO] Rodar antes scripts/descontaminacao/ para nao poluir a faixa"
    echo "[AVISO] de baixa frequencia do espectro alelico."
    ASM="results/02_assembly/${AMOSTRA}/final_assembly.fasta"
fi
R1="results/01_clean_data/${AMOSTRA}_1.fastq.gz"
R2="results/01_clean_data/${AMOSTRA}_2.fastq.gz"

falhou() { echo "[ERRO] $*" >&2; exit 1; }
for f in "$ASM" "$R1" "$R2"; do [ -s "$f" ] || falhou "falta $f"; done

echo "=============== 0. CONTAINERS"
for img in "$C_MM2" "$C_SAM" "$C_BCF"; do
    apptainer exec "$img" true >> "$LOGS/pull.log" 2>&1 \
        || falhou "nao foi possivel obter $img (ver $LOGS/pull.log)"
    echo "  ok $(echo "$img" | sed 's|.*/||')"
done

MB=$(python3 -c "
import sys
n=sum(len(l.strip()) for l in open('$ASM') if not l.startswith('>'))
print(f'{n/1e6:.3f}')")
echo "  montagem: ${MB} Mb"

# -- 1. mapeamento das reads na propria montagem -------------------------------
# -ax sr: preset de read curta pareada. As reads JA passaram por fastp.
echo "=============== 1. MAPEAMENTO"
if [ ! -s "$OUT/${AMOSTRA}.bam" ]; then
    minimap2 -ax sr -t 4 --secondary=no "$ASM" "$R1" "$R2" 2> "$LOGS/minimap2_${AMOSTRA}.log" \
      | samtools sort -@ 2 -o "$OUT/${AMOSTRA}.bam" - 2>> "$LOGS/minimap2_${AMOSTRA}.log" \
      || falhou "mapeamento (ver $LOGS/minimap2_${AMOSTRA}.log)"
    samtools index "$OUT/${AMOSTRA}.bam" || falhou "index"
else
    echo "  BAM ja existe, reaproveitando"
fi
samtools flagstat "$OUT/${AMOSTRA}.bam" > "$OUT/flagstat.txt"
grep -E "mapped \(|properly paired" "$OUT/flagstat.txt" | sed 's/^/  /'

# Cobertura por contig: confirma e quantifica a estrutura bimodal de uma
# mistura. Num hibrido a cobertura e' unimodal.
samtools coverage "$OUT/${AMOSTRA}.bam" > "$OUT/cobertura_por_contig.tsv" \
    || falhou "samtools coverage"

# -- 2. chamada de variantes ---------------------------------------------------
# -a AD: profundidade por alelo, que e' de onde sai a VAF. Sem isso o teste
# nao existe. --ploidy 1 NAO e' usado: forcar haploide no chamador esconderia
# justamente o heterozigoto que se quer medir.
echo "=============== 2. VARIANTES"
if [ ! -s "$OUT/${AMOSTRA}.vcf.gz" ]; then
    # -d 2000: o teto de profundidade do mpileup precisa ficar BEM acima da
    # cobertura real, senao sitio de cobertura normal e' truncado e a VAF sai
    # distorcida. Esta amostra tem ~208x, e o teto de 300 ja cortava.
    bcftools mpileup -f "$ASM" -a AD,DP -q 20 -Q 20 -d 2000 \
        -Ou "$OUT/${AMOSTRA}.bam" 2> "$LOGS/mpileup_${AMOSTRA}.log" \
      | bcftools call -m -v -Oz -o "$OUT/${AMOSTRA}.vcf.gz" \
        2>> "$LOGS/mpileup_${AMOSTRA}.log" \
      || falhou "chamada de variantes (ver $LOGS/mpileup_${AMOSTRA}.log)"
    bcftools index -f "$OUT/${AMOSTRA}.vcf.gz"
else
    echo "  VCF ja existe, reaproveitando"
fi
echo "  variantes: $(bcftools view -H "$OUT/${AMOSTRA}.vcf.gz" | wc -l)"

# -- 3. espectro alelico -------------------------------------------------------
echo "=============== 3. ESPECTRO ALELICO"
# Profundidade tipica medida nos contigs GRANDES, que sao o genoma de verdade:
# a mediana sobre todos os contigs seria arrastada pelos pequenos de cobertura
# baixa, e a janela util sairia errada.
DP_MED=$(awk 'NR>1 && $3>=50000 {print $7}' "$OUT/cobertura_por_contig.tsv" \
         | sort -n | awk '{a[NR]=$1} END{if(NR) printf "%.0f", a[int((NR+1)/2)]}')
echo "  profundidade mediana nos contigs >=50 kb: ${DP_MED:-?}x"
python3 scripts/hibridacao/espectro_alelico.py \
    --vcf "$OUT/${AMOSTRA}.vcf.gz" --amostra "$AMOSTRA" --genoma-mb "$MB" \
    ${DP_MED:+--dp-mediana "$DP_MED"} \
    --out "$OUT/espectro_alelico.txt" || falhou "espectro alelico"

# -- 4. blocos de divergencia (opcional) ---------------------------------------
if [ -n "$REF_BLOCOS" ]; then
    echo "=============== 4. BLOCOS DE DIVERGENCIA vs $REF_BLOCOS"
    REF="results/08_descontaminacao/${REF_BLOCOS}_limpo.fasta"
    [ -s "$REF" ] || REF="results/02_assembly/${REF_BLOCOS}/final_assembly.fasta"
    [ -s "$REF" ] || falhou "falta $REF"
    minimap2 -cx asm5 --cs -t 4 "$REF" "$ASM" > "$OUT/vs_${REF_BLOCOS}.paf" \
        2> "$LOGS/minimap2_asm_${AMOSTRA}.log" || falhou "minimap2 asm5"
    python3 scripts/hibridacao/blocos_divergencia.py \
        --paf "$OUT/vs_${REF_BLOCOS}.paf" --janela 10000 \
        --rotulo "${AMOSTRA} vs ${REF_BLOCOS}" \
        --out "$OUT/blocos_vs_${REF_BLOCOS}.txt" || falhou "blocos"
fi

echo "=============== FEITO: $OUT"
