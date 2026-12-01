#!/bin/bash
# ==============================================================================
# download_functional_dbs.sh - bancos da anotacao FUNCIONAL (eggNOG, antiSMASH,
# InterProScan). Separado do funannotate_setup.sh porque sao grandes e cada um
# tem seu proprio mecanismo de download.
#
# Tamanhos medidos na origem:
#   eggNOG      ~12 GB comprimido (eggnog.db 6,78 + proteins.dmnd 5,21)
#   InterProScan  7,0 GB comprimido
#   antiSMASH   nao medido (o host nao informa content-length)
#
# ARMADILHA: no diretorio do InterProScan existe tambem um 'lookup_service' de
# 633 GB - cache de correspondencias pre-calculadas, OPCIONAL. Nao baixar.
#
# Idempotente: pula o que ja existe.
# ==============================================================================
set -uo pipefail
cd "$HOME/GenomasLBCM" || exit 1
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda activate genomas
export PATH="$HOME/miniforge3/envs/genomas/bin:$PATH"
export APPTAINER_CACHEDIR="$PWD/data/containers"
export APPTAINER_UNSQUASH=1
command -v apptainer >/dev/null || { echo "[ERRO] apptainer fora do PATH"; exit 1; }

cfg() { python3 -c "import yaml;print(yaml.safe_load(open('config.yaml'))['containers']['$1'])"; }
echo "[INFO] inicio: $(date)"

# ---------------- eggNOG ----------------
EGG="$PWD/data/dbs/eggnog"
if [ -s "$EGG/eggnog.db" ]; then
    echo "[SKIP] eggNOG ja presente ($(du -sh "$EGG" | cut -f1))"
else
    echo "[INFO] eggNOG (~12 GB)"
    mkdir -p "$EGG"
    # NAO usar download_eggnog_data.py: no eggnog-mapper 2.1.9 ele tem o host
    # 'eggnogdb.embl.de' fixo no codigo, e esse host NAO RESOLVE mais. Pior,
    # ele cria arquivos de 0 byte e sai com exit 0 - falha silenciosa. O host
    # correto e' eggnog5.embl.de. Baixamos direto.
    EGGURL="http://eggnog5.embl.de/download/emapperdb-5.0.2"
    for f in eggnog.db.gz eggnog_proteins.dmnd.gz eggnog.taxa.tar.gz; do
        [ -s "$EGG/${f%.gz}" ] || [ -s "$EGG/$f" ] && continue
        echo "[INFO]   baixando $f"
        nice -n 19 wget -q --show-progress -c -O "$EGG/$f" "$EGGURL/$f" || \
            echo "[ERRO]   $f falhou"
    done
    for f in eggnog.db eggnog_proteins.dmnd; do
        if [ -s "$EGG/$f.gz" ] && [ ! -s "$EGG/$f" ]; then
            echo "[INFO]   descomprimindo $f"
            nice -n 19 gunzip -f "$EGG/$f.gz"
        fi
    done
    [ -s "$EGG/eggnog.taxa.tar.gz" ] && nice -n 19 tar -xzf "$EGG/eggnog.taxa.tar.gz" -C "$EGG" && rm -f "$EGG/eggnog.taxa.tar.gz"
    # valida: arquivo de 0 byte conta como falha, nao como sucesso
    if [ -s "$EGG/eggnog.db" ] && [ -s "$EGG/eggnog_proteins.dmnd" ]; then
        echo "[INFO] eggNOG OK ($(du -sh "$EGG" | cut -f1))"
    else
        echo "[ERRO] eggNOG incompleto - verifique $EGG"
    fi
fi

# ---------------- antiSMASH ----------------
ASH="$PWD/data/dbs/antismash"
if [ -d "$ASH/pfam" ] || [ -d "$ASH/clusterblast" ]; then
    echo "[SKIP] antiSMASH ja presente ($(du -sh "$ASH" | cut -f1))"
else
    echo "[INFO] antiSMASH"
    mkdir -p "$ASH"
    nice -n 19 apptainer exec --cleanenv --bind "$PWD:$PWD" "$(cfg antismash)" \
        download-antismash-databases --database-dir "$ASH"
    echo "[INFO] antiSMASH exit=$? ($(du -sh "$ASH" 2>/dev/null | cut -f1))"
fi

# ---------------- InterProScan ----------------
IPR="$PWD/data/dbs/interproscan"
IPR_VER="5.78-109.0"
if [ -d "$IPR/interproscan-$IPR_VER/data" ]; then
    echo "[SKIP] InterProScan ja presente ($(du -sh "$IPR" | cut -f1))"
else
    echo "[INFO] InterProScan $IPR_VER (7,0 GB)"
    mkdir -p "$IPR"
    BASE="https://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/$IPR_VER"
    TAR="interproscan-$IPR_VER-64-bit.tar.gz"
    if [ ! -s "$IPR/$TAR" ]; then
        nice -n 19 wget -q --show-progress -c -O "$IPR/$TAR" "$BASE/$TAR" || \
            { echo "[ERRO] download do InterProScan falhou"; }
    fi
    # confere md5 antes de extrair: 7 GB truncados extrairiam parcialmente
    if nice -n 19 wget -q -O "$IPR/$TAR.md5" "$BASE/$TAR.md5"; then
        ( cd "$IPR" && md5sum -c "$TAR.md5" ) || echo "[ERRO] md5 do InterProScan NAO confere"
    fi
    nice -n 19 tar -xzf "$IPR/$TAR" -C "$IPR" && rm -f "$IPR/$TAR"
    echo "[INFO] InterProScan extraido ($(du -sh "$IPR" 2>/dev/null | cut -f1))"
fi

echo "[INFO] fim: $(date)"
echo "[DOWNLOAD FUNCIONAL CONCLUIDO]"
du -sh data/dbs/* 2>/dev/null
