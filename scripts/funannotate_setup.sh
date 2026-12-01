#!/bin/bash
# ==============================================================================
# funannotate_setup.sh - baixa e prepara os bancos do funannotate (uma vez).
#
# DUAS ARMADILHAS resolvidas aqui, ambas descobertas na pratica:
#
# 1) PATH: um bash novo rele o perfil do usuario e refaz 'conda activate base',
#    derrubando o env onde o apptainer vive. Sem o export explicito abaixo o
#    script falha com "nice: apptainer: No such file or directory" (exit 127).
#
# 2) AUGUSTUS_CONFIG_PATH: o container NAO define essa variavel, e o
#    'funannotate setup' aborta com KeyError ao tentar listar as especies
#    pre-treinadas do Augustus. Alem disso o funannotate precisa ESCREVER nesse
#    diretorio ao treinar especie nova, e o config dentro da imagem e'
#    somente-leitura - por isso apontamos para uma copia gravavel no host,
#    extraida de /usr/local/config da propria imagem.
#
# Uso: ./scripts/funannotate_setup.sh
# ==============================================================================
set -uo pipefail
cd "$HOME/GenomasLBCM" || exit 1

source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda activate genomas
export PATH="$HOME/miniforge3/envs/genomas/bin:$PATH"
export APPTAINER_CACHEDIR="$PWD/data/containers"
export APPTAINER_UNSQUASH=1
command -v apptainer >/dev/null || { echo "[ERRO] apptainer fora do PATH"; exit 1; }

FUNDB="$PWD/data/dbs/funannotate"
# nome final PRECISA ser 'config' (ver comentario em config.yaml)
AUGCFG="$PWD/data/dbs/augustus/config"
IMG=$(python3 -c "import yaml;print(yaml.safe_load(open('config.yaml'))['containers']['funannotate'])")

echo "[INFO] imagem    : $IMG"
echo "[INFO] banco     : $FUNDB"
echo "[INFO] augustus  : $AUGCFG"
mkdir -p "$FUNDB"

# config do Augustus precisa ser gravavel -> extrai da imagem se faltar
if [ ! -d "$AUGCFG/species" ]; then
    echo "[INFO] extraindo config do Augustus da imagem"
    mkdir -p "$(dirname "$AUGCFG")"
    nice -n 19 apptainer exec --bind "$PWD:$PWD" "$IMG" \
        cp -r /usr/local/config "$AUGCFG" || exit 1
fi
echo "[INFO] especies pre-treinadas: $(ls "$AUGCFG/species" | wc -l)"

nice -n 19 apptainer exec --cleanenv --bind "$PWD:$PWD" \
    --env FUNANNOTATE_DB="$FUNDB" \
    --env AUGUSTUS_CONFIG_PATH="$AUGCFG" \
    "$IMG" funannotate setup -i all -d "$FUNDB" --wget
RC=$?
echo "[INFO] setup exit=$RC"

if [ $RC -eq 0 ]; then
    nice -n 19 apptainer exec --cleanenv --bind "$PWD:$PWD" \
        --env FUNANNOTATE_DB="$FUNDB" \
        --env AUGUSTUS_CONFIG_PATH="$AUGCFG" \
        "$IMG" funannotate database -d "$FUNDB"
fi
echo "[FUNSETUP CONCLUIDO exit=$RC]"
exit $RC
