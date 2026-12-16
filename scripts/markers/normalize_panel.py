#!/usr/bin/env python3
"""Normaliza o painel de marcadores: funde sinonimos e limpa cabecalhos.

Dois problemas do dado cru do GenBank que quebram a analise se ignorados:

1) SINONIMIA ANAMORFO/TELEOMORFO. O NCBI mantem taxids separados para
   ``Ogataea X`` e ``[Candida] X`` - o nome entre colchetes marca um binomio
   reconhecidamente mal posicionado em *Candida*. Sob "um fungo, um nome" sao o
   MESMO organismo. Mantidos separados, a mesma especie entra duas vezes no
   painel e a arvore ganha um ramo falso de divergencia zero.

2) CABECALHO. Um acesso cru (``NR_155585.1``) nao e' legivel em arvore nem em
   tabela de identidade. O rotulo passa a ser ``Especie__ACESSO__T``, onde ``T``
   marca material-tipo.

Saida: ``<out>/<marcador>.painel.fa`` + ``<out>/painel_normalizado.tsv``
"""
import argparse
import csv
import os
import re
import sys

MARCADORES = ["LSU", "ITS", "SSU", "TEF1", "mtSSU"]
RE_BRACKET = re.compile(r"^\[[A-Za-z]+\]\s+")
RE_NOMINVAL = re.compile(r"\s*\(nom\.\s*inval\.\)\s*$")
# Epiteto especifico: minusculas, podendo ter hifen (ex. populi-albae).
# Exclui por construcao "sp.", "cf.", "aff." e codigos de cepa.
RE_EPITETO = re.compile(r"[a-z][a-z-]+")


def ler_fasta(caminho):
    if not os.path.exists(caminho):
        return {}
    seqs, nome = {}, None
    for linha in open(caminho):
        linha = linha.rstrip("\n")
        if linha.startswith(">"):
            nome = linha[1:].split()[0]
            seqs[nome] = []
        elif nome:
            seqs[nome].append(linha.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def canonizar(especie, genero):
    """'[Candida] sonorensis' e 'Ogataea sonorensis' -> 'Ogataea sonorensis'.

    Devolve (nome, veio_de_sinonimo) ou (None, _) se nao for binomio valido.

    O teste de binomio tem de vir DEPOIS de remover o colchete e ANTES de
    reconstruir o nome. Rejeitar so pelo token final deixava passar
    '[Candida] sp. MYf128', que virava 'Ogataea MYf128' - um codigo de cepa
    disfarcado de especie. Entraram cinco desses no painel antes da correcao.
    """
    nome = RE_NOMINVAL.sub("", especie).strip()
    de_sinonimo = bool(RE_BRACKET.match(nome))

    # Sem genero canonico, PRESERVA o binomio do proprio registro. Isso vale
    # quando a busca foi por familia, ordem ou clado - caso em que reconstruir
    # o nome produziria lixo como "CUG-Ser1 clade albicans". A fusao de
    # sinonimia anamorfo/teleomorfo so e' possivel quando se sabe para qual
    # genero fundir, logo so acontece em busca por genero.
    if genero is None:
        tokens = (RE_BRACKET.sub("", nome).split() if de_sinonimo
                  else nome.split()[1:])
        if not tokens or not RE_EPITETO.fullmatch(tokens[0]):
            return None, de_sinonimo
        gen_orig = (RE_BRACKET.match(nome).group(0).strip() if de_sinonimo
                    else nome.split()[0])
        # mantem o colchete: '[Candida] X' e 'Candida X' sao entradas distintas
        # no NCBI e, sem genero alvo, nao ha base para decidir que sao a mesma
        return f"{gen_orig} {tokens[0]}", de_sinonimo

    if de_sinonimo:
        # Remover '[Candida] ' deixa SO o epiteto - nao sobra genero para
        # descartar. Tratar os dois casos igual rejeitava 'Ogataea boidinii',
        # 'ortonii', 'ovalis' e outras tres que no GenBank existem apenas sob
        # o nome antigo.
        tokens = RE_BRACKET.sub("", nome).split()
    else:
        tokens = nome.split()[1:]
    if not tokens or not RE_EPITETO.fullmatch(tokens[0]):
        return None, de_sinonimo
    return f"{genero} {tokens[0]}", de_sinonimo


def rotulo(especie, acesso, classe):
    sp = re.sub(r"[^A-Za-z0-9]+", "_", especie).strip("_")
    return f"{sp}__{acesso}__{'T' if classe == 'tipo' else 'o'}"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--painel", required=True, help="diretorio do fetch_type_markers")
    ap.add_argument("--out", required=True)
    ap.add_argument("--genero", default=None,
                    help="genero CANONICO para o qual fundir a sinonimia "
                         "anamorfo/teleomorfo. Omitir quando o painel vier de "
                         "busca por familia, ordem ou clado: ali nao ha genero "
                         "alvo, e o binomio de cada registro e' preservado")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    inventario = list(csv.DictReader(
        open(os.path.join(args.painel, "painel_marcadores.tsv")), delimiter="\t"))

    linhas = []
    for mk in MARCADORES:
        # acesso -> sequencia, juntando as duas classes
        seqs = {}
        for classe in ("tipo", "naotipo"):
            for cab, s in ler_fasta(os.path.join(args.painel, f"{mk}.{classe}.fa")).items():
                seqs[cab.split()[0]] = s

        # agrupa por especie canonica; escolhe UM registro por especie
        cands = {}
        for r in inventario:
            if r["marcador"] != mk:
                continue
            sp, de_sinonimo = canonizar(r["especie"], args.genero)
            if sp is None:
                continue
            s = seqs.get(r["acesso"])
            if not s:
                continue
            # prioridade: material-tipo > nome atual (nao-sinonimo) > mais longa
            chave = (r["classe"] == "tipo", not de_sinonimo, len(s))
            if sp not in cands or chave > cands[sp][0]:
                cands[sp] = (chave, r, s, de_sinonimo)

        destino = os.path.join(args.out, f"{mk}.painel.fa")
        with open(destino, "w") as fh:
            for sp, (_, r, s, de_sinonimo) in sorted(cands.items()):
                rot = rotulo(sp, r["acesso"], r["classe"])
                fh.write(f">{rot} {sp} {r['classe']}\n")
                for i in range(0, len(s), 70):
                    fh.write(s[i:i + 70] + "\n")
                linhas.append({"marcador": mk, "especie": sp, "rotulo": rot,
                               "acesso": r["acesso"], "classe": r["classe"],
                               "tamanho": len(s),
                               "de_sinonimo": "sim" if de_sinonimo else "nao"})
        n_t = sum(1 for l in linhas if l["marcador"] == mk and l["classe"] == "tipo")
        print(f"{mk:6s} {len(cands):3d} especies ({n_t} de material-tipo) -> {destino}",
              file=sys.stderr)

    tsv = os.path.join(args.out, "painel_normalizado.tsv")
    with open(tsv, "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=[
            "marcador", "especie", "rotulo", "acesso", "classe", "tamanho", "de_sinonimo"])
        w.writeheader()
        w.writerows(linhas)
    print(f"\n{len(linhas)} entradas -> {tsv}", file=sys.stderr)


if __name__ == "__main__":
    main()
