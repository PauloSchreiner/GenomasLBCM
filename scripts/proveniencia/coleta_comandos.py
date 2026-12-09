#!/usr/bin/env python3
"""Reune, num arquivo versionado, os comandos de cada etapa da pipeline.

POR QUE EXISTE: as invocacoes reais vivem em `results/logs/`, que e' ignorado
pelo git, e no log do Snakemake dentro de `.snakemake/`, tambem ignorado. Se a
maquina onde a pipeline rodou se perder, perde-se o registro de COMO cada
comando foi chamado - ficam apenas os moldes nas regras.

Combina TRES fontes, porque nenhuma basta sozinha:

  1. **Linha auto-reportada pela ferramenta.** Exata, mas so algumas fazem:
     SPAdes grava `Command line:`, o IQ-TREE grava `Command:`. funannotate e
     BUSCO nao.
  2. **Blocos de job do log do Snakemake.** Trazem regra, curingas, entradas,
     saidas e horario de TODO job. Nao trazem o comando resolvido - o Snakemake
     so o imprime com `-p`, que nao foi usado nas corridas antigas.
  3. **O molde `shell:` da regra versionada.** Com as substituicoes da fonte 2,
     reconstroi a invocacao.

CORRECAO DE FUTURO: passar `-p` ao Snakemake faz ele imprimir o comando
resolvido de cada job no log da corrida. Uma flag resolve o problema para
frente; este script resolve para tras.
"""
import argparse
import glob
import os
import re
import sys
from collections import OrderedDict

RE_AUTO = re.compile(r"^(?:Command line:|Command:|CMD:)\s*(.+)$")
# linhas que o nosso proprio wrapper ecoa
RE_ECHO = re.compile(r"^\[INFO\]\s+(.*)$")


def comandos_autoreportados(dir_logs):
    """{caminho do log: [linhas de comando que a ferramenta gravou]}"""
    out = {}
    for f in sorted(glob.glob(f"{dir_logs}/**/*.log", recursive=True)):
        if os.path.getsize(f) > 50_000_000:
            out[f] = ["[log grande demais, nao lido]"]
            continue
        achados = []
        try:
            for linha in open(f, errors="replace"):
                m = RE_AUTO.match(linha.strip())
                if m:
                    achados.append(m.group(1).strip())
                    if len(achados) >= 3:
                        break
        except OSError:
            continue
        if achados:
            out[f] = achados
    return out


RE_JOB = re.compile(r"^(?:local)?rule (\w+):")


def jobs_do_snakemake(dir_snk):
    """Blocos de job: regra, curingas, entrada, saida, log, threads."""
    jobs = []
    for arq in sorted(glob.glob(f"{dir_snk}/log/*.snakemake.log")):
        atual = None
        for linha in open(arq, errors="replace"):
            m = RE_JOB.match(linha)
            if m:
                if atual:
                    jobs.append(atual)
                atual = {"regra": m.group(1), "arquivo_log_snakemake": os.path.basename(arq)}
                continue
            if atual is None:
                continue
            s = linha.strip()
            for campo in ("input", "output", "log", "wildcards", "threads", "jobid"):
                if s.startswith(campo + ":"):
                    atual[campo] = s[len(campo) + 1:].strip()
            if s == "" and "output" in atual:
                jobs.append(atual)
                atual = None
        if atual:
            jobs.append(atual)
    # deduplica por (regra, saida), mantendo a ultima ocorrencia
    unico = OrderedDict()
    for j in jobs:
        unico[(j["regra"], j.get("output", ""))] = j
    return list(unico.values())


def moldes_das_regras(dirs_regras):
    """{nome da regra: bloco shell/run tal como versionado}"""
    moldes = {}
    for d in dirs_regras:
        for arq in sorted(glob.glob(f"{d}/*.smk")) + sorted(glob.glob(f"{d}/snakefile")):
            txt = open(arq, errors="replace").read()
            for m in re.finditer(r"^rule (\w+):", txt, re.M):
                nome = m.group(1)
                resto = txt[m.end():]
                fim = re.search(r"^rule \w+:", resto, re.M)
                corpo = resto[:fim.start()] if fim else resto
                sh = re.search(r"\n    (shell|run):\s*\n(.*)", corpo, re.S)
                if sh:
                    moldes[nome] = (os.path.basename(arq), sh.group(1),
                                    sh.group(2).rstrip())
    return moldes


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--logs", default="results/logs")
    ap.add_argument("--snakemake-dir", default=".snakemake")
    ap.add_argument("--regras", nargs="+", default=["workflow/rules", "workflow"])
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    auto = comandos_autoreportados(args.logs) if os.path.isdir(args.logs) else {}
    jobs = jobs_do_snakemake(args.snakemake_dir) if os.path.isdir(args.snakemake_dir) else []
    moldes = moldes_das_regras(args.regras)

    L = ["# Comandos da pipeline", "",
         "Gerado por `scripts/proveniencia/coleta_comandos.py`.", "",
         "As invocacoes reais ficam em `results/logs/` e em `.snakemake/`, ambos",
         "fora do git. Este arquivo as traz para dentro, combinando o que a",
         "ferramenta auto-reportou, os blocos de job do Snakemake e o molde",
         "versionado de cada regra.", "",
         "> **Para frente:** passar `-p` ao Snakemake faz ele imprimir o comando",
         "> resolvido de cada job. Uma flag evita precisar reconstruir.", "",
         "---", "",
         "## 1. Comandos que a propria ferramenta gravou", "",
         "Exatos. Nem toda ferramenta faz isso.", ""]
    if auto:
        for f, cmds in auto.items():
            L.append(f"### `{f}`")
            L.append("```")
            L += cmds
            L.append("```")
            L.append("")
    else:
        L += ["*(nenhum log encontrado — rodar na maquina onde a pipeline rodou)*", ""]

    L += ["---", "", "## 2. Jobs executados, segundo o log do Snakemake", "",
          f"{len(jobs)} jobs distintos (regra + saida). Traz as substituicoes;",
          "o comando resolvido se obtem cruzando com o molde da secao 3.", ""]
    if jobs:
        L += ["| regra | curingas | saida | threads |", "|---|---|---|---|"]
        for j in sorted(jobs, key=lambda z: (z["regra"], z.get("output", ""))):
            L.append(f"| `{j['regra']}` | {j.get('wildcards','—')} | "
                     f"`{(j.get('output','—'))[:70]}` | {j.get('threads','—')} |")
        L.append("")
    else:
        L += ["*(nenhum log do Snakemake encontrado)*", ""]

    L += ["---", "", "## 3. Moldes das regras, tal como versionados", "",
          "A fonte de verdade do que cada etapa roda. Os `{...}` sao substituidos",
          "pelos valores da secao 2.", ""]
    for nome in sorted(moldes):
        arq, tipo, corpo = moldes[nome]
        L += [f"<details><summary><code>{nome}</code> — {arq} ({tipo})</summary>",
              "", "```", corpo[:4000], "```", "", "</details>", ""]

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    open(args.out, "w").write("\n".join(L) + "\n")
    print(f"{len(auto)} logs com comando auto-reportado, {len(jobs)} jobs, "
          f"{len(moldes)} moldes -> {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
