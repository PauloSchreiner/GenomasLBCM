#!/usr/bin/env python3
"""Gera o relatorio de reprodutibilidade a partir do estado REAL da pipeline.

Prosa escrita a mao envelhece no primeiro re-run. Este script le as fontes de
verdade (config efetivo, samples.tsv, digests das imagens, checksums, log
longitudinal) e monta o relatorio, de modo que ele esteja sempre correto para
a run que acabou de acontecer.

Uso:
    python3 scripts/make_provenance_report.py \\
        --configfile config.yaml config.server.yaml \\
        --out provenance/RELATORIO_REPRODUTIBILIDADE.md
"""

import argparse
import csv
import datetime
import hashlib
import os
import platform
import subprocess
import sys
from pathlib import Path


def sh(cmd):
    """Roda um comando e devolve stdout limpo, ou None se falhar."""
    try:
        r = subprocess.run(cmd, shell=True, capture_output=True, text=True, timeout=60)
        out = (r.stdout or "").strip()
        return out or None
    except Exception:
        return None


def deep_merge(base, over):
    """Merge recursivo, igual ao que o Snakemake faz com varios --configfile."""
    for k, v in (over or {}).items():
        if isinstance(v, dict) and isinstance(base.get(k), dict):
            deep_merge(base[k], v)
        else:
            base[k] = v
    return base


def load_config(paths):
    import yaml
    cfg = {}
    for p in paths:
        if os.path.exists(p):
            deep_merge(cfg, yaml.safe_load(open(p)) or {})
    return cfg


def read_tsv(path):
    if not os.path.exists(path):
        return [], []
    with open(path) as fh:
        rows = [r for r in csv.reader(fh, delimiter="\t")
                if r and not r[0].startswith("#")]
    return (rows[0], rows[1:]) if rows else ([], [])


def sif_digests(container_dirs):
    """sha256 (12 primeiros chars) de cada SIF em cache.

    A tag do container no config ja fixa a versao, mas o digest da a prova de
    que o binario executado foi exatamente aquele - a tag pode ser reconstruida
    no upstream.
    """
    out = {}
    for d in container_dirs:
        for sif in sorted(Path(d).glob("*.simg")) + sorted(Path(d).glob("*.sif")):
            h = hashlib.sha256()
            try:
                with open(sif, "rb") as fh:
                    for chunk in iter(lambda: fh.read(1 << 20), b""):
                        h.update(chunk)
                out[sif.name] = h.hexdigest()[:12]
            except OSError:
                pass
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--configfile", nargs="+", default=["config.yaml"])
    ap.add_argument("--samples", default=os.environ.get("GENOMASLBCM_SAMPLES", "samples.tsv"))
    ap.add_argument("--out", default="provenance/RELATORIO_REPRODUTIBILIDADE.md")
    ap.add_argument("--no-digests", action="store_true",
                    help="pula o sha256 das imagens (lento: varios GB)")
    args = ap.parse_args()

    cfg = load_config(args.configfile)
    now = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    L = []
    w = L.append

    w("# Relatorio de reprodutibilidade — GenomasLBCM")
    w("")
    w(f"Gerado automaticamente em **{now}** por `scripts/make_provenance_report.py`.")
    w("Nao editar a mao: regenere apos cada run.")
    w("")

    # ---------------- ambiente ----------------
    w("## 1. Ambiente de execucao")
    w("")
    w("| Item | Valor |")
    w("|---|---|")
    w(f"| Host | `{platform.node()}` |")
    w(f"| Sistema | {platform.platform()} |")
    w(f"| CPUs visiveis | {os.cpu_count()} |")
    mem = sh("free -g | awk 'NR==2{print $2}'")
    if mem:
        w(f"| RAM total | {mem} GB |")
    for label, cmd in (("Snakemake", "snakemake --version"),
                       ("Apptainer", "apptainer --version"),
                       ("Python", "python3 --version")):
        v = sh(cmd)
        if v:
            w(f"| {label} | {v.splitlines()[0]} |")
    w("")

    # ---------------- codigo ----------------
    w("## 2. Versao do codigo")
    w("")
    commit = sh("git rev-parse HEAD")
    branch = sh("git rev-parse --abbrev-ref HEAD")
    dirty = sh("git status --porcelain")
    w("| Item | Valor |")
    w("|---|---|")
    w(f"| Branch | `{branch or 'n/d'}` |")
    w(f"| Commit | `{commit or 'n/d'}` |")
    w(f"| Arvore limpa | {'NAO — ha alteracoes nao commitadas' if dirty else 'sim'} |")
    w("")
    if dirty:
        w("> **Atencao para reprodutibilidade:** havia alteracoes nao commitadas")
        w("> no momento desta run. O commit acima NAO descreve integralmente o")
        w("> codigo executado. Arquivos modificados:")
        w("")
        w("```")
        for line in dirty.splitlines()[:40]:
            w(line)
        w("```")
        w("")

    # ---------------- amostras ----------------
    w("## 3. Amostras e parametros por amostra")
    w("")
    w(f"Manifesto: `{args.samples}`")
    w("")
    hdr, rows = read_tsv(args.samples)
    if hdr:
        w("| " + " | ".join(hdr) + " |")
        w("|" + "---|" * len(hdr))
        for r in rows:
            w("| " + " | ".join((r + [""] * len(hdr))[:len(hdr)]) + " |")
    else:
        w("_manifesto nao encontrado._")
    w("")

    # ---------------- parametros globais ----------------
    w("## 4. Parametros globais efetivos")
    w("")
    w(f"Config carregado (em ordem, merge profundo): "
      + ", ".join(f"`{p}`" for p in args.configfile))
    w("")
    for sec in ("fastp", "spades", "filtering", "busco", "kraken2", "genomescope"):
        if sec in cfg and isinstance(cfg[sec], dict):
            w(f"**{sec}**")
            w("")
            for k, v in cfg[sec].items():
                w(f"- `{k}`: `{v}`")
            w("")

    w("### Determinismo")
    w("")
    w("- Subamostragem: `seqtk sample -s 42` — semente fixa, logo o downsampling")
    w("  e' reproduzivel bit a bit.")
    w("- SPAdes e BUSCO nao sao semeados explicitamente; variacao residual entre")
    w("  execucoes e' possivel, ainda que marginal.")
    w("")

    # ---------------- ferramentas ----------------
    w("## 5. Ferramentas (versoes fixadas por container)")
    w("")
    w("Toda ferramenta roda em container BioContainers com tag fixa — a tag e' o")
    w("registro de versao. Nenhuma ferramenta e' lida do ambiente do host.")
    w("")
    w("| Ferramenta | Imagem |")
    w("|---|---|")
    for k, v in sorted((cfg.get("containers") or {}).items()):
        w(f"| {k} | `{v}` |")
    w("")

    if not args.no_digests:
        digs = sif_digests(["data/containers", ".snakemake/singularity"])
        if digs:
            w("### Digests das imagens efetivamente usadas (sha256, 12 primeiros)")
            w("")
            w("| SIF | sha256 |")
            w("|---|---|")
            for n, h in sorted(digs.items()):
                w(f"| `{n}` | `{h}` |")
            w("")

    # ---------------- dados de entrada ----------------
    w("## 6. Integridade dos dados de entrada")
    w("")
    for titulo, caminho in (
            ("Checksums do fornecedor (`data_md5.txt`)", "provenance/md5_rawdata_fornecedor.txt"),
            ("Checksums dos arquivos consumidos pela pipeline", "provenance/md5_entradas_pipeline.txt")):
        w(f"**{titulo}**")
        w("")
        if os.path.exists(caminho):
            w("```")
            for line in open(caminho).read().strip().splitlines()[:30]:
                w(line)
            w("```")
        else:
            w(f"_nao verificado — `{caminho}` ausente._")
        w("")

    # ---------------- resultados ----------------
    w("## 7. Metricas por amostra")
    w("")
    master = "run_history/master_assembly_log.tsv"
    mh, mr = read_tsv(master)
    if mh and mr:
        destaque = ["Sample", "Run_Timestamp", "GS_Haploid_Length", "GS_Heterozygosity",
                    "GS_Confidence", "Asm_vs_GS_Ratio", "Total_Length_bp", "N50",
                    "BUSCO_C", "BUSCO_D", "BUSCO_E", "Unclassified_Pct"]
        idx = [mh.index(c) for c in destaque if c in mh]
        w("Extrato do log longitudinal (`run_history/master_assembly_log.tsv`), que")
        w("mantem **todas** as runs acumuladas:")
        w("")
        w("| " + " | ".join(mh[i] for i in idx) + " |")
        w("|" + "---|" * len(idx))
        for r in mr:
            if len(r) >= max(idx) + 1:
                w("| " + " | ".join(r[i] for i in idx) + " |")
        w("")
        w(f"_Log completo: {len(mh)} colunas x {len(mr)} runs._")
    else:
        w("_Nenhuma run completa ainda — `run_history/master_assembly_log.tsv` ausente._")
    w("")

    # ---------------- como reproduzir ----------------
    w("## 8. Como reproduzir")
    w("")
    w("```bash")
    w("# 1. bancos e containers")
    w("./setup.sh")
    w("")
    w("# 2. a pipeline inteira")
    w("snakemake -s workflow/snakefile assemble \\")
    w("  --configfile " + " ".join(args.configfile) + " \\")
    w(f"  --cores {os.cpu_count() or 2} --use-apptainer")
    w("")
    w("# 3. regenerar este relatorio")
    w("python3 scripts/make_provenance_report.py \\")
    w("  --configfile " + " ".join(args.configfile))
    w("```")
    w("")
    w("Cada run tambem arquiva uma capsula em `run_history/capsules/run_<data>/`")
    w("com o config e o manifesto de amostras vigentes naquele momento, para o")
    w("caso de `results/` ser apagado.")
    w("")

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text("\n".join(L) + "\n")
    print(f"[OK] {args.out} ({len(L)} linhas)")


if __name__ == "__main__":
    main()
