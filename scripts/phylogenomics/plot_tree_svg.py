#!/usr/bin/env python3
"""Desenha uma arvore Newick como SVG (filograma retangular).

Existe porque as ferramentas de arvore do ecossistema (ggtree, ETE, FigTree)
trariam R, Qt ou um ambiente grafico so para gerar uma figura, e a figura aqui
precisa ser reproduzivel pela pipeline e legivel dentro de um relatorio.

As cores saem de variaveis CSS com fallback, para a mesma figura servir em
fundo claro e escuro sem gerar duas versoes.

Suporte: le o rotulo interno do Newick do IQ-TREE no formato `SH-aLRT/UFboot`
(ou um valor unico) e o imprime acima do ramo. Nos com suporte maximo nos dois
testes recebem destaque, porque num painel em que quase tudo e' 100/100 o que
informa e' justamente a excecao.
"""
import argparse
import re
import sys

TOK = re.compile(r"\(|\)|,|;|:[^(),;]+|[^(),;:]+")


class No:
    __slots__ = ("filhos", "nome", "suporte", "bl", "pai", "x", "y")

    def __init__(self):
        self.filhos, self.nome, self.suporte, self.bl, self.pai = [], None, None, None, None
        self.x = self.y = 0.0


def parse(txt):
    raiz = No()
    cur = raiz
    for t in TOK.findall(txt):
        if t == "(":
            n = No(); n.pai = cur; cur.filhos.append(n); cur = n
        elif t == ",":
            n = No(); n.pai = cur.pai; cur.pai.filhos.append(n); cur = n
        elif t == ")":
            cur = cur.pai
        elif t == ";":
            break
        elif t.startswith(":"):
            try:
                cur.bl = float(t[1:])
            except ValueError:
                cur.bl = 0.0
        else:
            if cur.filhos:
                cur.suporte = t
            else:
                cur.nome = t
    return raiz


def folhas(n):
    return [n] if not n.filhos else [x for f in n.filhos for x in folhas(f)]


def rotulo_bonito(nome, prefixos):
    """SAMPLE_Ogataea_sp_R0003 -> ('Ogataea sp. R0003', 'SAMPLE')."""
    papel = ""
    for p in prefixos:
        if nome.startswith(p + "_"):
            papel = p
            nome = nome[len(p) + 1:]
            break
    nome = nome.replace("__", " ").replace("_", " ")
    nome = re.sub(r"\bsp\b", "sp.", nome)
    return nome, papel


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--treefile", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--titulo", default="")
    ap.add_argument("--legenda", default="")
    ap.add_argument("--destacar", default="",
                    help="substring dos rotulos a destacar, separada por virgula")
    ap.add_argument("--largura", type=int, default=880)
    ap.add_argument("--sem-comprimento", action="store_true",
                    help="cladograma: ignora comprimento de ramo")
    ap.add_argument("--destaque-abaixo", type=float,
                    help="destaca nos cujo valor de suporte escolhido por "
                         "--campo-destaque fique abaixo disto")
    ap.add_argument("--campo-destaque", type=int, default=1,
                    help="qual campo do rotulo de suporte testar, 1-indexado. "
                         "Rotulo do IQ-TREE com --gcf/--scf e' "
                         "SH-aLRT/UFBoot/gCF/sCF, logo gCF = 3. O default 1 "
                         "pega SH-aLRT, que satura em 100 e nunca destaca nada.")
    ap.add_argument("--max-bl", type=float,
                    help="satura comprimentos acima disto, com marca de quebra. "
                         "Usar quando um outgroup muito longo comprime o resto")
    args = ap.parse_args()

    raiz = parse(open(args.treefile).read().strip())
    fs = folhas(raiz)
    if not fs:
        sys.exit("ERRO: arvore sem folhas")
    prefixos = ("SAMPLE", "REF", "OUTGROUP")
    destacar = [d.strip() for d in args.destacar.split(",") if d.strip()]

    # --- coordenadas ---
    for i, f in enumerate(fs):
        f.y = i
    def pos_y(n):
        if not n.filhos:
            return n.y
        ys = [pos_y(f) for f in n.filhos]
        n.y = (min(ys) + max(ys)) / 2
        return n.y
    pos_y(raiz)

    truncados = set()
    def pos_x(n, acc=0.0):
        bl = 0.0 if args.sem_comprimento else (n.bl or 0.0)
        if args.max_bl and bl > args.max_bl:
            truncados.add(n)
            bl = args.max_bl
        n.x = acc + (1.0 if args.sem_comprimento else bl)
        for f in n.filhos:
            pos_x(f, n.x)
    pos_x(raiz)

    maxx = max(n.x for n in folhas(raiz))
    # espaco para os rotulos: o mais longo manda
    larg_rot = max(len(rotulo_bonito(f.nome or "", prefixos)[0]) for f in fs) * 7.2 + 30
    M_esq, M_dir, M_topo, M_base = 14, larg_rot, 44 if args.titulo else 18, 56
    plot_w = args.largura - M_esq - M_dir
    linha_h = 25
    alt = M_topo + len(fs) * linha_h + M_base
    esc = plot_w / maxx if maxx > 0 else 1

    def X(n): return M_esq + n.x * esc
    def Y(n): return M_topo + n.y * linha_h + linha_h / 2

    S = []
    A = S.append
    A(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {args.largura} {alt:.0f}" '
      f'width="100%" style="max-width:{args.largura}px;height:auto;font-family:'
      f'ui-sans-serif,system-ui,-apple-system,Segoe UI,Roboto,sans-serif">')
    A('<defs><style>'
      '.ln{stroke:var(--tree-line,#334155);stroke-width:1.6;fill:none;stroke-linecap:round}'
      '.sup{font-size:10px;fill:var(--tree-sup,#64748b)}'
      '.supx{font-size:10px;fill:var(--tree-supx,#b45309);font-weight:600}'
      '.lab{font-size:13.5px;fill:var(--tree-fg,#0f172a)}'
      '.labi{font-style:italic}'
      '.amostra{font-weight:700;fill:var(--tree-hl,#b91c1c)}'
      '.og{fill:var(--tree-mut,#64748b);font-size:12.5px}'
      '.ttl{font-size:15px;font-weight:650;fill:var(--tree-fg,#0f172a)}'
      '.cap{font-size:11.5px;fill:var(--tree-mut,#64748b)}'
      '.esc{stroke:var(--tree-line,#334155);stroke-width:1.3}'
      '.quebra{stroke:var(--tree-supx,#b45309);stroke-width:1.6}'
      '</style></defs>')
    if args.titulo:
        A(f'<text class="ttl" x="{M_esq}" y="22">{args.titulo}</text>')

    # --- ramos ---
    def desenha(n):
        if n.pai is not None:
            x0, x1, y = X(n.pai), X(n), Y(n)
            A(f'<path class="ln" d="M{x0:.1f} {Y(n.pai):.1f} V{y:.1f} H{x1:.1f}"/>')
            if n in truncados:
                xm = (x0 + x1) / 2
                A(f'<path class="quebra" d="M{xm-4:.1f} {y-5:.1f} l5 10 M{xm+2:.1f} '
                  f'{y-5:.1f} l5 10"/>')
        if n.filhos and n.suporte:
            # destaca o que NAO e' suporte maximo: num painel quase todo
            # 100/100, a excecao e' a informacao
            cls = "sup" if n.suporte in ("100/100", "100") else "supx"
            if args.destaque_abaixo is not None:
                # modo gCF/sCF: destaca o que esta ABAIXO do limiar. Num painel
                # de concordancia nenhum valor e' 100, logo o critério de
                # "nao e' maximo" inverteria o destaque e marcaria tudo.
                campos = str(n.suporte).split("/")
                i = args.campo_destaque - 1
                try:
                    cls = ("supx" if float(campos[i]) < args.destaque_abaixo
                           else "sup")
                except (ValueError, IndexError):
                    cls = "sup"
            A(f'<text class="{cls}" x="{X(n)+3:.1f}" y="{Y(n)-4:.1f}">{n.suporte}</text>')
        for f in n.filhos:
            desenha(f)
    desenha(raiz)

    # --- rotulos ---
    for f in fs:
        nome, papel = rotulo_bonito(f.nome or "?", prefixos)
        cls = "lab labi"
        if papel == "SAMPLE" or any(d in (f.nome or "") for d in destacar):
            cls += " amostra"
        elif papel == "OUTGROUP":
            cls = "lab labi og"
        sufixo = "  (outgroup)" if papel == "OUTGROUP" else ""
        A(f'<text class="{cls}" x="{X(f)+8:.1f}" y="{Y(f)+4.5:.1f}">{nome}'
          f'<tspan class="cap" font-style="normal">{sufixo}</tspan></text>')

    # --- barra de escala ---
    if not args.sem_comprimento and maxx > 0:
        alvo = 10 ** (round(__import__("math").log10(maxx / 4)))
        w = alvo * esc
        yb = alt - 34
        A(f'<path class="esc" d="M{M_esq} {yb} h{w:.1f} M{M_esq} {yb-4} v8 '
          f'M{M_esq+w:.1f} {yb-4} v8"/>')
        A(f'<text class="cap" x="{M_esq+w+8:.1f}" y="{yb+4}">'
          f'{alvo:g} substituicoes por sitio</text>')
    if args.legenda:
        A(f'<text class="cap" x="{M_esq}" y="{alt-12}">{args.legenda}</text>')
    A("</svg>")

    open(args.out, "w").write("\n".join(S) + "\n")
    print(f"{len(fs)} folhas -> {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
