# É possível recuperar o basidiomiceto de SF072?

**Data:** 02/12/2026
**Resposta:** não. Não há genoma a recuperar — há **3,9 kb**, que é o rDNA.
E isso também corrige, para pior, o prognóstico de re-estriamento.

---

## 0. Correção de rótulo

Vale fixar quem é quem, porque a inversão muda a pergunta:

| | organismo | estado |
|---|---|---|
| **SF072 em tese** | cf. *Papiliotrema*, Tremellales — **BASIDIOMICETO** | é o minoritário; **praticamente ausente** |
| **O que dominou o tubo** | *Wickerhamomyces*-like, grupo SF090/SF118/SF119 — **ASCOMICETO** | completo, BUSCO 99,1% |

Não "resta pouco do ascomiceto": o ascomiceto é o contaminante e está íntegro.
O que resta pouco é o **organismo pretendido**.

---

## 1. Quanto de basidiomiceto existe na montagem

**Sequência confirmada como Basidiomycota: um contig, `NODE_94`, 3.856 bp** —
o único cuja atribuição do Kraken2 cai em Basidiomycota
(*Cutaneotrichosporon* < Trichosporonaceae < Trichosporonales <
**Tremellomycetes** < Basidiomycota). É o contig que carrega a D1/D2 com
**100,00% de identidade** ao barcode de SF072 do banco do laboratório.

Para um genoma de Tremellales de ~20 Mb, isso é **0,02%**.

### O BUSCO de 27,4% não media conteúdo de basidiomiceto

O relatório registra `BUSCO vs tremellomycetes_odb12: C 27,4%`. Cruzando o
`full_table.tsv` com a cobertura de cada contig:

| Onde estão os 1.109 BUSCOs de tremelomiceto encontrados | |
|---|---|
| contigs de **alta** cobertura (≥20×) | **1.095 — 98,7%** |
| contigs de baixa cobertura (<6×) | 14 — 1,3% |

Ou seja: **98,7% daqueles BUSCOs são genes do ASCOMICETO**, encontrados porque
ortólogo de cópia única é conservado o bastante para bater entre classes. Não
é conteúdo do organismo pretendido.

E os 14 restantes não se sustentam: somam **10.317 nt** em contigs de 518 a
1.829 bp, e por taxonomia são **4 Ascomycota, 2 Bacteria, 8 não classificados —
nenhum Basidiomycota**.

---

## 2. Ficou em contigs separados? Sim — mas o estrato de cobertura não serve de filtro

Os dois organismos estão em estratos de cobertura distintos, então *separar* é
trivial. O problema é que **o estrato baixo não é o basidiomiceto**: é uma
mistura de contaminantes. Dos 12 maiores contigs de cobertura baixa:

| Contig | Tamanho | Cobertura real | Identidade |
|---|---|---|---|
| NODE_51 | 32,9 kb | 30× | *Debaryomyces hansenii* |
| NODE_71 | 8,8 kb | 26,9× | *Escherichia coli* |
| NODE_70 | 9,0 kb | 17,3× | indeterminado |
| NODE_76, 78, 80, 85, 90 | 4,2–7,5 kb | 14–21× | ***Homo sapiens*** |
| NODE_87, 93 | 3,9–4,9 kb | 14–16× | *Debaryomyces hansenii* |
| NODE_95 | 3,7 kb | 19,6× | não classificado |
| **NODE_94** | **3,9 kb** | — | **Basidiomycota** ✓ |

Isto reproduz, com mais resolução, o que já havia sido registrado: **binning
por cobertura não separa organismos aqui.** O que funcionou foi
**identificação por homologia** contra sequência conhecida — problema
diferente e muito mais fácil.

---

## 3. Remontar com todas as reads resolveria?

**Não.** E vale explicar, porque é o oposto do caso da descontaminação.

A montagem usou **4,34 M de 18,9 M pares — 23% das reads** (`downsample_to` no
manifesto). Isso de fato *faminta* o minoritário, e por um momento pareceu ser
a explicação: no estrato de cobertura baixa há contigs de vários kb cuja
cobertura **real** (todas as reads) é de 15–30×, não 3–5×. Cobertura montável.

Só que, como mostra a tabela acima, **esses contigs são *Debaryomyces*, humano
e *E. coli*** — não o basidiomiceto. O basidiomiceto não tem nenhum contig
genômico acima de 2 kb. Os fragmentos que lhe poderiam pertencer estão a
**2,0–3,7× de cobertura real**.

Para montar um genoma de ~20 Mb precisa-se de ~20×. Está-se **uma ordem de
grandeza** abaixo, com todas as reads já contadas. Não é questão de
downsampling.

> **Contraste com a descontaminação.** Lá, remontar não ajudava porque não
> havia nada a ganhar (contaminante em componente desconexo do grafo, sem
> quimera). Aqui, remontar não ajuda porque **não há cobertura**. Motivos
> diferentes, mesma conclusão: o gargalo não é computacional.

---

## 4. Isto corrige o prognóstico de bancada — para pior

O relatório de entrega diz:

> Região em `NODE_94`, cobertura **3,3×** contra ~43× do dominante (**≈7% da
> abundância**) […] a ~7% de abundância, aproximadamente **1 em 15 colônias**
> seria a desejada, então vale rastrear 20–30 colônias por D1/D2.

**Os 7% vieram do rDNA, que é multicópia, e por isso superestimam.** O rDNA do
dominante monta a ~3.330× de cobertura de k-mero contra ~42× do seu genoma —
cerca de **79 cópias**. Coverage de rDNA não mede abundância de genoma.

A abundância **genômica** do basidiomiceto é o que seus contigs genômicos
mostram: ≲2–3× de cobertura real contra 209× do dominante, ou seja
**~1% do DNA da biblioteca**, não 7%. A 1%, rastrear 20–30 colônias tem
probabilidade baixa de achar; a escala é de ~100–300 colônias.

### Ressalva que corta no outro sentido

**Fração de DNA não é fração de células.** Dois efeitos opostos:

- Genoma maior contribui mais DNA por célula (~20 Mb contra ~13 Mb), o que
  faria a fração de **células** ser ainda menor que 1%.
- Mas levedura basidiomicética capsulada (*Papiliotrema*, afins de
  *Cryptococcus*) é **notoriamente difícil de lisar**, e fica
  sub-representada no DNA em relação à contagem de células. Isso empurra para
  cima.

O dado de sequência **não decide** a razão de células. O que ele estabelece com
segurança é que a estimativa de 7% não tem base, e que o número de colônias a
rastrear deve ser tratado como desconhecido e provavelmente maior.

**Recomendação prática:** não contar com rastreio cego por D1/D2. Usar
morfologia como primeiro filtro (colônia de basidiomiceto costuma ser mais
mucoide e às vezes pigmentada), que é o que reduz de verdade o número de
colônias, e considerar meio diferencial.

---

## 5. O que SF072 ainda entrega

1. **Confirmação de que o organismo pretendido está na cultura.** O rDNA de
   `NODE_94` bate 100,00% com o barcode do laboratório. É a justificativa para
   re-estriar em vez de descartar o tubo.
2. **A D1/D2 e o ITS do basidiomiceto**, já extraídos e entregues
   (`entregas/barcodes_SF072_SF109.fa`) — servem para desenhar primers
   diagnósticos e para triar colônias.
3. **Um segundo genoma do grupo não descrito** (o dominante), com BUSCO de
   99,1%. Ver a ressalva da seção 3 de `HIPOTESE_HIBRIDO_SF072.md`: o genoma
   não distingue se é SF090, SF118 ou SF119.

---

## 6. Limitação encontrada no filtro de descontaminação

`NODE_71` é *E. coli* (8,8 kb, 26,9× de cobertura) e **passou** pelo filtro de
contigs. Causa: dos seus 856 k-meros classificados, **618 caem em `root`**, e
só ~154 em Bacteria — a fração entre classificados fica em ~18%, abaixo do
limiar de 80%.

`root` não é "não classificado": é k-mero compartilhado por tudo. Tratá-lo como
classificado dilui a fração do clado real. **Correção a fazer:** descontar
`root` e `cellular organisms` do denominador, junto com `0:`.

Não afeta nenhuma conclusão deste documento, mas afeta a montagem que for
submetida ao NCBI.
