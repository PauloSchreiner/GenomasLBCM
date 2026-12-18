# SF104: fora de todos os generos do painel, mas em no' nao resolvido

**Status:** resultado parcial, 17/12/2026 — **exige refacao com 24 taxons**
**Clado:** Debaryomycetaceae, 22 taxons, 2.304 genes

---

## 1. O que as duas arvores concordam (e e' solido)

```
                      +-- Danielozyma ontarioensis
      gCF 23,9% +-----+
                |     |  +-- Isabelozyma heimii
                |     +--+  gCF 99,4%
                |        +-- Isabelozyma rhagii
   gCF 29,2% +--+
              |  +----------- SF104          (ramo 0,2540)
  gCF 67,8% +-+
            |    +----------- Hyphopichia burtonii
            +----+ gCF 53,9%  Hyphopichia pseudoburtonii
                 +----------- Hyphopichia homilentoma
```

Concatenada e ASTRAL concordam, **as duas**, em tres negativas:

- **SF104 nao esta dentro de *Hyphopichia*** — os tres *Hyphopichia* formam clado
  proprio, irmao do grupo onde SF104 cai.
- **SF104 nao esta dentro de *Isabelozyma*** — *I. heimii* e *I. rhagii* formam um
  par apertadissimo (ramos 0,0302 e 0,0296, **gCF 99,4%**), e SF104 esta fora dele.
- **SF104 nao esta dentro de *Danielozyma***.

E o ramo de SF104 e' **longo**: 0,2540, cerca de **8,5x** o de qualquer um dos dois
*Isabelozyma*, e da mesma ordem do tronco inteiro de *Isabelozyma* (0,2895).

### O ramo longo nao e' artefato de montagem

BUSCO de SF104: **C:99,3% [S:99,2%, D:0,1%], F:0,1%, M:0,6%** — o melhor do painel
junto com *D. hansenii*. Duplicacao de 0,1% descarta contaminacao e alodiploidia.
A divergencia e' real.

Isso **sustenta a hipotese de genero novo** levantada pela LSU a 96,55%.

## 2. O que as duas arvores NAO concordam — e e' exatamente o que interessa

| | posicao de SF104 |
|---|---|
| **Concatenada** | irma de (*Danielozyma* + *Isabelozyma*) |
| **ASTRAL** | irma de *Isabelozyma*, com *Danielozyma* por fora |

**Os fatores de concordancia explicam o conflito:**

| No' | SH-aLRT/UFBoot | **gCF** | sCF |
|---|---|---|---|
| (*Danielozyma*, *Isabelozyma*) | 100/100 | **23,9%** | 31,4 |
| (SF104, (*Danielozyma*+*Isabelozyma*)) | 100/100 | **29,2%** | 37,0 |
| grupo todo {SF104, *Danielozyma*, *Isabelozyma*, *Hyphopichia*} | 100/100 | 67,8% | 48,5 |
| (*I. heimii*, *I. rhagii*) | 100/100 | 99,4% | 95,2 |

Com **23,9% e 29,2%** de genes concordantes num problema de tres alternativas, o
arranjo interno de SF104 / *Danielozyma* / *Isabelozyma* e' na pratica uma
**politomia**. Nao foi resolvido por 2.304 genes.

> **Bootstrap 100/100 em todos esses nos, e gCF de 23,9%.** Numa matriz de
> 1,38 M de colunas o UFBoot satura em 100 independentemente do sinal subjacente.
> Suporte de bootstrap **nao e'** concordancia de genes, e aqui a diferenca e' de
> 23,9 contra 100. Relatar so o bootstrap seria relatar certeza que nao existe.

### Contraste com SF118, na mesma pipeline

| | gCF do no' da amostra |
|---|---|
| (SF118, *T. bovis*) | **94,7%** |
| (SF104, vizinhos) | **29,2%** |

Mesma pipeline, mesmo numero de genes, mesmo modelo. A diferenca nao e'
metodologica: SF118 caiu num no' facil e SF104 num no' duro.

## 3. Por que isto exige refacao, e nao interpretacao

O painel de 22 taxons **nao contem *Metahyphopichia***, que e' o **primeiro acerto
de TEF1 de SF104** (94,00%, contra 93,01% do 2o colocado). *Metahyphopichia* foi
segregado de *Hyphopichia* — ou seja, pertence precisamente ao grupo onde SF104
caiu, e **se anexaria no no' que ficou irresolvido**.

As duas coisas se somam: o no' esta irresolvido *e* falta dele o genero candidato
mais proximo pelo unico marcador codificante. Nao da' para decidir "genero novo"
sem ter testado contra o genero mais proximo.

Isto satisfaz o criterio de parada que havia sido escrito **antes** de ver a
arvore, em `provenance/identificacao_SF104_SF118/MARCADORES_SSU_TEF1.md`:

> "Se a arvore de 24 taxons colocar SF104 **dentro** de
> *Metahyphopichia*/*Hyphopichia*/*Isabelozyma*, a pergunta esta respondida. Se
> colocar **fora de todos**, ai sim um painel mais largo se justifica — e so entao."

SF104 saiu **fora de todos**. O criterio disparou.

## 4. O que fazer

Refazer o clado com **24 taxons**, acrescentando:

| Taxon | Motivo | Montagem |
|---|---|---|
| *Metahyphopichia silvanorum* | 1o acerto de TEF1 (94,00%) | `GCA_030574095.1` |
| *Isabelozyma gotoi* | 2o acerto de TEF1 (93,01%) | `GCA_003708205.2` |

Ambos ja baixados em `data/phylogenomics/_staging/`, conferidos por md5 contra o
painel — **zero duplicatas**. Os 22 BUSCOs existentes ficam em cache; so os dois
novos rodam. Custo: ~2 BUSCOs + as arvores (~6 h).

Ajustar `min_taxa_per_gene` de 18/22 para **20/24** (mesma fracao, ~83%).

## 5. Arquivos

- Arvores: `figuras/debaryomycetaceae_concord.tree`, `..._astral.tree`
- Figura: `figuras/debaryomycetaceae_concordancia.svg`
- Concordancia: `figuras/debaryomycetaceae_concord.cf.stat`
- Resumo da corrida: `debaryomycetaceae_summary.txt`

Comando da concordancia (nao esta no `.smk`, roda a parte):

```bash
iqtree3 -t trees/concat.treefile --gcf trees/genetrees.treefile \
        -s trees/concat.super.fa --scf 100 --prefix trees/concord -T 8 --redo
```

---

> **SUPERADO em 17/12/2026.** O resultado corrente e o de 24 taxons, em
> `SF104_POSICAO_24TAXONS.md`. A previsao feita aqui - de que o taxon faltante
> (*Metahyphopichia*) explicava o no irresolvido - foi **refutada**: com 24
> taxons o gCF caiu de 29,2% para 20,6%. Este arquivo fica como registro do
> raciocinio e do teste.
