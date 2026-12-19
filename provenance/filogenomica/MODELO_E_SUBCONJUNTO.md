# Modelo heterogeneo entre sitios e subconjunto de genes: a posicao de SF104 resiste

**Data:** 18/12/2026
**Desenho:** controle de duas vias, para separar efeito do modelo do efeito dos genes

---

## 1. Por que foi preciso reduzir a matriz

`LG+C20+F+G` sobre a matriz cheia (1,38 M de colunas) exigiu **85 GB** numa
maquina de **91 GB**. O IQ-TREE ignorou o teto `-mem 40G` ("Too low -mem,
automatically increased to 85044 MB"), chegou a **68,8 GB de RSS** com 19 GB
disponiveis e 7 GB de swap, e foi **encerrado por PID** antes que o OOM killer o
fizesse — o passo seguinte do script teria comecado em seguida e perdido mais
horas.

> Encerrado por PID, nao por `pkill -f`: o padrao do script aparece na propria
> linha de comando do shell remoto, e `pkill -f` ja matou a sessao neste projeto.

Memoria escala com sitios. A analise foi refeita sobre os **600 genes de maior
treeness**: 264.993 colunas (19% da matriz), ocupacao media de **99,1%**, ~16 GB.

## 2. O desenho de controle

Reduzir os genes E trocar o modelo ao mesmo tempo tornaria qualquer mudanca
ambigua entre as duas causas. Entao o subconjunto rodou com **os dois** modelos:

| Comparacao | isola |
|---|---|
| top600 + `LG+F+G4` **vs** cheia + `LG+F+G4` | efeito do **subconjunto** |
| top600 + `LG+C20+F+G` **vs** top600 + `LG+F+G4` | efeito do **modelo** |

## 3. Topologia

| Braco | vs matriz cheia (21 clados internos) |
|---|---|
| top600 + `LG+F+G4` | **identica** |
| top600 + `LG+C20+F+G` | difere em **2 clados** |
| cheia + ASTRAL | difere em 1 clado |

Os clados que o C20 mudou: `(Meyerozyma, Yamadazyma)` virou
`(Debaryomyces, Meyerozyma)`, com o clado maior ao redor acompanhando. E' a
regiao **mais distante** de SF104 na arvore, e sao justamente os nos de gCF mais
baixo do painel inteiro (10,9% e 19,2%).

**O clado `(SF104, Isabelozyma)` esta' presente nos quatro bracos**, sempre com
100/100.

Isto e' mais forte do que "nada mudou": o modelo **tem** poder demonstrado de
rearranjar nos nesta arvore — ele exerceu esse poder nos nos fracos e nao tocou o
de SF104. Se nada tivesse mudado em lugar nenhum, a checagem poderia ser apenas
insensivel.

## 4. Teste AU nos tres bracos

| Hipotese | cheia+LG | top600+LG | top600+C20 |
|---|---|---|---|
| **SF104 irma de *Isabelozyma*** | **1** | **1** | **1** |
| irma de (*Danielozyma*+*Metahyphopichia*) | 5,9e-20 | 1,1e-38 | 4,5e-05 |
| irma de *Metahyphopichia* | 5,4e-07 | 3,6e-07 | 2,0e-49 |
| irma de *Danielozyma* | 5,9e-53 | 8,3e-100 | 6,4e-69 |
| DENTRO de *Isabelozyma* | 7,4e-33 | 1,2e-42 | 1,4e-10 |
| irma de *Hyphopichia* | 3,8e-52 | 8,5e-05 | 4,4e-82 |
| **fora de todos** | 2,0e-47 | **0,0501** | **1,1e-73** |

A linha que importa e' a ultima. Com o subconjunto sob o modelo antigo,
"SF104 basal ao grupo inteiro" volta ao conjunto de confianca de 95% **no limite**
(p = 0,0501). Isso e' **perda de poder** — 265 mil sitios contra 1,38 M — e o
controle e' o que permite dizer isso: a unica coisa que mudou entre
`cheia+LG` e `top600+LG` foi a quantidade de dados.

O modelo melhor **restaura a rejeicao de forma decisiva** (1,1e-73). Ou seja, a
heterogeneidade entre sitios nao so' deixa de derrubar a conclusao: ela a
reforca.

Sem o controle, o 0,0501 teria sido atribuido ao modelo, e a conclusao seria o
oposto da correta.

## 5. gCF: filtrar genes nao ajuda, como previsto

| Conjunto | gCF no no' de SF104 |
|---|---|
| 2.300 genes | 20,6% |
| top 600 por treeness, `LG+F+G4` | **16,4%** |
| top 600 por treeness, `C20` | **16,4%** |

**Caiu.** Selecionar por treeness nao melhora a concordancia neste no' — confirma
que o gCF baixo nao e' ruido removivel, e sim falta de poder por gene num no'
profundo (gDFP de 65%). Treeness mede onde a divergencia do gene esta'
concentrada; nao mede acuracia naquele no' especifico.

## 6. Conclusao

A posicao de SF104 como **grupo-irmao de *Isabelozyma*** resiste a:

- troca de modelo para heterogeneo entre sitios (`LG+C20+F+G`, via PMSF)
- reducao a 26% dos genes, selecionados por sinal filogenetico
- metodo de coalescencia (ASTRAL), que nao compartilha a premissa da concatenacao
- teste AU, que exclui as seis alternativas testadas

**A filogenomica de SF104 esta' encerrada.** O que resta nao e' mais pergunta
filogenetica e sim taxonomica — ver `IDENTIDADE_PROTEOMAS.md`.

## 7. Arquivos

```
figuras/top600_lg.treefile            top600 + LG+F+G4
figuras/top600_pmsf.treefile          top600 + LG+C20+F+G
figuras/top600_lg_au.iqtree           teste AU, top600 + LG
figuras/top600_pmsf_au.iqtree         teste AU, top600 + C20
figuras/top600_*_concord.cf.tree      gCF/sCF de cada braco
```
