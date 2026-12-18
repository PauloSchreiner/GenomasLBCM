# Identidade de proteomas: a regua de genero nao separa neste painel

**Data:** 18/12/2026
**Base:** 2.300 ortologos BUSCO aparados, 24 taxons, 276 pares
**Script:** `scripts/phylogenomics/identidade_proteomas.py`

---

## 1. Por que, e por que calibrando por dentro

A pergunta "SF104 e' genero novo?" travou na filogenia: o no' que define o
grupo-irmao tem gCF de 20,6%. Esta analise ataca a mesma pergunta por um eixo que
**nao depende de resolver aquele no'** — a divergencia global entre proteomas.

Importar um limiar de fronteira de genero da literatura estaria **errado**: os
valores publicados sao calculados sobre proteoma inteiro por melhor-acerto-
reciproco, e aqui usamos ortologos BUSCO de copia unica, que sao conservados por
construcao e dao identidade sistematicamente mais alta. Seria comparar coisas
medidas de formas diferentes.

Em vez disso, **calibra-se por dentro**: o painel ja contem generos com varias
especies. A identidade dentro deles, medida do mesmo jeito e sobre os mesmos
genes, e' a referencia de "congenere neste painel".

## 2. A regua, e o que ela mostra

| Classe | n | min | media | max |
|---|---|---|---|---|
| mesmo genero | 7 | **72,55** | 81,94 | 95,21 |
| generos diferentes | 246 | 57,38 | 64,23 | **72,70** |

**As faixas se tocam: 72,70% entre generos contra 72,55% entre congeneres.**
Nao existe limiar limpo neste painel. O script aborta a leitura ingenua com um
aviso explicito em vez de deixar o numero virar conclusao.

Os pares de mesmo genero, abertos:

| identidade | par |
|---|---|
| 95,21 | *Isabelozyma heimii* x *I. rhagii* |
| 86,67 | *I. gotoi* x *I. heimii* |
| 86,63 | *I. gotoi* x *I. rhagii* |
| 83,65 | *Priceomyces castillae* x *P. haplophilus* |
| 76,33 | *Hyphopichia burtonii* x *H. pseudoburtonii* |
| **72,55** | *H. homilentoma* x *H. pseudoburtonii* |
| **72,55** | *H. burtonii* x *H. homilentoma* |

E o maior entre generos diferentes: **72,70%**, *Debaryomyces hansenii* x
*Schwanniomyces occidentalis*.

**A causa da sobreposicao e' *Hyphopichia*.** O genero, como esta' circunscrito,
abriga internamente divergencia (72,55%) maior do que a que separa *Debaryomyces*
de *Schwanniomyces* (72,70%). Ou seja: **em Debaryomycetaceae a fronteira de
genero nao esta' num valor consistente de identidade.** Nenhuma conclusao de
genero pode sair so deste numero — nem para SF104, nem para ninguem.

## 3. O que o numero diz mesmo assim

SF104 contra cada genero vizinho, e esses generos entre si:

| Par | identidade media |
|---|---|
| **SF104 x *Isabelozyma*** | **73,57%** |
| **SF104 x *Metahyphopichia*** | **72,79%** |
| **SF104 x *Hyphopichia*** | **72,72%** |
| SF104 x *Danielozyma* | 71,34% |
| *Isabelozyma* x *Metahyphopichia* | 71,18% |
| *Isabelozyma* x *Hyphopichia* | 70,81% |
| *Hyphopichia* x *Metahyphopichia* | 70,46% |
| *Isabelozyma* x *Danielozyma* | 70,37% |

**SF104 e' mais parecida com tres generos vizinhos do que esses generos sao entre
si.** Nao e' proxima de *um* deles; e' intermediaria, e um pouco acima de todos.

Duas leituras, e a segunda e' a que se sustenta:

- *Nao sustentada:* "esta' dentro de algum genero, so nao sabemos qual." Se
  estivesse, seria nitidamente mais proxima de um.
- **Sustentada:** e' uma linhagem que divergiu **perto da base** do grupo
  {*Isabelozyma*, *Hyphopichia*, *Metahyphopichia*, *Danielozyma*}, antes de eles
  se separarem entre si, e evoluiu **devagar** desde entao.

A segunda leitura e' independentemente confirmada pelos comprimentos de ramo:
a distancia raiz-ate-ponta de SF104 (0,7781) e' a **menor** da vizinhanca e
praticamente o minimo do painel (0,7740) — ver a correcao na secao 3c de
`SF104_POSICAO_24TAXONS.md`. Linhagem lenta e de divergencia basal explica, ao
mesmo tempo, a identidade mais alta com todo mundo e a posicao irresoluta na
arvore: ha' pouca substituicao privada para informar o no'.

## 4. Conclusao

**A identidade de proteomas tambem nao resolve a pergunta de genero**, e por um
motivo que vale registrar: em Debaryomycetaceae o genero nao e' delimitado por
identidade. *Hyphopichia* e' internamente mais diverso que a distancia entre dois
generos aceitos.

Isso tem uma consequencia desconfortavel e honesta: **"genero novo" aqui nao e'
uma pergunta puramente empirica.** Com os dados disponiveis, SF104 pode ser
descrita como genero novo (linhagem basal, fora de todos os generos testados) ou
como especie de um *Hyphopichia*/*Isabelozyma* de circunscricao ampla, e os dados
nao escolhem — a escolha e' de convencao taxonomica, e cabe ao orientador e a
literatura do grupo, nao a arvore.

## 5. Arquivos

```
provenance/filogenomica/figuras/debaryo24_identidade_proteomas.tsv   matriz 24x24
provenance/filogenomica/figuras/debaryo24_identidade_pares.tsv       276 pares classificados
```

```bash
python3 scripts/phylogenomics/identidade_proteomas.py \
    --aln-dir results/phylogenomics/debaryomycetaceae/trimmed/aln \
    --out-matriz results/phylogenomics/debaryomycetaceae/reports/identidade_proteomas.tsv \
    --out-pares  results/phylogenomics/debaryomycetaceae/reports/identidade_pares.tsv \
    --amostra SAMPLE_SF104
```
