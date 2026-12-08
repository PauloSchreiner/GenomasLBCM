# Teste empírico do código genético nuclear

**Data:** 08/12/2026
**Resultado:** tabela 12 confirmada para SF104; tabela 1 confirmada para SF109 e SF118.

---

## Por que testar

A escolha da tabela de tradução era puramente **taxonômica**: SF104 é
Metschnikowiaceae, que pertence ao clado **CUG-Ser1**, logo CUG = serina (tabela
12); SF109 (*Ogataea*, Pichiaceae) e SF118 (Phaffomycetales) estão fora dele, logo
CUG = leucina (tabela 1).

O peso da decisão é alto: em SF104, **3.204 das 5.353 proteínas** diferem entre as
duas tabelas. Um erro aqui é sistemático em todo o proteoma, e não apareceria em
nenhuma métrica de qualidade.

## O teste

Espécies do clado CUG-Ser1 carregam um **seril-tRNA com anticódon CAG** — uma
molécula quimérica, com características de tRNA de Ser e de Leu, que decodifica CUG
como serina. Sua presença é evidência positiva do código alternativo; sua ausência,
do código padrão.

### A primeira tentativa não discriminava nada

Buscar `Type == Ser && Codon == CAG` na saída padrão do tRNAscan-SE dá **zero em
todas as amostras, inclusive em SF104**. Causa: a coluna `Type` é derivada do
**anticódon pelo código padrão**, e anticódon CAG sempre mapeia para Leu,
independentemente do organismo.

**O teste falhou o próprio controle positivo** — e foi isso que revelou o defeito.
Sem SF104 no painel, o resultado "ausente em SF109" pareceria confirmação.

### O teste correto: modelo de covariância por isotipo

`tRNAscan-SE -s/--isospecific` pontua cada tRNA contra modelos de covariância de
cada isotipo, independentes do anticódon. A **estrutura** do tRNA é o que delata o
seril-tRNA quimérico.

```bash
tRNAscan-SE -E -o <amostra>.iso.txt -s <amostra>.isospecific.txt --thread 2 <montagem>
```

Depois, cruzar os dois arquivos: o principal tem o anticódon, o `isospecific` tem os
escores. Para o tRNA de anticódon CAG, comparar escore **Leu** contra escore **Ser**.

## Resultado

| Amostra | Clado | Leu | Ser | Veredito | Tabela |
|---|---|---|---|---|---|
| **SF104** | Metschnikowiaceae — **controle positivo** | 77,1 | **86,9** | CUG-Ser1 | **12** ✓ |
| **SF109** (R0003) | *Ogataea*, Pichiaceae | **74,9** | 61,0 | código padrão | **1** ✓ |
| **SF118** | Phaffomycetales | **60,2** | 33,4 | código padrão | **1** ✓ |

O `Anticodon_predicted_isotype` sai `Leu` nas três — confirmando que a coluna
derivada do anticódon não serve para este teste.

Cada amostra tem **exatamente um** tRNA de anticódon CAG, o que é o esperado: é um
gene de cópia única.

## Leitura

As três atribuições taxonômicas se confirmam por evidência independente do próprio
genoma. A margem em SF104 (+9,8 a favor de Ser) é menor que as margens de código
padrão (+13,9 em SF109, +26,8 em SF118), o que é coerente com a natureza quimérica
do tRNA — ele pontua razoavelmente bem nos dois modelos, por construção.

## Ressalva

O teste é sobre o **tRNA**, não sobre a tradução. Ele mostra que a maquinaria do
código alternativo está presente (SF104) ou ausente (SF109, SF118). Em espécies de
tradução ambígua — que existem no clado — a proporção Ser/Leu em cada posição CUG
não é binária, e nenhuma tabela única a representa. Para os fins desta pipeline, a
tabela escolhida é a melhor aproximação disponível.

Dados: `trna_cag_isotipo.tsv`, e as saídas completas em
`results/qc_reports/trnascan/`.
