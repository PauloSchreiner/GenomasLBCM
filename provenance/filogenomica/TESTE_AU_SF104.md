# Teste AU: a posicao de SF104 esta' resolvida, e as alternativas excluidas

**Data:** 18/12/2026
**Base:** supermatriz de 24 taxons, 2.300 genes, 1.380.993 colunas, LG+F+G4
**Replicas:** 10.000 (RELL)

---

## 1. A pergunta certa para um no' que nao resolve

Com gCF de 20,6% nao da' para afirmar "a posicao e' X". Mas da' para perguntar
**"quais posicoes eu consigo REJEITAR?"** — e isso e' publicavel, porque uma
afirmacao de exclusao nao precisa que o no' esteja resolvido.

Sete topologias foram comparadas, diferindo **so** na posicao de SF104 (geradas
por poda-e-reenxerto, nao a mao — ver `gera_hipoteses_posicao.py`).

## 2. Resultado

| Hipotese | deltaL | p-AU | |
|---|---|---|---|
| **SF104 irma de *Isabelozyma*** (topologia de ML) | 0 | **1** | **aceita** |
| irma de (*Danielozyma* + *Metahyphopichia*) | 3.181 | 5,9e-20 | rejeitada |
| irma de *Metahyphopichia* | 5.571 | 5,4e-07 | rejeitada |
| irma de *Danielozyma* | 6.736 | 5,9e-53 | rejeitada |
| **DENTRO de *Isabelozyma*** | 175.520 | 7,4e-33 | rejeitada |
| irma de *Hyphopichia* | 9.674 | 3,8e-52 | rejeitada |
| **fora de todos** (basal ao grupo inteiro) | 12.956 | 2,0e-47 | rejeitada |

**A topologia de ML e' a unica no conjunto de confianca de 95%.** O mesmo vale
para os testes KH, SH, c-ELW e bp-RELL, todos concordantes.

As duas exclusoes que mais importam:

- **"dentro de *Isabelozyma*" rejeitada** (p = 7,4e-33). SF104 nao e' uma especie
  do genero. O deltaL de 175.520 e' de longe o pior de todos — e' a hipotese
  menos compativel com os dados.
- **"fora de todos" rejeitada** (p = 2,0e-47). SF104 tambem nao e' basal ao grupo
  {*Isabelozyma*, *Hyphopichia*, *Metahyphopichia*, *Danielozyma*}.

Posicao: **grupo-irmao do genero *Isabelozyma***, especificamente.

## 3. Como isto convive com gCF de 20,6%

Nao ha' contradicao: as duas medidas respondem perguntas diferentes.

| | pergunta | resposta |
|---|---|---|
| **gCF** | quantas arvores de gene, individualmente, recuperam este ramo? | 20,6% |
| **AU** | o conjunto dos dados prefere esta topologia as alternativas? | sim, decisivamente |

Um gene BUSCO tem algumas centenas de aminoacidos — **pouquissimo poder** para
resolver um no' profundo sozinho. O gDFP de 65% diz exatamente isso: em dois
tercos das arvores de gene os taxons nem chegam a formar um dos tres arranjos,
porque aquelas arvores estao mal resolvidas. gCF baixo aqui mede **falta de poder
por gene**, nao ambiguidade do sinal somado.

O teste AU soma os 1,38 milhao de sitios e pergunta qual topologia o conjunto
prefere. A resposta e' inequivoca.

### A ressalva que precisa vir junto

A concatenacao soma o **sinal** e tambem o **vies sistematico**. Com 1,38 M de
sitios, uma preferencia errada mas consistente por sitio tambem viraria p-AU
esmagador. Por isso o resultado nao se sustenta sozinho — o que o sustenta e' a
convergencia de metodos com premissas diferentes:

| Metodo | premissa | posicao de SF104 |
|---|---|---|
| Concatenacao (ML) | um historico comum a todos os genes | irma de *Isabelozyma* |
| **ASTRAL** (coalescencia) | genes tem historicos proprios (ILS) | **irma de *Isabelozyma*** |
| Teste AU | — | exclui as outras seis |
| Identidade de proteomas | — | *Isabelozyma* e' a mais proxima (73,57%) |

A ASTRAL e' a checagem que importa: ela **nao** compartilha a premissa da
concatenacao, e mesmo assim chega a mesma posicao.

**O que ainda pode derrubar isto e' inadequacao de modelo** — `LG+F+G4` assume
composicao de aminoacidos homogenea entre sitios, o que e' sabidamente insuficiente
para divergencias profundas. E' exatamente o que um modelo heterogeneo entre
sitios (PMSF, `LG+C60+F+G`) testaria, e e' a analise que falta.

## 4. Conclusao revista

A posicao de SF104 **esta' resolvida**: grupo-irmao de *Isabelozyma*, com as seis
alternativas testadas excluidas e com concordancia entre concatenacao,
coalescencia e identidade de proteomas.

O gCF de 20,6% **nao** contradiz isso; ele quantifica o poder por gene, e deve
ser relatado junto, nao no lugar.

**A pergunta que sobra nao e' mais filogenetica, e' taxonomica:** grupo-irmao de
*Isabelozyma* pode ser descrito como genero novo **ou** como *Isabelozyma* de
circunscricao ampliada. A filogenia nao decide isso — e a identidade de proteomas
mostrou por que (em Debaryomycetaceae o genero nao e' delimitado por identidade;
ver `IDENTIDADE_PROTEOMAS.md`). E' decisao de convencao.

## 5. Comandos

```bash
# 1. topologias alternativas, por poda-e-reenxerto
python3 scripts/phylogenomics/gera_hipoteses_posicao.py \
    --treefile .../trees/concat.treefile --taxon SAMPLE_SF104 \
    --hipotese "irma_de_Isabelozyma=REF_Isabelozyma_gotoi+REF_Isabelozyma_heimii+REF_Isabelozyma_rhagii" \
    --hipotese "DENTRO_de_Isabelozyma=REF_Isabelozyma_gotoi" \
    ... \
    --out hipoteses_SF104.nwk --out-rotulos hipoteses_SF104.rotulos.tsv

# 2. teste AU. -n 0: so avalia as arvores de -z, sem busca.
iqtree3 -s .../concat.super.fa -m LG+F+G4 \
        -z .../hipoteses_SF104.nwk -n 0 -zb 10000 -au \
        --prefix .../au_SF104 -T 22 --redo
```

O gerador detectou e omitiu que `irma_de_Isabelozyma` **e'** a topologia de ML —
sem esse guarda, a mesma arvore entraria duas vezes e ganharia dois p-valores.

## 6. Arquivos

```
provenance/filogenomica/figuras/debaryo24_au_SF104.iqtree    saida completa
provenance/filogenomica/figuras/hipoteses_SF104.nwk          as 7 topologias
provenance/filogenomica/figuras/hipoteses_SF104.rotulos.tsv  ordem -> rotulo
```
