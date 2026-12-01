# Diagnóstico de identidade de amostras — entrega CT185-013

**Data:** 30 de novembro de 2026
**Escopo:** quatro isolados sequenciados (SF104, SF118, SF072, SF109)
**Conclusão:** dois isolados válidos, dois com organismo diferente do pretendido

---

## 1. Resumo

| Isolado | Barcodeado como | Sequenciado | Veredito |
|---|---|---|---|
| **SF104** | Metschnikowiaceae | **o mesmo** | válido |
| **SF118** | Wickerhamomycetaceae | **o mesmo** | válido |
| **SF072** | cf. *Papiliotrema* | **SF090** (outro isolado, não SF118) | mistura |
| **SF109** | cf. *Colacogloea* | ***Ogataea cecidiorum*** | troca de tubo |

Os dois basidiomicetos pretendidos estão ausentes dos dados. Ambos foram
substituídos por ascomicetos.

---

## 2. Como o problema foi detectado

A detecção veio da verificação de identidade de amostra: buscar, na montagem,
a D1/D2 obtida por Sanger para aquele isolado. A atribuição taxonômica do
projeto foi feita sobre o Sanger, não sobre o genoma — sem esse elo, nada
ligava as duas evidências.

| Isolado | Identidade Sanger ↔ montagem | BUSCO (lineage atribuída) |
|---|---|---|
| SF104 | **100,00%** (exato) | 99,3% |
| SF118 | **100,00%** (exato) | 98,9% |
| SF072 | 87,25% | 27,4% |
| SF109 | 46,28% | 11,1% |

A correlação é perfeita: os dois isolados com BUSCO catastrófico são exatamente
os dois cuja montagem não contém a D1/D2 esperada.

**Primeira hipótese, descartada:** suspeitou-se de que as linhagens BUSCO
construídas com poucos genomas (11 para Microbotryomycetes, 26 para
Tremellomycetes, contra 75 para Saccharomycetes) explicassem a baixa
completude. As linhagens foram verificadas e estão íntegras (3077 e 3477 HMMs,
contagens coerentes com `dataset.cfg`) e corretamente atribuídas a cada
amostra. A correlação com o número de genomas-fonte era coincidência.

---

## 3. Evidências

### 3.1 Matriz cruzada: cada Sanger contra cada montagem

```
             SF104     SF118     SF072     SF109
SF104       100.0%     51.7%     51.7%     57.6%
SF118        50.5%    100.0%    100.0%     49.7%
SF072        46.5%     45.4%     87.3%     51.3%
SF109        45.9%     45.2%     51.5%     46.3%
```

- A D1/D2 do **SF118 bate 100% exato na montagem do SF072**
- A D1/D2 do **SF109 não bate com nenhuma** das quatro (máximo 51,5%, ruído)
- Descarta a hipótese de rótulos Sanger trocados entre si: não há casamento
  cruzado entre SF072 e SF109

### 3.2 BUSCO com a linhagem do clado oposto

| Isolado | vs linhagem atribuída | vs `saccharomycetes_odb12` |
|---|---|---|
| SF072 | 27,4% (tremellomycetes) | **99,1%** |
| SF109 | 11,1% (microbotryomycetes) | **99,1%** |

Os dois são ascomicetos, não basidiomicetos. As montagens em si são de alta
qualidade — o problema nunca foi a montagem.

### 3.3 Similaridade genoma-inteiro (Jaccard de 31-meros, esboço MinHash)

```
             SF104     SF118     SF072     SF109
SF104       100.0%      0.0%      0.0%      0.1%
SF118         0.0%    100.0%     80.9%      0.1%
SF072         0.0%     80.9%    100.0%      0.0%
SF109         0.1%      0.1%      0.0%    100.0%
```

**SF072 e SF118 compartilham 80,9% dos 31-meros** — equivalente a ANI acima de
99%, ou seja o mesmo organismo. Os demais pares ficam em ~0%, como esperado
para espécies distintas. A diferença para 100% se explica pela contaminação
bacteriana do SF072 e pela fragmentação distinta das duas montagens.

### 3.4 Identificação do organismo no SF109

D1/D2 extraída da montagem (NODE_105, cobertura 2384×, rDNA completo):

```
Pichia sp. BZ159                     100%
Pichia sp. HA1559                    100%
Pichia trehalophila                   99%
Ogataea cecidiorum KBP 3846           99%
Ogataea salicorniae CBS:8071          99%
Ogataea methanolica CBS:6515          99%
```

***Ogataea* sp.** (Pichiaceae), levedura metilotrófica. Identidade de 99–100%
com espécies **já descritas** — não é espécie nova.

> **Correção registrada:** uma análise preliminar pelo Kraken2 sugeriu
> "Saccharomycetaceae possivelmente nova". Estava errada: *Ogataea* é mal
> representada no banco do Kraken, e o sinal difuso entre vários gêneros foi
> interpretado equivocadamente como "ausente do banco". A D1/D2 é a evidência
> confiável aqui, e indica Pichiaceae.

---

## 3.5 Cruzamento com o banco do laboratório (01/12/2026)

O laboratório cruzou os barcodes extraídos contra seu banco próprio (313 D1/D2
ativas, 8 ITS). O resultado **corrige três conclusões** desta análise e resolve
duas pendências.

### Correção 1: o minoritário de SF072 é EXATAMENTE o organismo pretendido

Reportado aqui como "87,25% de identidade — pode ser o *Papiliotrema*
pretendido, ou um terceiro organismo relacionado". **Errado.** Contra o banco a
identidade é **100,00%**, em 556 bases alinhadas, zero mismatches.

Causa do erro: `verify_sample_identity.py` comparava posição a posição, **sem
gaps**. Há 2 indels entre as sequências, e um desloca o frame desde o início,
fazendo tudo depois divergir — 87,25% em vez de 100%. Confirmado por
alinhamento global independente. **Corrigido**: a função agora alinha com gaps
na janela candidata.

A consequência era grave: o script podia reportar casamento verdadeiro como
falha e marcar amostra correta como trocada.

Conclusão revista: **o basidiomiceto pretendido está presente na cultura de
SF072**, a ~7% da abundância (cobertura 3,3× contra 43×), e é recuperável.

### Correção 2: o dominante de SF072 é SF090, não SF118

Reportado aqui como "é o mesmo organismo do SF118". A D1/D2 é **idêntica** em
SF118 e SF090 (e 99,65% em SF119), então o marcador não distingue os três.

Resolvido por alinhamento genoma-inteiro (minimap2 asm5) de SF072 contra SF118:

```
11.760.885 bases alinhadas | identidade 99,9758% | 4.895 diferenças (0,0416%)
```

Os QV das duas montagens (44,6 e 45,2) prediriam ~0,007% de divergência por
erro de montagem. O observado é **seis vezes maior** — divergência de linhagem,
não de erro. **SF118 está descartado como fonte.** Com SF119 excluído pela
D1/D2, **SF090 é o candidato restante**.

### Correção 3: SF109 é troca de tubo, não sobrecrescimento

Esta análise argumentou que a causa provável era sobrecrescimento por
contaminante de crescimento rápido, "e não troca de tubos". O contexto de
bancada inverte isso para SF109:

- o dominante é *Ogataea cecidiorum*, 100% idêntico a **17 isolados** do banco
- SF109 está cercado de *O. cecidiorum* na **mesma corrida** (2025-10-22):
  SF105, SF107, SF108, SF110, SF114, SF115
- não há **nenhum** vestígio de *Colacogloea* nos dados

Vizinhos imediatos de placa sendo exatamente a espécie encontrada é evidência
mais forte que meu raciocínio por abundância. **Suspeitos: SF107, SF108, SF110.**

Isso também fecha uma pendência do laboratório: a ITS de SF109 havia dado
*Ogataea* contra uma D1/D2 de *Colacogloea*, atribuído a viés dos primers
ITS1/ITS4. O genoma mostra que a ITS estava certa — o rótulo da cultura é que
está errado.

### Os dois casos têm causas DIFERENTES

| | SF072 | SF109 |
|---|---|---|
| Organismo pretendido presente? | **sim, a ~7%** | não, nenhum vestígio |
| Dominante | outro isolado do próprio projeto (SF090) | isolado vizinho de placa |
| Leitura | **mistura / contaminação cruzada** | **troca de tubo** |
| Recuperável dos dados? | não, mas recuperável da cultura | não |

Tratar os dois como o mesmo problema foi um erro desta análise.

## 4. Causa mais provável

**Sobrecrescimento por contaminante de crescimento rápido**, não troca de tubos.

O que sustenta:

1. Os **dois** isolados perdidos eram basidiomicetos (*Papiliotrema*,
   *Colacogloea*) — leveduras de crescimento notoriamente lento
2. Os **dois** substitutos são ascomicetos de crescimento rápido
3. O substituto do SF109 é uma *Ogataea*, metilotrófica comum em ambiente e
   laboratório — perfil clássico de contaminante
4. O substituto do SF072 é o organismo do SF118, consistente com contaminação
   cruzada entre culturas manipuladas na mesma ocasião

Numa cultura não totalmente pura, o ascomiceto domina a biomassa até a
extração de DNA. A hipótese explica os dois casos simultaneamente e **não
depende de erro de rotulagem**, que não pôde ser verificado na bancada.

A alternativa (troca de tubos) explicaria o SF072, mas explica mal o SF109:
seria necessário um quinto tubo, de organismo não presente em nenhuma das
outras amostras.

---

## 5. Contaminação bacteriana (questão separada)

Quantificada por **pares de base**, não por contagem de contigs:

| Isolado | Eucarioto | Bactéria | Não classificado |
|---|---|---|---|
| SF104 | 99,22% | **0,01%** | 0,59% |
| SF118 | 84,83% | **10,17%** (1,36 Mb) | 3,23% |
| SF072 | 88,54% | 1,36% | 8,37% |
| SF109 | 97,03% | 0,70% | 2,04% |

> **Correção registrada:** um relato preliminar afirmou "51% dos contigs do
> SF118 são *Staphylococcus*". Verdade em contagem de contigs, mas enganoso: em
> pares de base são **10,17%**. O relatório do Kraken2 conta contigs e
> superestima contaminante fragmentado em contigs pequenos. A métrica relevante
> para submissão é a de bases.

O SF118 precisa de filtragem de ~1,36 Mb antes de submeter. O SF104 está
essencialmente limpo.

---

## 6. Consequências

**Prossegue:** SF104 e SF118 — genomas de alta qualidade, identidade
confirmada, aptos a anotação e descrição.

**Não prossegue:** SF072 e SF109. Nenhum reprocessamento dos dados atuais
recupera um organismo que não foi sequenciado.

**Ação de bancada necessária:** re-estriar as culturas originais de SF072 e
SF109, barcodear colônias individuais, verificar se o basidiomiceto persiste
como minoria. Se não, re-isolar da fonte ambiental.

**O que funcionou:** a verificação de identidade detectou o problema antes de
qualquer publicação. É a razão de existir dessa etapa — uma troca ou
sobrecrescimento não produz erro algum na análise e invalidaria silenciosamente
a descrição da espécie.
