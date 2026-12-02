# Resumo por genoma — entrega CT185-013

**Data:** 01/12/2026 · **Pipeline:** GenomasLBCM
**Veredito:** 2 genomas válidos (SF104, SF118), 2 com organismo diferente do pretendido

---

## Visão comparativa

| | SF104 | SF118 | SF072 | SF109 |
|---|---|---|---|---|
| **Veredito** | **válido** | **válido** | mistura | troca de tubo |
| Reads (limpas) | 16,6 M | 17,0 M | 18,9 M | 20,0 M |
| Q30 | 94,3% | 94,6% | 94,5% | 94,8% |
| Genoma estimado (k-meros) | 14,36 Mb | 13,69 Mb | 13,00 Mb | 15,58 Mb |
| Heterozigose | 0,0066% | 0,0113% | 0,0151% | 0,0559% |
| Montagem (≥1 kb) | 13,23 Mb | 12,15 Mb | 11,93 Mb | 14,02 Mb |
| Montagem / estimado | 0,921 | 0,887 | 0,917 | 0,900 |
| Contigs ≥1 kb (total) | **33** (56) | 419 (2317) | 185 (1803) | 143 (324) |
| Maior contig | **2,64 Mb** | 1,09 Mb | 1,09 Mb | 682 kb |
| **N50** | **1,33 Mb** | 286 kb | 343 kb | 239 kb |
| L50 | **4** | 14 | 12 | 20 |
| GC | 37,83% | 40,84% | 40,70% | 35,79% |
| **QV de consenso** | **55,78** | 44,56 | 45,19 | 44,92 |
| Correções pypolca | 35 SNP / 0 indel | 408 / 60 | 311 / 80 | 350 / 105 |
| Bactéria (por bases) | **0,01%** | 10,17% | 1,36% | 0,70% |
| **BUSCO genoma** | **99,3%** | **98,9%** | 27,4%ⁱ | 11,1%ⁱ |
| **BUSCO proteoma** | **97,5%** | **96,9%** | — | — |
| Genes preditos | 5.353 | 5.718 | — | — |

ⁱ Linhagem incorreta porque o organismo não é o pretendido. Contra a linhagem
certa (`saccharomycetes_odb12`), ambos dão **99,1%** de completude.

---

## SF104 — válido, e o melhor resultado da entrega

**Identidade confirmada:** a D1/D2 obtida por Sanger é substring **exata** da
montagem — 540/540 nt, posições 53–592, fita negativa. Zero divergência.

### Métricas

| Montagem | |
|---|---|
| Tamanho (≥1 kb) | 13.226.344 bp |
| Contigs ≥1 kb | **33** (56 no total) |
| Maior contig | 2.637.244 bp |
| N50 / L50 | **1.329.729 bp / 4** |
| GC | 37,83% |
| QV de consenso | **55,78** (≈1 erro a cada 380 kb) |
| Indels corrigidos | **0** |
| Contaminação bacteriana | **0,01%** das bases |

| Completude | |
|---|---|
| BUSCO genoma (`saccharomycetes_odb12`) | **C 99,3%** · D 0,1% · M 0,6% |
| BUSCO proteoma | **C 97,5%** · D 0,1% · M 2,2% |
| Genes preditos | 5.353 (média 544 aa, maior 4.971 aa) |
| Repetições mascaradas | 5,91% |

**N50 de 1,33 Mb com L50 de 4 a partir de Illumina aproxima-se de escala
cromossômica** — metade do genoma está em 4 contigs. Com QV 55,78 e zero indels,
é o genoma mais limpo da entrega.

### Particularidade crítica: código genético alternativo

SF104 é Metschnikowiaceae, família do clado **CUG-Ser1**, onde o códon CUG
codifica **serina** e não leucina (tabela 12 do NCBI). A anotação foi feita com
essa tabela.

**3.204 proteínas (59,9% do proteoma) diferem** da tradução padrão. Sob o código
errado, quase 60% das proteínas teriam serina trocada por leucina em ao menos
uma posição — erro que contaminaria eggNOG, InterProScan, dbCAN e qualquer
filogenômica de proteína, sem produzir nenhuma mensagem de erro.

### Posição taxonômica

D1/D2 com 96% de identidade a *Candida albicans* como melhor hit, e 88–89% a
*Candida linzhiensis* e *Yamadazyma* sp. Todos do clado CUG-Ser1. **Divergência
de 4% no marcador padrão é incompatível com espécie descrita** — sustenta a
premissa de novidade taxonômica, e é o mais divergente dos quatro.

O ITS extraído tem **330 nt**, curto para ITS1+5.8S+ITS2 (esperado 400–900).
As fronteiras do HMM invadiram a região. **Serve para BLAST, não para depósito**
sem revisão manual dos limites.

---

## SF118 — válido, com contaminação a filtrar

**Identidade confirmada:** D1/D2 Sanger é substring **exata** da montagem.

### Métricas

| Montagem | |
|---|---|
| Tamanho (≥1 kb) | 12.152.605 bp |
| Contigs ≥1 kb | 419 (2.317 no total) |
| Maior contig | 1.089.321 bp |
| N50 / L50 | 285.545 bp / 14 |
| GC | 40,84% |
| QV de consenso | 44,56 (≈1 erro a cada 29 kb) |
| Indels corrigidos | 60 |
| **Contaminação bacteriana** | **10,17% das bases (1,36 Mb)** |
| Montagem após descontaminar | **166 contigs ≥1 kb**, 11,81 Mb, N50 323 kb |

| Completude | |
|---|---|
| BUSCO genoma | **C 98,9%** · D 0,1% · M 0,8% |
| BUSCO proteoma | **C 96,9%** · D 0,2% · M 2,5% |
| Genes preditos | 5.718 (média 480 aa) |
| Repetições mascaradas | 4,18% |

### Problema: contaminação bacteriana

**1,36 Mb de sequência bacteriana** (*Staphylococcus aureus* dominante,
*Paraburkholderia* secundário) precisa ser removida antes de submeter a bancos
públicos. O NCBI roda triagem na submissão e rejeita montagem contaminada.

> **Como ler esse número.** O relatório do Kraken2 indica *51% dos contigs* como
> *Staphylococcus*, mas em **pares de base** são 10,17%. O contaminante está
> fragmentado em muitos contigs pequenos, e a contagem de contigs superestima.
> A métrica relevante para filtragem é a de bases.

A levedura em si está íntegra: BUSCO 98,9%, identidade confirmada. É filtragem,
não genoma comprometido.

> **Atualização 02/12/2026 — a contagem de 419 contigs era enganosa.** Dos 419
> contigs ≥1 kb, **253 eram bacterianos**. A montagem de levedura de SF118 tem
> **166 contigs ≥1 kb**, 11,81 Mb, N50 323 kb — bem melhor do que foi
> reportado. Validação exata da filtragem: dos 2.302 genes BUSCO, distribuídos
> em 80 contigs, **nenhum** estava em contig removido.
>
> **Remontar sem as reads do contaminante não mudaria nada.** Nenhum contig
> ≥10 kb é contaminante em nenhuma das quatro amostras, e contigs ≥5 kb têm
> fração bacteriana de 0,0002 — não há quimera. Organismos divergentes formam
> componentes desconexos no grafo de de Bruijn: as reads nunca se encontraram.
> Filtrar read a read seria **pior**, porque classificação de 150 bp erra em
> região conservada e abriria buracos no genoma da levedura.
> Ver `provenance/descontaminacao/`.

### Posição taxonômica

D1/D2 com 100% a *Pichia* sp. NRRL Y-17803 (não descrita) e 95% a
*Wickerhamomyces bovis* / *Taiozyma bovis*. Consistente com Wickerhamomycetaceae.

**Atenção para a descrição formal:** a D1/D2 de SF118 é **idêntica** à de SF090
e 99,65% à de SF119 no banco do laboratório. Os três são o mesmo grupo não
descrito, e o marcador **não os distingue** — a separação exige outro marcador
ou genoma.

---

## SF072 — mistura; o organismo pretendido está presente a ~7%

### Métricas da montagem obtida

| | |
|---|---|
| Tamanho (≥1 kb) | 11.927.802 bp |
| Contigs ≥1 kb | 185 (**1.803** no total) |
| N50 / L50 | 342.766 bp / 12 |
| GC | 40,70% |
| QV de consenso | 45,19 |
| BUSCO vs `tremellomycetes_odb12` | **C 27,4%** · M 68,9% |
| BUSCO vs `saccharomycetes_odb12` | **C 99,1%** |
| Bactéria (por bases) | 1,36% (Enterobacteriaceae) |

A montagem **não é ruim** — N50 de 343 kb, tamanho compatível com o estimado
(razão 0,917). O BUSCO de 27,4% é artefato de linhagem incorreta: contra a
linhagem do clado certo dá 99,1%.

### Evidências do problema

**1. A D1/D2 Sanger de SF072 não corresponde ao organismo dominante.**

**2. O dominante é outro isolado do grupo não descrito — o genoma NÃO diz qual.**

> **CORRIGIDO EM 02/12/2026.** Esta seção afirmava que SF118 estava descartado
> como fonte, e que SF090 era por eliminação o candidato restante. **As duas
> afirmações caem.** O argumento usava as 4.895 diferenças do alinhamento
> genoma-inteiro, que é o **NM do minimap2 — distância de edição**, em que um
> indel de 100 bp conta 100. Decomposto, aquele número é:
>
> | componente | valor |
> |---|---|
> | **substituições** | **287 → 0,00255%** |
> | indels | 41 eventos, 2.513 bp, **21% em corridas de `n`** (gap de scaffold) |
> | alinhamentos curtos (<20 kb) | 342 kb a 0,2784% — repetição |
>
> O piso de erro das duas montagens (QV 44,56 e 45,19) é 0,00653%. **A
> divergência de substituição é 2,6× ABAIXO desse piso**, e 1.100 de 1.123
> janelas de 10 kb têm ZERO substituições. O genoma **não distingue** o
> dominante de SF072 de SF118.
>
> Detalhamento: `provenance/HIPOTESE_HIBRIDO_SF072.md`, seção 3.

O dominante pertence ao grupo não descrito que inclui **SF090, SF118 e SF119**,
e a análise de genoma não identifica qual — coerente com a D1/D2 de SF118 ser
idêntica à de SF090 e 99,65% à de SF119.

Resta divergência **localizada** por checar: o `NODE_19` de SF118 (221 kb)
alinha com NM de 1.101 (~0,50%), e duas janelas de 10 kb carregam 100
substituições cada. Pode ser parálogo mal alinhado, região hipervariável, ou
divergência real num trecho.

**Para a bancada:** não assumir que a contaminação veio de SF090.

**3. O basidiomiceto pretendido ESTÁ presente, como minoria.**
Região em `NODE_94`, cobertura **3,3×** contra ~43× do dominante (≈7% da
abundância), com **100,00% de identidade** ao barcode de SF072 do banco do
laboratório — 556 bases alinhadas, zero mismatches.

> Esta análise reportou inicialmente 87,25% para essa região. **Era erro de
> método:** a comparação era sem gaps, e há 2 indels; um desloca o frame e
> derruba a identidade aparente. Corrigido — o valor correto é 100,00%.

**4. O rDNA está fragmentado**, sem nenhuma LSU montável, apenas fragmentos de
18S em contigs de cobertura 1,7× a 3,3×. Assinatura de cultura com mais de um
organismo.

### Diagnóstico e prognóstico

**Mistura**, não substituição: o organismo pretendido coexiste com o dominante.
**Recuperável por re-estriamento** — a ~7% de abundância, aproximadamente 1 em
15 colônias seria a desejada, então vale rastrear 20–30 colônias por D1/D2.
Morfologia diferente (basidiomiceto costuma ser mais mucoide, às vezes
pigmentado) reduz muito esse número.

Como é candidato a espécie nova com D1/D2 em qualidade de publicação,
recuperá-lo é prioridade.

---

## SF109 — troca de tubo; o organismo pretendido está ausente

### Métricas da montagem obtida

| | |
|---|---|
| Tamanho (≥1 kb) | 14.015.140 bp |
| Contigs ≥1 kb | 143 (324 no total) |
| N50 / L50 | 238.704 bp / 20 |
| GC | 35,79% |
| QV de consenso | 44,92 |
| BUSCO vs `microbotryomycetes_odb12` | **C 11,1%** · M 88,0% |
| BUSCO vs `saccharomycetes_odb12` | **C 99,1%** |
| Bactéria (por bases) | 0,70% |

Montagem de boa qualidade — 99,1% de completude contra a linhagem correta.
**É um genoma excelente do organismo errado.**

### Evidências do problema

**1. A D1/D2 Sanger de SF109 não aparece em NENHUMA das quatro montagens**
(máximo 51,5%, nível de ruído). Nenhum vestígio de *Colacogloea*.

**2. O organismo é *Ogataea cecidiorum*** (Pichiaceae, levedura metilotrófica):
100% de identidade na D1/D2 a **17 isolados do banco do laboratório**, todos
*O. cecidiorum*, e 99–100% a espécies descritas no NCBI. **Espécie já descrita**
— não é novidade taxonômica.

**3. O rDNA presente é limpo e completo**: `NODE_105`, cobertura 2.385×,
SSU 1.795 nt + LSU 3.339 nt, ITS de 683 nt. É o organismo dominante, não
contaminante marginal.

**4. Contexto de bancada:** SF109 está cercado de *O. cecidiorum* na mesma
corrida (2025-10-22): SF105, SF107, SF108, SF110, SF114, SF115. **Suspeitos de
troca: SF107, SF108, SF110.**

### Diagnóstico e prognóstico

**Troca de tubo.** Vizinhos imediatos de placa sendo exatamente a espécie
encontrada é evidência mais forte que qualquer raciocínio por abundância.

Não há sinal do *Colacogloea* nos dados, então não há como estimar o que restou
na cultura. Re-estriar e barcodear é o caminho, com expectativa menor que em
SF072. Se nada aparecer, re-isolar da fonte ambiental.

**Nota de valor:** não existe **nenhum** genoma de *Colacogloea* publicado
(0 montagens no NCBI). Recuperar esse isolado renderia o primeiro genoma do
gênero.

**Ganho colateral:** o ITS de 683 nt extraído tem tamanho adequado e pode entrar
no banco do laboratório como a primeira ITS de *O. cecidiorum*, já que a D1/D2
bate 100% com 17 isolados conhecidos.

---

## Notas de interpretação

**BUSCO baixo com montagem boa aponta para linhagem ou organismo errado**, não
para montagem ruim. O teste decisivo é rodar contra a linhagem do clado oposto:
aqui, 11% e 27% viraram 99,1% nos dois casos.

**A métrica `E:` do BUSCO não mede frameshift em espécie inédita.** SF104 tem
E = 31,3% mas zero indels e QV 55,78 — a montagem praticamente não tem erro de
frameshift. O valor alto reflete a **distância evolutiva** às proteínas de
referência: o miniprot alinha proteína divergente e introduz stops aparentes.
Para erro de base, use QV e contagem de indels.

**A estimativa por k-meros subestima o tamanho real** (exclui a fração
repetitiva que o modelo não descreve). As razões montagem/estimado de 0,89–0,92
devem ser lidas nesse contexto, e não como 8–11% de genoma faltante.

**Sem RNA-seq**, UTRs e splicing alternativo não são recuperáveis e os limites de
íntron têm erro residual. A queda de ~2 pontos entre BUSCO de genoma e de
proteoma (99,3→97,5 e 98,9→96,9) é o custo medido dessa limitação.
