# SF072 é um híbrido? — análise da hipótese

**Data:** 01/12/2026
**Status:** duas versões da hipótese **rejeitadas** com dado em mão; uma terceira
**em aberto**, com teste escrito e pendente de execução.

---

## 0. Por que a pergunta não é trivial

"Híbrido" e "mistura" produzem a **mesma** aparência numa montagem: dois
conjuntos de sequência divergente no mesmo arquivo FASTA. Nenhuma métrica de
montagem — N50, tamanho, BUSCO de completude — separa os dois. O que separa é
**a razão de cobertura e a estrutura dos alelos nas reads**, porque num híbrido
os dois subgenomas estão no mesmo núcleo, em cópia igual, e numa mistura estão
em células diferentes, em abundâncias arbitrárias.

A hipótese tem três leituras distintas, com respostas diferentes. Tratá-las
como uma só é o que torna a pergunta confusa.

---

## 1. H1 — híbrido entre o basidiomiceto pretendido e o *Wickerhamomyces* dominante

**Rejeitada.** Quatro evidências independentes, cada uma suficiente.

### 1.1 A razão de cobertura é incompatível com híbrido

| | cobertura |
|---|---|
| organismo dominante | ~43× |
| região do basidiomiceto (`NODE_94`) | **3,3×** |

Razão ≈ **13:1**. Num híbrido os dois subgenomas ocupam o mesmo núcleo, em
cópia única cada, e a cobertura de sequenciamento é **igual** nos dois. Uma
razão de 13:1 só existe entre células distintas em abundâncias distintas.

Nem aneuploidia salva a hipótese: um híbrido que perdeu material perderia
**cromossomos inteiros**, que apareceriam a 0× ou a 1:1 — não um genoma
inteiro uniformemente a 7%, com seu próprio rDNA.

### 1.2 A fração de baixa cobertura contém DNA humano

Os 19 contigs grandes de cobertura baixa se repartem em **7 humanos**, 6 de
*Debaryomyces*, 2 bacterianos e apenas 2 basidiomicetos. DNA humano não é
parceiro de híbrido de levedura. A camada de baixa cobertura é **contaminação**,
e o basidiomiceto é um de seus componentes — não um subgenoma.

### 1.3 A distância filogenética está duas ordens de grandeza fora de escala

O organismo pretendido é cf. *Papiliotrema* (Tremellales, **Basidiomycota**); o
dominante é *Wickerhamomyces*-like (Phaffomycetales, **Ascomycota**). Os dois
filos divergiram há ~500–600 Ma.

Os híbridos fúngicos documentados ficam dentro do gênero ou entre gêneros irmãos
— *Saccharomyces* × *Saccharomyces* (~20 Ma de divergência, caso do
*S. pastorianus*), *Cryptococcus neoformans* × *C. deneoformans*. Não existe
híbrido inter-filo reportado em fungos, e não há mecanismo plausível.

### 1.4 O tamanho do genoma não comporta dois genomas

Estimativa por k-meros de SF072: **13,00 Mb**; montagem 11,93 Mb. Um híbrido
*Wickerhamomyces* (~13 Mb) + *Papiliotrema* (~20 Mb) daria ~33 Mb.

### 1.5 O rDNA está fragmentado, não duplicado

Não há LSU montável; apenas fragmentos de 18S em contigs de cobertura 1,7–3,3×.
Um híbrido teria **dois** arrays de rDNA íntegros, ambos em cobertura alta. O
observado é assinatura de cultura com vários organismos em baixa abundância.

---

## 2. H2 — o genoma dominante é ele próprio um alodiploide

Versão muito melhor da hipótese, e a que eu não havia testado. Ela explicaria
algo que ficou solto: SF118 montou em **419 contigs com N50 de 286 kb**, contra
**33 contigs e N50 de 1,33 Mb** no SF104. Heterozigosidade alta fragmenta
montagem exatamente assim.

**Rejeitada**, por três medidas independentes.

### 2.1 Duplicação do BUSCO é praticamente zero

| Amostra | BUSCO genoma | BUSCO proteoma |
|---|---|---|
| SF104 | C 99,3% · **D 0,1%** | C 97,5% · D 0,1% |
| SF118 | C 98,9% · **D 0,1%** | C 96,9% · D 0,2% |

SF118 é a mesma espécie que o dominante de SF072. Um alodiploide retém **duas
cópias divergentes** de quase todo ortólogo de cópia única, e a fração
`Duplicated` do BUSCO vai a 50–90% — é o marcador clássico do
*S. pastorianus*. D de 0,1% significa que essencialmente cada gene BUSCO
aparece **uma** vez.

### 2.2 O tamanho do genoma é de 1n, não 2n

| | SF104 | SF118 | SF072 |
|---|---|---|---|
| estimado por k-meros | 14,36 Mb | 13,69 Mb | 13,00 Mb |
| montado (≥1 kb) | 13,23 Mb | 12,15 Mb | 11,93 Mb |

A estimativa por k-meros conta k-meros **distintos**: dois subgenomas
divergentes contribuem cada um os seus, logo um alodiploide de duas leveduras
de ~13 Mb daria ~26 Mb. Os três ficam em ~13–14 Mb.

### 2.3 A heterozigosidade estimada é ~0,01%

SF104 0,0066% · SF118 0,0113% · SF072 0,0151% · SF109 0,0559%.

Alodiploide exige heterozigosidade de **ordens de grandeza** acima disso — os
subgenomas do *S. pastorianus* divergem ~10–20%.

> **Ressalva honesta sobre esse número.** Valores de 0,007–0,015% são baixos até
> para diploide homozigoto, e sugerem genoma **haploide** — caso em que o
> parâmetro de heterozigosidade do GenomeScope (rodado com `p=2`) absorve erro
> de sequenciamento e k-meros de contaminante, e não mede heterozigose nenhuma.
> Não sustento conclusão só nele. A direção, porém, é inequívoca, e as duas
> medidas anteriores não dependem dele.

### 2.4 O limite deste argumento

Nenhum dos três testes vê subgenomas que a montagem **colapsou**. Dois
subgenomas com menos de ~0,1% de divergência viram um contig só, não geram
duplicação no BUSCO nem inflam o tamanho.

Mas isso não salva H2: divergência abaixo de 0,1% não é híbrido interespecífico,
é cruzamento intraespecífico. **Essa é a H3.**

---

## 3. H3 — o dominante é F1 ou mosaico recombinante entre duas linhagens próximas

**Em aberto.** É a versão que sobrevive, e há motivo concreto para levá-la a
sério — não é só completude lógica.

### 3.1 Três sinais que apontam para lá

**a) SF072 tem a maior heterozigosidade estimada dos três ascomicetos:** 0,0151%
contra 0,0066% de SF104 — **2,3×**.

**b) A divergência SF072↔SF118 é 0,0416%** (4.895 diferenças em 11,76 Mb). Se
SF072 fosse F1 de duas linhagens que diferem por 0,0416%, a heterozigosidade
dele deveria ser ≈0,0416%. Observado: 0,0151% — um terço. Não bate, mas não é
zero.

**c) SF072 e SF118 têm ~10× mais correções de consenso que SF104:**

| | QV | correções pypolca |
|---|---|---|
| SF104 | **55,78** | 35 SNP / 0 indel |
| SF118 | 44,56 | 408 / 60 |
| SF072 | 45,19 | 311 / 80 |

QV de 45 contra 56 é diferença real. Em SF118 a contaminação bacteriana (10,17%
das bases) explica parte; em **SF072 a contaminação é de só 1,36%** e o QV
continua em 45,19. Heterozigose residual num diploide colapsado produz
exatamente esse padrão: cada sítio heterozigoto parece erro de consenso.

### 3.2 A explicação alternativa, mais parcimoniosa

Nada disso é específico de hibridação. A heterozigosidade maior de SF072 pode
ser simplesmente artefato dos contaminantes: SF072 tem bactéria, o
basidiomiceto, *Debaryomyces* e DNA humano contribuindo k-meros estranhos, e o
GenomeScope rodado com `p=2` joga isso no parâmetro de heterozigose. E o QV
mais baixo pode ser repetição, não heterozigose.

Por isso H3 precisa de teste direto, não de inferência a partir de métricas de
montagem.

### 3.3 O teste que decide

Mapear as reads de volta na **própria** montagem e olhar **onde fica o pico** do
histograma de frequência do alelo alternativo. Um único histograma separa as
três hipóteses:

| Pico da VAF | Interpretação |
|---|---|
| **0,5** | híbrido ou diploide heterozigoto — dois subgenomas no mesmo núcleo, cópia única cada |
| **~0,07** (a razão de abundância) | mistura de organismos |
| nenhum pico intermediário | haploide ou diploide homozigoto |

O que decide **não é a contagem** de variantes — mistura desbalanceada e genoma
limpo dão contagens parecidas — e sim a **posição** do pico.

Segundo teste, para a versão mais fina (introgressão em vez de F1): as 4.895
diferenças contra SF118 estão **uniformes ou em blocos**? Uniforme é divergência
de duas linhagens independentes; blocos de divergência zero alternando com
blocos de divergência alta é ancestralidade recombinante. Critério: índice de
dispersão das contagens por janela de 10 kb (Poisson = 1) mais excesso de
janelas vazias sobre o previsto.

**Escrito e pronto:** `scripts/hibridacao/run_teste_hibrido.sh`,
`espectro_alelico.py`, `blocos_divergencia.py`. Não rodado — o SSH do servidor
estava inacessível (host responde a ping, porta 22 dropando; provavelmente
bloqueio temporário por tentativas repetidas de conexão).

```bash
bash scripts/hibridacao/run_teste_hibrido.sh SF072 SF118
```

Vale rodar também em **SF118** (sem o segundo argumento): é um genoma válido da
entrega, e se a espécie for diploide heterozigota isso muda como a montagem deve
ser feita, anotada e descrita.

---

## 4. Resumo

| Hipótese | Veredito | Fundamento |
|---|---|---|
| **H1** basidiomiceto × *Wickerhamomyces* | **rejeitada** | cobertura 13:1; DNA humano na mesma fração; ~500 Ma de divergência; tamanho do genoma; rDNA fragmentado |
| **H2** dominante é alodiploide | **rejeitada** | BUSCO D = 0,1%; genoma de 1n; heterozigosidade ~0,01% |
| **H3** F1 ou mosaico entre linhagens próximas | **em aberto** | heterozigosidade 2,3× a de SF104 e QV 10× pior que SF104 com pouca contaminação — mas há explicação alternativa mais simples |

**O diagnóstico de mistura não muda** com o que se sabe hoje: a razão de
cobertura de 13:1 e a presença de DNA humano na mesma fração de baixa cobertura
são incompatíveis com qualquer leitura de hibridação, e ambas são observação
direta, não inferência.

A pergunta que fica em aberto é outra, e é boa: **o organismo dominante — que é
a mesma espécie não descrita de SF118, o genoma válido da entrega — é diploide
heterozigoto ou recombinante?** Isso não afeta o diagnóstico de SF072, mas
afetaria a descrição da espécie.
