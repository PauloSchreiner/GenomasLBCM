# Ferramentas e métodos — o que cada uma faz, como funciona, e como te engana

**Para:** entender o projeto, não repeti-lo. O roteiro de reprodução é o
`GUIA_PARA_REFAZER.md`; o vocabulário é o `GLOSSARIO.md`. Este aqui é o meio de
campo: **por que cada ferramenta existe e o que ela está realmente calculando.**

Organizado pela **pergunta** que cada etapa responde, não em ordem alfabética nem
na ordem em que rodamos.

---

# Parte I — As cinco ideias que atravessam tudo

Trinta ferramentas diferentes, mas quase todas são aplicações de cinco ideias. Se
você entender estas cinco, o resto vira detalhe de implementação.

## 1. k-mer: trocar sequência por contagem

Um **k-mer** é uma subsequência de comprimento fixo *k*. A sequência `ACGTAC` tem
quatro 3-mers: `ACG`, `CGT`, `GTA`, `TAC`.

**Por que isso é útil:** comparar duas sequências de 100 Mb é caro; comparar dois
*conjuntos* de k-mers é uma operação de tabela hash. Trocar "a sequência" por "o
multiconjunto dos seus k-mers" perde a ordem, mas ganha velocidade de um jeito que
viabiliza coisas impossíveis de outro modo.

**Onde aparece neste projeto, e o que muda:**

| Ferramenta | O que faz com k-mers |
|---|---|
| **SPAdes** | monta o genoma — o grafo de de Bruijn É um grafo de k-mers |
| **KMC + GenomeScope2** | conta k-mers nas reads para estimar tamanho do genoma e heterozigose **sem montar nada** |
| **Kraken2** | classifica taxonomicamente comparando k-mers contra um banco |
| diagnóstico de identidade | Jaccard de 31-mers entre amostras — foi assim que se viu que SF072 e SF118 eram o mesmo organismo |

**Como te engana:** o *k* escolhido mudа tudo. *k* pequeno gera k-mers que
aparecem em todo lugar (pouca especificidade); *k* grande gera k-mers únicos
demais (qualquer erro de sequenciamento cria um k-mer novo). Por isso o SPAdes
roda com vários *k* e combina, e o GenomeScope usa *k*=21 por convenção da
literatura.

## 2. Modelo oculto de Markov (HMM): procurar por perfil, não por sequência

Um BLAST procura "sequências parecidas com esta". Um **HMM de perfil** procura
"sequências que seguem este padrão" — onde o padrão diz, posição por posição,
quais resíduos são aceitáveis e com que probabilidade, e onde inserções e deleções
são toleradas.

**A diferença que importa:** uma família de proteínas pode ter 25% de identidade
entre membros e ainda assim ser inequivocamente a mesma família, porque as
posições *que importam* estão conservadas. BLAST perde isso; HMM não.

```
alinhamento de uma familia          ->  perfil (HMM)
   ...GHKLPTAVNC...                     pos 1: G muito provavel
   ...GHRLPSAVNC...                     pos 3: K ou R (ambos basicos)
   ...GHKMPTAIND...                     pos 4: L ou M (ambos hidrofobicos)
                                        pos 9: V quase obrigatorio
```

**Onde aparece:** é a tecnologia por trás de **quase toda anotação funcional**.

| Ferramenta | Banco de perfis |
|---|---|
| **BUSCO** | perfis dos genes de cópia única esperados no grupo |
| **barrnap** | modelos de covariância de rRNA (HMM + estrutura secundária) |
| **InterProScan** | Pfam, PANTHER, Gene3D, SMART… treze bancos |
| **dbCAN** | perfis de famílias de CAZymes |
| **Augustus** (dentro do funannotate) | modelo da estrutura de um gene: éxon, íntron, sítio de splice |
| **tRNAscan-SE** | modelos de covariância de tRNA |

**Como te engana:** `hmmpress`. Os arquivos `.hmm` precisam ser indexados antes do
uso — a distribuição do InterProScan vinha com 4.333 `.hmm` e só 2 indexados, e
sem rodar o `setup.py` ele falha ou roda absurdamente devagar. E um perfil só acha
o que está no banco: ausência de acerto é ausência de *perfil conhecido*, não
ausência de função.

### Modelo de covariância: HMM que também vê estrutura

Para RNA, sequência importa menos que **forma**. Um grampo de rRNA sobrevive a
substituições desde que elas sejam **compensatórias**: se um `G` pareado com `C`
vira `A`, o parceiro precisa virar `U` para o pareamento continuar.

Um HMM comum não vê isso, porque trata posições como independentes. Um **modelo de
covariância** modela os *pares* de posições. É o que o barrnap e o tRNAscan-SE
usam, e é a razão de eles acharem rRNA em genoma de organismo nunca sequenciado.

## 3. Alinhamento: três variantes, e escolher errado dá número errado

Alinhar é inserir lacunas em duas sequências para maximizar uma pontuação. O
algoritmo é programação dinâmica — preenche uma matriz de todas as combinações de
prefixos. O que muda entre as três variantes é **como as pontas são tratadas**:

| Variante | Algoritmo | Alinha | Use quando |
|---|---|---|---|
| **Global** | Needleman-Wunsch | ponta a ponta, as duas inteiras | as sequências são comparáveis em comprimento |
| **Local** | Smith-Waterman | o melhor trecho interno | procurar um domínio dentro de uma proteína grande |
| **Semi-global** | NW com `-endweight N` | uma inteira, dentro da outra | uma sequência **curta** dentro de uma **longa** |

**O erro que isso causou neste projeto, e vale estudar:** comparei uma referência
de ITS (~600 nt) contra o nosso contig (muito mais longo) com MAFFT, que é
**global**. Ele tentou alinhar o contig inteiro contra a referência curta,
fragmentou a referência, e devolveu **30,01%** de identidade. O valor real,
medido com `needle` semi-global, é **99,45%**.

Trinta por cento *parece* um número plausível para "organismo diferente". Foi
preciso desconfiar e refazer com a variante certa.

| Ferramenta | Variante | Para quê aqui |
|---|---|---|
| **BLAST** (`blastn`/`blastp`) | local, heurístico | achar candidatos rápido num banco |
| **EMBOSS `needle`** | global ou semi-global, exato | medir identidade de um par com rigor |
| **MAFFT** | global, múltiplo | alinhar muitas sequências comparáveis |
| **DIAMOND** (dentro do eggNOG) | local, ~1000× mais rápido que BLASTP | buscar em banco de proteína gigante |
| **minimap2** | local, para sequências longas | comparar duas montagens |

**Ponto de confusão comum:** BLAST é **heurístico** — ele não garante o melhor
alinhamento, ele procura "sementes" de acerto exato e estende. Por isso é rápido e
por isso pode perder homologia remota. `needle` é exato mas custa O(m×n), o que
só é viável par a par.

### Trimagem: ClipKIT

Depois de alinhar muitas sequências, algumas colunas são quase só lacuna — um
inserto que só um táxon tem. Essas colunas não informam topologia e atrapalham.

O modo `smart-gap` escolhe o limiar **a partir da distribuição do próprio
alinhamento**, em vez de um corte fixo. Importa porque um corte fixo seria
arbitrário entre marcadores de conservação muito diferente: 50% de lacuna é muito
para uma SSU e pouco para um ITS.

## 4. Máxima verossimilhança: a árvore como hipótese estatística

Isto é o coração da filogenômica, e vale entender de verdade.

**A pergunta:** dada uma matriz de sequências alinhadas, qual árvore (topologia +
comprimentos de ramo) torna os dados observados mais prováveis?

**Os ingredientes:**

1. Um **modelo de substituição** — a probabilidade de cada resíduo virar cada
   outro resíduo, por unidade de tempo evolutivo. Para proteína, uma matriz 20×20.
2. Uma **topologia** e **comprimentos de ramo**.
3. Daí se calcula, para cada coluna do alinhamento, a probabilidade de observar
   aquele padrão de resíduos. Multiplicando tudo (somando os logs) sai a
   **verossimilhança** daquela árvore.
4. Busca-se a árvore de maior verossimilhança.

**Por que a busca é difícil:** o número de topologias cresce fatorialmente. Com 24
táxons são ~10²⁸ árvores sem raiz. Não se enumera — faz-se busca heurística
(troca ramos de lugar, aceita se melhorar).

### Lendo um nome de modelo

`LG+F+G4` não é código arbitrário:

| Peça | O que significa |
|---|---|
| `LG` | a matriz de taxas de troca (Le & Gascuel, 2008), estimada de alinhamentos reais |
| `+F` | as frequências dos 20 aminoácidos vêm **dos seus dados**, não da matriz |
| `+G4` | a taxa de evolução varia entre sítios, aproximada em 4 categorias |
| `+C20`/`+C60` | mistura de 20 ou 60 **perfis de composição** por sítio |
| `+I` | uma fração dos sítios é invariável |

**A diferença entre `+G` e `+C` é conceitual, não de grau.** `+G` diz "sítios
evoluem em velocidades diferentes". `+C` diz "sítios diferentes preferem
aminoácidos diferentes" — um sítio no interior hidrofóbico de uma proteína quase
nunca vai aceitar um resíduo carregado, não importa a velocidade. Ignorar isso
causa **atração de ramo longo** em divergência profunda.

**PMSF** é o truque que torna `+C60` viável: em vez de carregar a mistura completa,
calcula as frequências por sítio a partir de uma árvore-guia e usa essa
aproximação. Mesmo assim, na nossa matriz de 1,38 M de colunas o IQ-TREE exigiu
**85 GB** — e a máquina tinha 91.

### Os três jeitos de medir confiança, e por que não são o mesmo

Esta é a confusão mais consequente do projeto inteiro.

**Bootstrap (UFBoot)** — reamostra as colunas do alinhamento milhares de vezes,
refaz a árvore em cada reamostra, e mede em que fração o ramo reaparece.
*Responde:* "os dados que usei bastam para estimar este ramo com precisão?"

**SH-aLRT** — teste estatístico que compara o ramo contra a hipótese de ele ter
comprimento zero. *Responde:* a mesma coisa, por outro caminho.

**gCF (fator de concordância de genes)** — volta às árvores de gene individuais e
conta quantas contêm aquele mesmo agrupamento. *Responde:* **"os genes concordam
entre si?"** — que é outra pergunta.

> **O que aconteceu aqui:** numa matriz de 1,38 milhão de colunas, reamostrar
> colunas quase não muda a resposta — o erro amostral vira desprezível e o
> bootstrap **satura em 100 mesmo sobre sinal conflitante**. Tivemos nós com
> **100/100 de bootstrap e gCF de 20,6%**: quatro em cada cinco genes enxergavam
> outra coisa. Relatar só o bootstrap teria sido relatar certeza inexistente.

**Teste AU** — muda a pergunta de "qual é a topologia?" para "**quais topologias
consigo rejeitar?**". Você fornece as topologias candidatas e ele devolve, para
cada uma, a probabilidade de ser a melhor. É o jeito honesto de publicar um nó que
não resolveu: em vez de uma bifurcação frágil, "estas três não se distinguem,
estas outras estão excluídas".

### Concatenação × coalescência: duas premissas opostas

**Concatenação** cola todos os genes numa matriz só e estima **uma** árvore.
Premissa implícita: todos os genes compartilham a mesma história. Poderoso, e
**soma o viés sistemático junto com o sinal** — com 1,38 M de sítios, uma
preferência errada mas consistente vira p-valor esmagador.

**Coalescência (ASTRAL)** estima uma árvore **por gene** e depois busca a árvore de
espécies mais compatível com aquele conjunto. Construída **sobre** o modelo de
*incomplete lineage sorting*, então trata a discordância como dado, não ruído.

**Por que rodar as duas:** elas têm premissas diferentes. Quando concordam, a
conclusão é muito mais sólida; quando discordam, a divergência aponta onde o sinal
é fraco. Em SF118 deram topologia idêntica (gCF 94,7% — quase não havia
discordância). Em SF104 divergiram, exatamente no nó de gCF baixo.

## 5. Ortologia: a função se herda, não se mede

Nenhuma destas ferramentas mede o que uma proteína **faz**. Todas inferem por
semelhança com algo já anotado. Há dois caminhos:

**Por domínio** (InterProScan, Pfam, dbCAN): "esta proteína tem o domínio X, e
proteínas com o domínio X fazem Y".

**Por ortologia** (eggNOG-mapper): "esta proteína pertence ao grupo de ortólogos
Z, cujos membros fazem Y". Não exige domínio reconhecível — basta ter parente
anotado. Por isso foi o que mais reduziu "hypothetical" aqui.

> **A consequência que precisa estar em qualquer texto:** função atribuída por
> ortologia **herda qualquer erro de anotação do parente**. Se alguém anotou errado
> um gene de *Saccharomyces* em 1998, esse erro se propaga por ortologia há 28
> anos. "Tem a enzima X" não é "degrada o substrato Y" — a ponte entre as duas é
> bancada.

---

# Parte II — Por etapa: a pergunta, as ferramentas, as armadilhas

## Etapa 1 — As reads prestam?

**Pergunta:** o sequenciamento deu certo? Há adaptador, qualidade ruim, contaminação?

| Ferramenta | O que faz |
|---|---|
| **fastp** | corta adaptador, apara extremidades de baixa qualidade, descarta read curta. Faz tudo numa passada só, por isso é rápido |
| **MultiQC** | junta os relatórios de várias amostras num HTML só |
| **hostile** | remove reads que mapeiam no genoma humano (contaminação de manipulação) |

**O que observar:** queda de qualidade no fim da read é normal em Illumina; queda
no *começo* não é. Duplicação alta sugere pouca complexidade de biblioteca.

## Etapa 2 — Que genoma esperar, antes de montar?

**Pergunta:** qual o tamanho do genoma, e ele é heterozigoto?

Para espécie inédita não existe baseline — sem isso, não dá para julgar se a
montagem ficou boa. **KMC** conta os k-mers das reads e o **GenomeScope2** ajusta
um modelo ao histograma de contagens.

**A ideia, que é elegante:** num genoma haploide sequenciado a 50×, cada k-mer
verdadeiro aparece ~50 vezes. O histograma tem um pico em 50. Num diploide
heterozigoto, k-mers de regiões heterozigóticas aparecem só ~25 vezes (vêm de um
haplótipo só) e os homozigóticos ~50 — **dois picos**. A razão entre as áreas dos
picos dá a heterozigose, e a área total dividida pela cobertura dá o tamanho.

Tudo isso **antes de montar qualquer coisa**.

## Etapa 3 — Montar

**SPAdes** constrói um **grafo de de Bruijn**: cada k-mer é uma aresta, e
sobreposições de k−1 são nós. Montar é achar caminhos nesse grafo.

```
reads:  ACGTAC, CGTACG, GTACGT
3-mers: ACG -> CGT -> GTA -> TAC -> ACG ...
caminho no grafo = contig
```

**Por que a montagem fragmenta:** repetições. Um elemento repetido mais longo que
*k* cria um nó com várias entradas e várias saídas, e o montador não sabe qual
entrada liga a qual saída. Ele para ali — e é por isso que montagem só com Illumina
sai em dezenas ou centenas de contigs, não em cromossomos.

`--isolate` é o modo para cultura pura com boa cobertura.

**Avaliação:**

| Ferramenta | Mede |
|---|---|
| **QUAST** | contigs, N50, tamanho, GC — **métricas de forma, não de conteúdo** |
| **BUSCO** | completude **biológica**: quantos genes esperados estão lá |
| **tidk** | repetições teloméricas, indicando contig que vai até a ponta do cromossomo |

> **N50 alto não significa montagem correta.** Dá para ter N50 excelente e uma
> quimera gigante. Por isso as duas medidas: QUAST diz se está fragmentada, BUSCO
> diz se está completa, e a fração **`D` (duplicados)** do BUSCO diz se há
> contaminação ou hibridação.

## Etapa 4 — De que organismo é isto, afinal?

**Esta é a etapa mais barata e a mais importante, e eu a fiz tarde demais.** Duas
das quatro amostras não eram o organismo barcodeado — e isso só apareceu depois de
montar e anotar.

**Kraken2** classifica cada sequência comparando seus k-mers contra um banco
taxonômico. Para cada k-mer, acha o táxon mais específico compatível, e combina
pela árvore taxonômica.

**Três armadilhas medidas aqui:**

1. **Fração de k-meros classificados, não de todos.** Em contig de organismo
   inédito, ~94% dos k-mers não casam com nada. Calcular "fração contaminante"
   sobre o total dá sempre quase zero — o primeiro filtro removeu **zero contigs** e
   quase passou por "não há contaminação".
2. **Excluir nós ancestrais** do denominador. `root`, `cellular organisms` e
   `Eukaryota` não informam nada; com `root` no denominador, um contig de
   *E. coli* com 618 de 856 k-mers em `root` escapou.
3. **Classificar contig, não read.** Filtrar reads antes de montar é pior:
   remove read que seria útil e não remove contig quimérico.

## Etapa 5 — Que espécie é, pelos marcadores clássicos

| Ferramenta | Papel |
|---|---|
| **E-utilities do NCBI** | baixar as sequências de **material-tipo** das espécies descritas |
| **barrnap** | achar as coordenadas de SSU, 5.8S e LSU no genoma |
| **BLAST** | achar o TEF1 por homologia (é codificante, não rRNA) |
| **EMBOSS `needle`** | medir identidade par a par com rigor |

**Por que material-tipo:** só a cepa que define oficialmente a espécie permite
dizer "é a espécie X". Qualquer outra sequência pode estar mal identificada — e o
GenBank está cheio disso.

**Armadilhas do GenBank, todas encontradas aqui:**

- Registro de rDNA cita **vários marcadores no título** ("18S parcial; ITS1 e 5.8S
  completos; 28S parcial"). Buscar por título traz esses como se fossem LSU — eram
  17 de 58, com identidade de 77-82% contra 97-99% das LSU de verdade.
- `"small subunit"` casa com **proteína** (subunidade pequena de um complexo). Um
  mRNA de proteína mitorribossomal entrou como se fosse SSU rRNA. Resolve com
  `NOT biomol_mrna[PROP]`.
- O mesmo organismo aparece sob **nomes de gênero diferentes** (*Taiozyma bovis* =
  *Wickerhamomyces bovis*). Ler a tabela como ranking conta a mesma espécie duas vezes.
- **GCA e GCF do mesmo par são a mesma montagem** em GenBank e RefSeq. Pôr as duas
  num painel cria duas pontas idênticas na árvore.

**O que os marcadores não conseguem:** a LSU não nomeia espécie de levedura — 22 e
35 espécies de *Ogataea* ficaram dentro de 98%. A SSU não discrimina nada: 195
espécies-tipo acima de 95% para SF104. É por isso que existe filogenômica.

## Etapa 6 — Onde a amostra cai na árvore da vida

Já coberto na Parte I.4. A mecânica:

```
genomas  ->  BUSCO       ->  ortologos de copia unica por taxon
         ->  MAFFT       ->  um alinhamento por gene
         ->  ClipKIT     ->  colunas pouco informativas removidas
         ->  concatenar   ->  supermatriz
         ->  IQ-TREE     ->  arvore concatenada + arvores de gene
         ->  ASTRAL      ->  arvore de coalescencia
         ->  --gcf/--scf ->  concordancia
```

**Por que BUSCO e não "todos os genes":** para comparar espécies gene a gene é
preciso saber **qual gene corresponde a qual**. BUSCO resolve isso de graça: são
genes definidos como presentes em cópia única no grupo inteiro, então o mesmo
identificador em dois genomas é ortólogo por construção.

**Outgroup:** uma árvore estimada não tem raiz — sabe-se quem é parente de quem,
não quem veio antes. A raiz vem de fora, incluindo um táxon sabidamente **fora** do
grupo. Usamos **dois**, porque um outgroup único e distante atrai artificialmente
o ramo mais divergente do grupo de interesse.

## Etapa 7 — Onde estão os genes

**funannotate** é um orquestrador, não um preditor. Por dentro:

| Componente | Papel |
|---|---|
| **tantan / RepeatMasker** | mascara repetições, para o preditor não chamar gene em transposon |
| **Augustus** | preditor *ab initio* — HMM da **estrutura** de um gene |
| **GeneMark-ES** | outro preditor, auto-treinável |
| **EVidenceModeler** | combina as predições num consenso |
| **tRNAscan-SE** | tRNAs, que preditor de proteína não acha |

**Como o Augustus funciona:** um HMM onde os estados são "região intergênica",
"primeiro éxon", "íntron", "sítio doador de splice"… Ele percorre o genoma e acha
o caminho de estados mais provável. Precisa ser **treinado** no organismo — padrões
de splice variam entre linhagens. Por isso se dá uma espécie-semente: é o ponto de
partida do treinamento, não o resultado.

**Sem RNA-seq, a predição é só *ab initio*** — não há evidência de onde os éxons
realmente estão. É a maior limitação deste projeto, e a razão de qualquer achado
pontual merecer curadoria manual antes de ir para o texto.

**Armadilha de código genético:** o clado CUG-Ser1 (onde SF104 está) traduz `CUG`
como **serina**, não leucina. O funannotate não tem opção de tabela de tradução —
trabalha sempre em tabela 1. Medido em SF104: 59,9% das proteínas diferem, mas só
**0,313% dos resíduos**. Busca de domínio tolera isso; o `.gbk` de submissão, não.

## Etapa 8 — O que os genes fazem

| Ferramenta | Método | O que acrescenta |
|---|---|---|
| **eggNOG-mapper** | ortologia, via DIAMOND | nome, COG, GO, EC — o maior ganho |
| **InterProScan** | 13 bancos de perfis HMM | acessos InterPro, GO |
| **dbCAN** | perfis de CAZymes | enzimas de carboidrato |
| **MEROPS** | homologia | proteases |
| **antiSMASH** | regras de agrupamento | **regiões**, não proteínas: conjuntos de genes vizinhos que juntos fazem um composto |

**antiSMASH é diferente dos outros:** não anota proteína isolada. Ele procura
**agrupamentos gênicos** — genes fisicamente vizinhos cuja combinação de domínios
caracteriza uma via de metabólito secundário (policetídeo, peptídeo não-ribossomal,
terpeno). A unidade de resposta é a vizinhança no cromossomo.

**O resultado medido:** "hypothetical protein" caiu de 76,7-82,6% para 42,5-44,4%.
E genes sustentados por **três vias independentes** passaram de ~90 para ~1.800.
Esse segundo número importa mais que o primeiro: anotação confirmada por fontes de
método diferente é muito mais confiável que anotação de fonte única.

---

# Parte III — A infraestrutura, que é metade do trabalho

## Snakemake: por que não um script com os comandos em ordem

Um script faz tudo de novo quando você muda uma coisa. O Snakemake trabalha por
**regras** que declaram entradas e saídas, monta um **grafo de dependências**, e
refaz só o que está desatualizado — comparando datas de arquivo.

```python
rule exemplo:
    input:  "a.fasta"
    output: "b.fasta"
    shell:  "ferramenta {input} > {output}"
```

Ele descobre sozinho que para fazer `b.fasta` precisa de `a.fasta`, e quem produz
`a.fasta`.

**O que isso dá de verdade:** retomar de onde parou depois de uma falha,
paralelizar o que é independente, e — o que mais importa aqui — **a pipeline vira
o registro do que foi feito**. O arquivo de regras é simultaneamente o código e a
documentação do método.

**As armadilhas que me custaram horas:**

1. **Etapa dada por pronta poda as entradas que faltam.** Se a saída de uma etapa
   já existe e é mais nova que as entradas *existentes*, o Snakemake a considera
   pronta e **nunca pede as entradas ausentes**. Me pegou duas vezes: ao
   acrescentar 2 táxons, os BUSCOs novos não foram pedidos; ao ligar o GO, ele foi
   silenciosamente ignorado. A defesa é o alvo agregado pedir explicitamente as
   saídas intermediárias que importam.
2. **`--rerun-triggers mtime`** restringe a decisão só a data de arquivo,
   ignorando mudança de código e parâmetro. Evita refazer tudo a cada edição, mas
   é parte da armadilha acima.
3. **`--keep-going`** faz uma etapa que falha não derrubar as independentes. Sem
   ele, o antiSMASH quebrou e o InterProScan das outras amostras nunca começou.

## Containers: por que "funciona na minha máquina" não basta

Um **container** empacota a ferramenta com todas as suas dependências. Usamos
**Apptainer** com imagens do **BioContainers**, fixadas por tag:

```yaml
iqtree: "docker://quay.io/biocontainers/iqtree:3.1.4--h8471819_0"
```

A tag fixa é o ponto. `iqtree:latest` significa que a análise de hoje e a de
dezembro que vem podem rodar versões diferentes, e você não saberá.

**As armadilhas, todas encontradas aqui:**

1. **O bloco `shell:` roda DENTRO do container.** Os containers do blast, emboss e
   iqtree **não têm Python** — uma regra que chama script precisa ser **sem**
   `container:`.
2. **O sistema de arquivos do container é somente-leitura.** Ferramenta que escreve
   dentro do próprio pacote quebra. O antiSMASH treina classificadores SVM na
   inicialização e grava os pickles ali; o Augustus escreve a configuração ao
   treinar espécie nova. Solução: extrair a pasta da imagem para um local gravável
   e montá-la por cima.
3. **`--writable-tmpfs` tem tamanho fixo pequeno.** Parecia resolver o item 2, e
   estourou com `No space left on device`.
4. **`APPTAINER_UNSQUASH`** é obrigatório para ferramenta em Java (o BUSCO trava
   lendo o JDK via squashfuse) e precisa ficar **desligado** quando há muitas
   chamadas pequenas, senão cada uma re-extrai a imagem inteira.

## Versão de banco: o detalhe que quebra reprodutibilidade em silêncio

Container fixado não basta — os **bancos** também têm versão, e nem sempre casam:

| | |
|---|---|
| eggNOG-mapper **2.1.15** espera banco **5.0.2** | conferi antes de rodar |
| InterProScan **5.78-109.0** — o biocontainers só tem **5.59-91.0** | rodou do host, com o Java de lá |
| antiSMASH: o banco tinha `mite` (v8) mas `pfam 35.0` (v7) | sinais conflitantes |
| dbCAN **14.0**, PFAM **39.0**, MEROPS **12.0** | registrados nos logs |

**Por isso os logs valem mais que qualquer resumo:** eles registram a versão de
cada banco no momento da execução.

---

# Parte IV — Como decidir sozinho

O que eu faria, na ordem, diante de uma ferramenta nova:

**1. Qual é a pergunta, exatamente?** Metade dos erros deste projeto foi usar uma
ferramenta certa para uma pergunta ligeiramente diferente. `iqtree --polytomy`
*parece* um teste de politomia; ele só colapsa ramos de comprimento quase zero. Eu
prometi o teste errado antes de ler o `--help`.

**2. Leia o `--help` inteiro antes de rodar.** Faltou `--goterms` no InterProScan e
o GO simplesmente não saiu — sem erro, só uma coluna de traços.

**3. Qual é o número que eu espero?** Tenha a expectativa **antes** de ver o
resultado. Quase todo erro aqui foi pego assim, e os que não foram pegos passaram
por falta disso. "O filtro removeu zero contigs" só vira suspeita se você esperava
que removesse alguns.

**4. Onde está o controle?** O teste de código genético não discriminava nada —
zero em todas as amostras, **inclusive no controle positivo**. Foi o controle que
pegou. Sem ele, o resultado teria passado por conclusão.

**5. Mude uma coisa de cada vez.** Trocar o modelo *e* o conjunto de genes ao mesmo
tempo torna qualquer mudança ambígua entre as duas causas. Na injeção de GO eu caí
nisso: corrigi um parâmetro **que já estava certo** porque o sintoma não mudou, sem
saber que outro bug produzia o mesmo sintoma.

**6. Quando o sintoma não fizer sentido, leia o código-fonte.** Afirmei três vezes
que o funannotate "não emite GO" antes de abrir o fonte. Para as fontes
automáticas era verdade; para injeção manual era falso, e a resposta estava em
cinco minutos de `grep`. Eu adiei porque "limitação da ferramenta" explicava o
sintoma confortavelmente.

**7. Verifique processo, não log.** Dei por abortado um InterProScan que rodava, e
por terminada uma corrida que estava no meio. Ordem: `pgrep`, `mtime` do arquivo,
arquivo de status, e **só então** conteúdo.

---

## Onde continuar

| | |
|---|---|
| `docs/GLOSSARIO.md` | os termos, do básico ao específico |
| `docs/TRILHA_DO_PROJETO.md` | a história, fase por fase, com os comandos |
| `docs/GUIA_PARA_REFAZER.md` | os exercícios e a ordem de refazer |
| `kit_estudo/logs/` | **94 logs** com os comandos e versões reais |
| `workflow/rules/*.smk` | as regras, com o porquê de cada parâmetro em comentário |

Os comentários nas regras e nos scripts não são decorativos: quase todos registram
um erro que custou tempo. Ler `workflow/rules/annotation.smk` de cabo a rabo é,
provavelmente, a forma mais densa de entender o que este projeto aprendeu.
