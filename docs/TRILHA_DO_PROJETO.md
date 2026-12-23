# Trilha do projeto — o que foi feito, por quê, e como refazer

**Escrito em:** 08/12/2026 · **Para:** retomar o trabalho e entendê-lo, não só
reproduzi-lo.

Este é o documento de entrada. Os outros oito são cada um sobre um assunto; este
conta a história **em ordem** e diz, em cada passo, qual comando reproduz o
resultado e qual erro foi cometido ali.

---

## Como usar este documento

Três formas de ler, dependendo do que você precisa:

| Se você quer… | Leia |
|---|---|
| **não entender um termo** | **`docs/GLOSSARIO.md`** — deixe aberto ao lado |
| entender a história toda | este documento, de cabo a rabo |
| saber onde o projeto está agora | `docs/ESTADO_DO_PROJETO.md` |
| conferir um número específico | a seção correspondente aqui, que aponta o arquivo de dado |
| aprender rodando | a seção **"O que vale você rodar"**, no fim |

> **Comece pelo glossário.** Ele é organizado do básico ao específico (não em
> ordem alfabética), e a última seção diz **quais partes dele cada documento
> exige**. Vários termos só ficaram claros para mim depois de usá-los errado, e o
> glossário registra esses erros junto da definição.

### Os outros documentos, e em que ordem fazem sentido

Dezoito documentos é muito. Esta é a ordem que faz a história se montar sozinha.
Leia **0 e 1 primeiro**; o resto pode ser consultado fora de ordem.

**Antes de tudo**

0. **`docs/GLOSSARIO.md`** — os termos. Deixe aberto ao lado de todos os outros.
0b. **`docs/FERRAMENTAS_E_METODOS.md`** — se a intenção é **entender** o que foi
    feito. Explica cada ferramenta e método: a pergunta que responde, como
    funciona por dentro, e como engana. É o material mais denso do repositório.
0c. **`docs/GUIA_PARA_REFAZER.md`** — se a intenção é **refazer**, e não só ler.
    Tem oito exercícios que rodam no laptop, cada um com o número que eu obtive
    para você conferir, e a ordem de refazer tudo quando houver servidor.

**O problema central (leia nesta ordem)**

1. **`provenance/DIAGNOSTICO_IDENTIDADE_AMOSTRAS.md`** — duas das quatro amostras
   não são o organismo pretendido. Tudo o que vem depois é consequência disto.
2. **`entregas/RESUMO_POR_GENOMA.md`** — as métricas das quatro, com problemas e
   evidências. É o que se mostra para alguém de fora.

**Se você quer o panorama rápido dos resultados**

3. **`provenance/filogenomica/RELATORIO_LAB_FILOGENOMICA.html`** — os **três**
   genomas num documento só, com as árvores. Abrir no navegador. *Comece por aqui
   se o tempo for curto.*

**A identificação, amostra por amostra**

4. **`provenance/ANALISE_OGATAEA_R0003.md`** — o tubo trocado, por cinco
   marcadores. Mostra por que a LSU e a SSU **não** nomeiam espécie.
5. **`provenance/filogenomica/RELATORIO_FILOGENOMICA_OGATAEA.html`** — o mesmo
   organismo em escala genômica, detalhado.
6. **`provenance/identificacao_SF104_SF118/MARCADORES_SSU_TEF1.md`** — os
   marcadores das outras duas, e a ressalva do TEF1 a 99,04%.
7. **`provenance/filogenomica/SF118_TAIOZYMA.md`** — SF118 resolvida (gCF 94,7%).
   Leia **antes** dos documentos de SF104: é o caso fácil, e serve de contraste.

**SF104 — o caso difícil, em ordem cronológica de raciocínio**

8. **`provenance/filogenomica/SF104_POSICAO_24TAXONS.md`** — a árvore, o nó que
   não resolveu, e a **correção do "ramo longo"**.
9. **`provenance/filogenomica/TESTE_AU_SF104.md`** — como se publica um nó
   irresolvido: dizendo o que foi **excluído**.
10. **`provenance/filogenomica/IDENTIDADE_PROTEOMAS.md`** — por que a pergunta de
    gênero não tem resposta empírica neste grupo.
11. **`provenance/filogenomica/MODELO_E_SUBCONJUNTO.md`** — a checagem final, e
    por que um **braço de controle** era indispensável.

**Como se testa uma hipótese (vale pelo método, não pelo resultado)**

12. **`provenance/codigo_genetico/TESTE_CODIGO_GENETICO.md`** — curto, e o melhor
    exemplo de por que teste sem controle não é teste.
13. **`provenance/HIPOTESE_HIBRIDO_SF072.md`** — híbrido ou mistura. Contém a
    correção mais consequente do projeto.
14. **`provenance/RECUPERACAO_BASIDIOMICETO_SF072.md`** — por que o organismo
    pretendido de SF072 não é recuperável.
15. **`provenance/diagnostico_rdna/COMO_SE_LE_O_rDNA.html`** — como eu *enxergo*
    uma afirmação sobre o rDNA. Inclui uma inferência minha que foi **refutada**.

**Reprodutibilidade e planos**

16. **`provenance/RELATORIO_REPRODUTIBILIDADE.md`** e
    **`provenance/medicoes/MEDICOES.md`** — o que é recomputável, e como.
17. **`docs/PROJETO_HIPOTESES_E_BANCADA.md`** — hipóteses testáveis e custos de
    bancada. É o documento para conversar com o orientador.
18. **`docs/PLANO_SECRETOMA.md`** e **`docs/PLANO_OGATAEA.md`** — planejados, o
    primeiro não executado.

---

## O projeto em uma página

**Premissa:** quatro leveduras selvagens de espécies presumivelmente inéditas,
sequenciadas em Illumina paired-end. Sem genoma de referência (montagem *de
novo*), sem RNA-seq.

**O que as quatro eram, segundo a D1/D2 de bancada:**

| | Organismo pretendido |
|---|---|
| SF104 | Metschnikowiaceae / Saccharomycetales |
| SF118 | *Wickerhamomyces* / Phaffomycetales |
| SF072 | cf. *Papiliotrema* / Tremellales — **basidiomiceto** |
| SF109 | cf. *Colacogloea* / Kriegeriales — **basidiomiceto** |

**O que elas são, de fato:**

| | Veredito | Estado |
|---|---|---|
| **SF104** | o pretendido ✓ | genoma completo e anotado |
| **SF118** | o pretendido ✓ | genoma completo e anotado |
| SF072 | **mistura** — dominante do grupo SF090/SF118/SF119, pretendido a ~1% | montagem válida do dominante; o pretendido é irrecuperável |
| SF109 | **troca de tubo** — é ***Ogataea* sp. R0003**, ascomiceto | genoma completo, anotado, com filogenômica e mitogenoma |

**Os dois basidiomicetos do projeto estão ausentes dos dados.** Essa é a
descoberta central, e ela foi feita por uma verificação que quase não existiu.

---

## A cronologia

### Fase 0 — A pipeline antes (mai–out/2026)

Montagem com SPAdes, QC com fastp/QUAST/BUSCO, containers BioContainers via
Apptainer. Funcionava, com genomas de teste.

### Fase 1 — Retomada e correções de base (30/11, manhã)

O que se encontrou ao retomar, e corrigiu:

| Problema | Consequência se não corrigido |
|---|---|
| BUSCO 5 recusa linhagens odb12 | linhagem desatualizada em toda a avaliação |
| BUSCO 5 descomprime `refseq_db.faa.gz` no lugar | quebra o BUSCO 6 em execuções futuras |
| data da linhagem fixa no código | download falha quando o mirror atualiza |
| **parsing do pypolca com caixa errada** | reportava **"0 SNP, 0 indel"** quando o valor real era 35 |
| java travando sob Apptainer | BUSCO congela indefinidamente, sem erro |

A do pypolca merece destaque: o código procurava `"Substitution errors found"` e
o arquivo diz `"Substitution Errors Found"`. **Falhava em silêncio, reportando
zero.** Erro de caixa alta em string literal, com consequência de dado.

O java travando era pior de diagnosticar: o BUSCO 6 chama `stats.sh` do BBMap na
inicialização, e o java **congela** lendo o JDK de um SIF montado por squashfuse —
FUSE single-threaded não aguenta as leituras concorrentes dele. Fica em
`request_wait_answer` com 0% de CPU e nunca volta. A solução é
`APPTAINER_UNSQUASH=1`.

> **Erro meu aqui:** afirmei que `--skip_bbtools` resolveria. **Não resolve** — a
> checagem de versão roda antes da flag ter efeito. E culpei uma mensagem de
> `fusermount3` que era só sintoma da limpeza por timeout.

**Reproduzir:** `snakemake assemble --cores 6 --use-apptainer` (horas)

---

### Fase 2 — A verificação que destruiu a premissa (30/11, 18:11 → 22:20)

Escrevi uma regra que confere a montagem contra a D1/D2 obtida por Sanger. É
barata e parecia burocrática. **Foi o que descobriu tudo.**

```bash
snakemake -s workflow/snakefile results/qc_reports/identidade/SF072_identidade.txt \
  --configfile config.yaml --cores 2
```
*(minutos — vale você rodar)*

**A cadeia de evidências**, em ordem:

1. A D1/D2 de SF072 e SF109 **não** corresponde às montagens
2. BUSCO contra a linhagem do clado oposto: **11% e 27% viram 99,1%** — eram
   ascomicetos, não basidiomicetos
3. Jaccard de 31-meros: SF072 ≈ SF118 em **80,9%** (equivale a ANI >99%)
4. minimap2: 4.895 diferenças contra SF118
5. Kraken + BLAST de barcode: SF109 é ***Ogataea***

**Lição de método:** BUSCO baixo com montagem boa **não** é montagem ruim — é
linhagem ou organismo errado. Testar contra o clado oposto custa minutos.

---

### Fase 3 — O erro que o laboratório pegou (01/12, 12:05)

A região minoritária de SF072 media **87,25%** contra o barcode do laboratório.
Eu reportei isso como "não bate".

**Estava errado.** A comparação era **posição a posição, sem gaps**. Há 2 indels,
e um único indel desloca o frame e derruba a identidade aparente. Com alinhamento
global: **100,00%** — 556 bases alinhadas, zero mismatches.

Ou seja: **o organismo pretendido de SF072 está na cultura**, e eu quase o
declarei ausente.

> **A lição mais importante do projeto:** comparação de sequência **exige gaps**.
> `scripts/verify_sample_identity.py` usa Needleman-Wunsch desde então.

**Reproduzir:** `python3 scripts/verify_sample_identity.py --help` *(segundos)*

---

### Fase 4 — Anotação estrutural de SF104 e SF118 (30/11 23:01 → 01/12 02:07)

Quatro falhas de ambiente **em sequência**, cada uma após horas de trabalho:

1. `KeyError: AUGUSTUS_CONFIG_PATH` — o container não define, e seu config é
   somente-leitura
2. `UnboundLocalError: AUGUSTUS_BASE` — o funannotate só atribui essa variável se
   `basename(AUGUSTUS_CONFIG_PATH) == "config"`. **Meu diretório chamava
   `augustus_config`**, e estourou depois de ~1,5 h
3. `$EVM_HOME not found` — descoberto por glob em `/usr/local/opt`
4. O banco BUSCO **interno** do funannotate é separado das linhagens odb12 do QC;
   `setup -i all` instala só `dikarya`

E um download que falhava em silêncio: `download_eggnog_data.py` do
eggnog-mapper 2.1.9 tem o host `eggnogdb.embl.de` fixo no código, **e esse host
não resolve**. Criava arquivos de **0 byte saindo com exit 0**.

**Resultado:** SF104 5.353 genes / BUSCO proteoma 97,5%; SF118 5.718 / 96,9%.

**O código genético importou aqui:** SF104 é Metschnikowiaceae, do clado
**CUG-Ser1**, onde CUG = serina (tabela 12). Anotar com a tabela padrão
traduziria **3.204 das 5.353 proteínas** erradas — erro sistemático em todo o
proteoma, invisível em qualquer métrica.

---

### Fase 5 — Identificar o *Ogataea* por marcadores (01/12, 16:43 → 17:56)

Nove commits, e a maioria é correção. Vale ver por quê.

**A pergunta:** o tubo trocado é de qual espécie? A D1/D2 batia 99,64% com o
material-tipo de *O. cecidiorum* — mas o gênero é um complexo críptico.

**O que se construiu:** painel de material-tipo das **58 espécies descritas** do
gênero, em cinco marcadores (LSU, ITS, SSU, TEF1, SSU mitocondrial).

```bash
python3 scripts/fetch_type_markers.py --genero Ogataea --out <dir>
python3 scripts/markers/normalize_panel.py --painel <dir> --out <dir_norm>
bash scripts/markers/run_identificacao.sh SF109 R0003 <mitogenoma>
```
*(o fetch e a normalização são minutos — valem você rodar)*

**O resultado, e por que as linhas se contradizem:**

| Marcador | Mais próxima | %id | espécies ≥98% |
|---|---|---|---|
| LSU (D1/D2) | *O. cecidiorum* | 99,67% | **22** |
| SSU | *O. salicorniae* | 99,83% | **35** |
| SSU mitocondrial | *O. salicorniae* | 97,70% | 0 |
| TEF1 | *O. degrootiae* | 93,16% | 0 |
| ITS | *O. arabinofermentans* | 92,62% | 0 |

**LSU e SSU não discriminam neste gênero** — 22 e 35 espécies indistinguíveis. E
a D1/D2, que é um pedaço da LSU, foi exatamente o marcador que nomeou os
isolados do laboratório. Os marcadores variáveis decidem, e nenhum chega a 98%.

**Cinco armadilhas do GenBank**, todas encontradas aqui:

1. **Sinonímia anamorfo/teleomorfo** — `Ogataea X` e `[Candida] X` têm taxids
   separados e são o mesmo organismo. Sem fundir, a espécie entra duas vezes e a
   árvore ganha ramo falso de divergência zero.
2. **Registro de rDNA cita vários marcadores no título** — o mesmo acesso entrava
   nos painéis de ITS, SSU **e** LSU. Eram **17 das 58** entradas de LSU e 15 das
   53 de SSU, com identidade de 77–82% contra 97–99,7% das verdadeiras.
3. **"Small subunit" no título também casa PROTEÍNA** — um componente
   mitorribossomal codificado no núcleo entrou como rRNA mitocondrial.
4. **Alinhador global fragmenta referência curta dentro de query longa** — o
   MAFFT dava **30,01%** onde o valor real é 99,45%. Usar semi-global (`needle`).
5. **Cobertura de referência precisa ser relativa ao máximo possível** — uma
   referência de 1.323 nt não pode ser coberta mais de 52% por um ITS de 683 nt.

> **Erro meu de interpretação:** afirmei "primeiro genoma de *O. cecidiorum*".
> Você apontou o complexo críptico, e estava certo: o ITS contra o material-tipo
> dá **90,26%**, logo **não é *cecidiorum***. Depois afirmei que isso
> "reclassificaria os 17 isolados" — também errado, e você corrigiu: os isolados
> são independentes, e D1/D2 idêntica significa "indistinguível", não
> "conspecífico".

---

### Fase 6 — "Será que SF072 é híbrido?" (01/12 21:17 → 02/12 00:51)

Sua pergunta, e ela rendeu mais do que a resposta.

**"Híbrido" tem três leituras**, com respostas diferentes:

| Hipótese | Veredito | Fundamento |
|---|---|---|
| basidiomiceto × *Wickerhamomyces* | rejeitada | cobertura **13:1**; DNA **humano** na mesma fração; ~500 Ma entre os filos |
| o dominante é alodiploide | rejeitada | BUSCO `Duplicated` = **0,1%** (alodiploide vai a 50–90%); genoma de 1n |
| F1 ou mosaico entre linhagens próximas | **rejeitada pelo teste** | heterozigose medida de **0,0081%**, 20–200× abaixo; e agrupada em repetição colapsada |

```bash
bash scripts/hibridacao/run_teste_hibrido.sh SF072 SF118
```
*(horas — mapeia todas as reads)*

**O teste:** mapear as reads de volta na própria montagem e ver **onde fica o
pico** do histograma de frequência alélica. Pico em 0,5 = híbrido; pico na razão
de abundância = mistura; sem pico = haploide.

> **Três erros meus neste ciclo**, e o primeiro invalidou a primeira rodada:
> teto de profundidade fixo em 200× quando a cobertura real é **210×** — os "43×"
> dos nomes de contig são cobertura de **k-mero do SPAdes sobre o conjunto
> downsampled**, não cobertura de base. Descartou metade das variantes e deixou
> só a fração de baixa cobertura. Também contei indel por base (o NM é distância
> de edição) e escrevi um veredito que não olhava onde estava o pico.

**E o achado colateral, que vale mais que a resposta:** as "4.895 diferenças"
que descartavam SF118 como fonte do dominante de SF072 se decompõem em apenas
**287 substituições (0,00255%)** mais indels — **21% das bases de indel são
corridas de `n`, isto é gap de scaffold**. O piso de erro das duas montagens é
0,00653%. **A divergência real está 2,6× abaixo do piso**, e 1.100 de 1.123
janelas têm zero substituições.

**Consequência:** o descarte de SF118 não se sustenta, e com ele cai "SF090 é o
candidato restante". Para a bancada: **não assumir que a contaminação de SF072
veio de SF090.**

---

### Fase 7 — Descontaminação (02/12, 00:16 → 00:20 e 08/12, 19:03)

Sua pergunta: *não deveríamos remontar sem os fragmentos bacterianos?*

**Resposta medida: não, e filtrar as reads antes seria pior.** Organismos
divergentes formam componentes **desconexos** no grafo de de Bruijn — as reads
nunca se encontram. O teste decisivo é se existe contig **grande** contaminado,
isto é quimérico:

**Nenhum contig ≥10 kb é contaminante em nenhuma das quatro amostras.** Contigs
≥5 kb têm fração bacteriana de 0,0002. Zero quimeras. Logo remontar não mudaria
um contig de levedura — e filtrar read a read erraria em região conservada
(rRNA, proteína ribossomal) e abriria buracos no genoma.

```bash
python3 scripts/descontaminacao/classifica_contigs.py --kraken-output <x> \
    --ktaxonomy data/dbs/kraken2/ktaxonomy.tsv --amostra <S> --out-tsv ... 
python3 scripts/descontaminacao/filtra_contigs.py --fasta <x> --manter <y> --out <z>
```
*(minutos — valem você rodar)*

**Três erros meus, em sequência:**

1. **O primeiro filtro removeu ZERO contigs** nas quatro amostras, e eu quase li
   isso como "não há contaminação". O limiar media a fração sobre **todos** os
   k-meros, e num contig bacteriano de 500 nt 94% deles saem como `0:` — um
   contig bacteriano **puro** aparecia com "6% de bactéria".
2. Suspeitei que dois contigs de cobertura alta classificados como vírus fossem
   retrotransposon mal classificado. **Errado** — são **adenovírus humano 5**,
   contaminante de reagente, presente em três das quatro amostras.
3. **`root` contava como classificação** e diluía a fração do clado real. Um
   contig de *E. coli* de 8,8 kb escapou porque 618 dos seus 856 k-meros
   resolviam em `root`.

**Validação exata**, melhor que re-rodar BUSCO: cruzar o `full_table.tsv` do
BUSCO com a lista de contigs removidos. **Zero genes BUSCO perdidos** em SF104,
SF118 e SF109.

**E o que isso corrigiu na entrega:** dos 419 contigs ≥1 kb de SF118, **253 eram
bacterianos**. A montagem de levedura tem **166 contigs**, não 419.

---

### Fase 8 — Filogenômica (07/12 19:38 → 08/12 14:24)

**O que ela acrescenta** aos cinco marcadores: centenas de genes em vez de cinco,
e a pergunta que os marcadores não alcançam — a amostra está em *Ogataea* sensu
stricto ou num dos gêneros não descritos que a literatura reconhece no gênero?

Para responder isso, o painel precisava de **_O. minuta_, a espécie-tipo**, que
não estava no painel do ANI.

```bash
GENOMASLBCM_SAMPLES=samples_diagnostico.tsv ./run_detached.sh \
  -s workflow/snakefile phylogenomics --configfile config.yaml config.server.yaml \
  --cores 6 --use-apptainer --rerun-triggers mtime
```
*(~6 h)*

**Resultado:** 17 táxons, **2.295 genes**, 1.324.917 colunas. R0003 é
grupo-irmão de (*methanolica*, (*salicorniae*, *trehalophila*)) com **100/100**
— o mesmo que os cinco marcadores deram, por caminho independente. E cai no
clado que **não** contém a espécie-tipo.

**A nuance que o bootstrap escondia:** o fator de concordância de genes (gCF)
mostra que **97,6%** das árvores individuais recuperam o clado com R0003 — o
ramo mais concordante da árvore — mas só **51,9%** recuperam o clado das três
**excluindo** R0003. Logo o robusto é a **pertinência** ao clado; a posição exata
dentro dele é menos firme que o 100/100 sugere.

> **Lição geral:** bootstrap de 100/100 numa supermatriz de 1,3 milhão de colunas
> diz que **a matriz** sustenta o ramo — **não** que os genes concordem. A gCF
> aqui vai de 34,5% a 97,6%, mediana 71,9%.

> **Dois erros meus:** `-p` com 2.295 partições consumiu ~6 h de CPU e foi morto
> pelo **OOM killer** em 24 GB, na última etapa, depois de concluir a busca de ML.
> A mesma matriz sem particionar rodou em minutos com topologia idêntica. E ao
> corrigir isso, pus `python3` dentro do bloco de uma regra com `container:` —
> que roda **dentro** do container, e a imagem do IQ-TREE não tem Python. É a
> mesma armadilha já documentada para `blast` e `emboss`, reintroduzida.

> **E o pior:** às 06:00 li o fim do log do IQ-TREE, vi "Creating bootstrap
> support values" e **reportei progresso** — o log estava estático desde a falha
> às 02:12, e o arquivo de status dizia `FALHA`. **Checar nesta ordem:** `pgrep`
> do processo, `mtime` do log, `.ultima_run_status` (apagá-lo antes de relançar),
> e só então o conteúdo.

---

### Fase 9 — Anotação do R0003, código genético e via de metanol (08/12, 19:03 → 20:46)

**Resultado:** 5.426 genes, BUSCO de proteoma **96,6%**, zero stops internos.

**O código genético foi testado, não assumido.** A escolha era taxonômica, e o
peso é alto. O teste: espécies do clado CUG-Ser1 têm um seril-tRNA de anticódon
CAG, quimérico.

```bash
tRNAscan-SE -E -o <s>.iso.txt -s <s>.isospecific.txt --thread 2 <montagem>
```
*(minutos — vale você rodar, e é o melhor exercício do projeto)*

| Amostra | Clado | Leu | Ser | Veredito |
|---|---|---|---|---|
| SF104 | Metschnikowiaceae — **controle positivo** | 77,1 | **86,9** | tabela 12 ✓ |
| SF109 | *Ogataea*, Pichiaceae | **74,9** | 61,0 | tabela 1 ✓ |
| SF118 | Phaffomycetales | **60,2** | 33,4 | tabela 1 ✓ |

> **O controle positivo pegou meu erro.** A primeira versão do teste buscava
> `Type == Ser && Codon == CAG` e dava **zero em todas as amostras, inclusive na
> que sabidamente é CUG-Ser1** — porque a coluna `Type` é derivada do anticódon
> **pelo código padrão**, e CAG sempre mapeia para Leu. Sem SF104 no painel,
> "ausente em SF109" teria passado por confirmação. **Teste sem controle não é
> teste.**

**E a via do metanol confirmou a predição da filogenômica.** O relatório havia
previsto que a anotação poderia testar metilotrofia *in silico*. Testado, com
SF104 e SF118 como **controles negativos**:

**AOX (álcool oxidase), a enzima-assinatura: presente só em R0003** — três
parálogos (94,7%, 85,7%, 83,9%), o melhor íntegro. Os outros seis genes da via
aparecem nas três, porque têm função geral — **sem os controles negativos, "gene
presente" não significaria nada.**

---

### Fase 10 — Anotação funcional básica (08/12, 23:21 → em curso)

`funannotate annotate`: Pfam, CAZy, MEROPS, SwissProt, produto, e os arquivos de
submissão.

```bash
snakemake -s workflow/snakefile anotacao_funcional \
  --configfile config.yaml config.server.yaml --cores 6 --use-apptainer
```

**SF109 pronto:** Pfam em 4.597 genes (82,5%), 177 proteases, 123 CAZymes. As
colunas de EggNog, InterPro, COG, GO, Secretado e Membrana ficam **vazias** —
são exatamente as que exigem as ferramentas pesadas, o que dá a medida do ganho
delas.

**SF104 e SF118 estão refazendo a anotação completa**, não só o passo novo. O
motivo é medido: a anotação antiga de SF118 tinha **299 genes (5,1%) em contig
contaminante** — bacterianos e de metazoário, chamados como levedura, num arquivo
destinado à submissão.

> **Duas armadilhas do funannotate:** ele **não tem opção de código genético** e
> trabalha sempre em tabela 1 — para SF104 o `.gbk`/`.tbl` de submissão sai com a
> tradução errada (a regra grava um `LEIA-ME_TRADUCAO.txt` avisando). E ele
> **ignora o `-o`**, derivando a pasta de saída da localização do GFF, enquanto
> imprime "completed successfully" — a regra falha depois, escondendo a causa.

---

### Fase 11 — Identidade de SF104 e SF118 por marcadores (16/12)

Mesmo procedimento da Fase 5, agora para as outras duas amostras. A triagem
baixou painéis de material-tipo do clado de cada uma (CUG-Ser1 para SF104,
Phaffomycetales para SF118).

**Resultado:** nenhuma das duas é espécie descrita. ITS de no máximo **93,33%**
(SF104) e **93,98%** (SF118) contra tipo, e **zero** espécies acima de 95%.

**O que faltou, e eu só percebi depois:** `SSU.painel.fa` e `TEF1.painel.fa`
estavam com **zero bytes** nos dois painéis — a triagem só tinha baixado ITS e
LSU. As amostras tinham 2 dos 5 marcadores que o R0003 tem. Fechei a lacuna.

**O que o TEF1 acrescentou:** para SF104, o melhor acerto é *Metahyphopichia
silvanorum* (94,00%) — um gênero que **não estava** no painel filogenômico que
eu já tinha montado. Isso obrigou a refazer (Fase 13).

**A ressalva de SF118:** TEF1 a **99,04%** contra *Taiozyma bovis* cai em cima do
critério de conspecificidade (0–0,5% congênere, >1% distinto). Fica registrado
com as três razões que resolvem o conflito, porque o TEF1 sozinho não fecha.

→ `provenance/identificacao_SF104_SF118/MARCADORES_SSU_TEF1.md`

---

### Fase 12 — Filogenômica das outras duas (16/12 17:00 → 17/12 01:13)

Dois painéis novos: Phaffomycetales (16 táxons) para SF118, Debaryomycetaceae
(22 táxons) para SF104. Desta vez conferi **md5 do conteúdo** de todas as
montagens antes de rodar — zero duplicatas. É a armadilha GCA/GCF, que no painel
de *Ogataea* teria posto duas pontas idênticas na árvore.

**SF118 fechou limpo:** grupo-irmão de *Taiozyma bovis*, **100/100**, e o gCF do
nó é de **94,7%** — 94,7% das 2.306 árvores de gene recuperam o par. ASTRAL
topologicamente idêntica. Espécie nova de *Taiozyma*, **não** é gênero novo.

**SF104 não fechou.** Concatenada e ASTRAL **discordaram** exatamente na posição
dela, e o gCF dos nós ao redor ficou em 23,9% e 29,2% — com bootstrap de 100/100
em todos. Era uma politomia branda de fato.

→ `provenance/filogenomica/SF118_TAIOZYMA.md`, `SF104_POSICAO.md`

---

### Fase 13 — 24 táxons, e a hipótese que caiu (17/12 10:42 → 16:47)

Acrescentei *Metahyphopichia silvanorum* e *Isabelozyma gotoi* (1º e 2º acertos
de TEF1 de SF104). **Registrei a previsão antes de rodar:** se o gCF subisse
acima de ~60%, o táxon faltante explicava a instabilidade.

**Não subiu — caiu**, de 29,2% para **20,6%**. Hipótese refutada: o nó é duro por
natureza, e mais referências não resolvem.

**O que ficou estabelecido, mesmo assim:**

- *Isabelozyma* é monofilético com **gCF 97,4%** (três espécies), e SF104 está
  **fora** desse clado — negativa muito mais forte que a de 22 táxons.
- *Metahyphopichia*, o 1º acerto de TEF1, **não** é o grupo-irmão: fica com
  *Danielozyma*. **Um gene não é uma árvore** — mas a única forma de saber era
  pondo ele no páreo.

**Duas armadilhas de ferramenta nesta fase:**

1. Tentei evitar recalcular os 22 BUSCOs marcando o portão de validação como
   `ancient()`. **Medi que isso faz o BUSCO que falta não ser construído** — o
   dry-run dava a corrida por completa. Revertido, com a medição no comentário.
2. O meu aviso de conclusão testava a **existência** de `.ultima_run_status`, mas
   o `run_detached.sh` cria o arquivo no início com `EM CURSO`. Disparou cedo.
   Corrigido para testar o **conteúdo**.

→ `provenance/filogenomica/SF104_POSICAO_24TAXONS.md`

---

### Fase 14 — Quatro testes para fechar SF104 (18/12)

Como a árvore sozinha não resolvia, ataquei a pergunta por quatro ângulos.

**(a) Teste de politomia.** Eu havia prometido `iqtree3 --polytomy`, mas essa
flag **não é teste** — ela só colapsa ramos de comprimento quase zero, e os
nossos medem 0,031–0,043. O teste de verdade vive no ASTRAL-III, e o ASTER 1.3
instalado não tem nenhuma opção de suporte. Escrevi o teste sobre as contagens
que o `--gcf` já grava. **Politomia rejeitada em todos os ramos** — mas com duas
ressalvas que construí dentro do script: com 2.300 genes "sinal não-nulo" é piso
baixíssimo (até o ramo de gCF 10,85% rejeita), e o teste ignora o **gDFP de 65%**,
isto é, decide uma disputa entre o terço dos genes que chega a opinar.

**(b) Identidade de proteomas.** Calibrada **por dentro** do painel, não por
limiar da literatura. **A régua não separa:** congêneres descem a 72,55%
(*Hyphopichia*) e gêneros diferentes sobem a 72,70% (*Debaryomyces* ×
*Schwanniomyces*). Em Debaryomycetaceae, gênero **não** é delimitado por
identidade.

> **Esta análise expôs um erro meu.** Eu vinha dizendo que o ramo de SF104 era
> "8,5× o de *Isabelozyma heimii*" e usando isso como argumento para gênero novo.
> Comparei um ramo que parte de nó profundo com um raminho terminal — trechos de
> profundidades diferentes. Pela distância **raiz-até-ponta**, SF104 mede 0,7781,
> o **menor** da vizinhança. É a linhagem que menos mudou, não a mais divergente.
> Caiu o argumento, e caiu também a preocupação com atração de ramo longo.

**(c) Teste AU.** Em vez de "qual é a posição?", **"quais consigo rejeitar?"**.
Sete topologias, geradas por poda-e-reenxerto (não à mão — e o gerador detectou
que uma das hipóteses *era* a própria topologia de ML, que sem o guarda entraria
duas vezes). **As seis alternativas foram rejeitadas**, incluindo *dentro de
Isabelozyma* (p = 7,4e-33) e *fora de todos* (p = 2,0e-47).

**(d) Modelo heterogêneo entre sítios (PMSF).** Na matriz cheia o IQ-TREE exigiu
**85 GB** numa máquina de 91 GB — encerrei por PID aos 68,8 GB de RSS, antes do
OOM killer. Refiz sobre os 600 genes de maior treeness (19% das colunas), **com
um braço de controle** rodando o modelo antigo no mesmo subconjunto, para separar
efeito do modelo de efeito dos genes.

O controle se provou: na linha *fora de todos* do teste AU, `top600+LG` devolveu
**p = 0,0501** — quase aceitando a hipótese. Era **perda de poder** (265 mil
sítios contra 1,38 M), e o modelo melhor **restaurou** a rejeição (1,1e-73). Sem
o controle eu teria atribuído o 0,0501 ao modelo e concluído o oposto.

**O clado (SF104, *Isabelozyma*) está nos quatro braços, sempre 100/100.** E o
C20 **mudou** dois clados — os de gCF mais baixo do painel — o que mostra que o
teste tinha poder de mudar algo e não mudou este.

→ `TESTE_AU_SF104.md`, `IDENTIDADE_PROTEOMAS.md`, `MODELO_E_SUBCONJUNTO.md`

**Conclusão da filogenômica:** SF104 é espécie nova, grupo-irmão de
*Isabelozyma*. Se isso vira **gênero novo** ou ***Isabelozyma* ampliado** é
decisão de **convenção taxonômica**, não de dados — e a seção (b) mostra por quê.

---

## Os erros, reunidos

Aqui está o maior valor pedagógico do projeto. Nenhum deles produziu mensagem de
erro clara; todos produziram resultado de **aparência normal**.

| Erro | Como apareceu | Como se detecta |
|---|---|---|
| comparação sem gaps | 87,25% onde o real é 100,00% | sempre alinhar com gaps |
| parsing com caixa errada | "0 SNP" onde o real era 35 | conferir contra o arquivo-fonte |
| filtro que removia zero | pareceu "não há contaminação" | ter expectativa quantitativa antes |
| teste de tRNA sem discriminação | zero em todas, inclusive no controle | **controle positivo** |
| via metabólica sem escala | "gene presente" | **controle negativo** |
| ler log estático como vivo | reportei progresso de job morto | `pgrep`, `mtime`, status, só então conteúdo |
| `root` no denominador | contig de *E. coli* escapou | excluir ancestrais comuns |
| cobertura de k-mero ≠ de base | teto de 200× sobre cobertura de 210× | medir, não inferir do nome do contig |
| NM como divergência | 0,0416% onde o real é 0,00255% | decompor em substituição e indel |
| bootstrap como concordância | 100/100 com gCF de 34% | calcular gCF |
| coordenadas de montagens diferentes | sobreposição de 0% que parecia achado | os nomes `NODE_n` colidem |
| Python dentro de container | `command not found` | regra sem `container:` |
| comparar ramos de profundidades diferentes | "8,5× mais divergente" onde é o menos | usar distância raiz-até-ponta |
| `ancient()` em portão de validação | dry-run dava corrida por completa | pedir a saída ausente como alvo explícito |
| aviso disparando cedo | status existia desde o início, com `EM CURSO` | testar **conteúdo**, não existência |
| flag que não é o teste prometido | `--polytomy` só colapsa ramo ~zero | ler o `--help` antes de prometer |
| `-mem` ignorado pelo IQ-TREE | "automatically increased to 85044 MB" | vigiar RSS e encerrar por PID |
| trocar duas coisas de uma vez | p=0,0501 pareceu efeito do modelo | **braço de controle** |

**O padrão:** quase todos foram pegos por **ter uma expectativa quantitativa
antes** de olhar o resultado, ou por **ter um controle**. Nenhum foi pego lendo
código com atenção.

---

## O que vale você rodar

Minutos, e é onde está o raciocínio:

| Passo | Comando | Por que vale |
|---|---|---|
| verificação de identidade | `snakemake results/qc_reports/identidade/SF104_identidade.txt` | foi o que achou o problema do projeto |
| extração de barcodes | `snakemake barcodes` | ITS e D1/D2 são a moeda da taxonomia de levedura |
| painel de material-tipo | `scripts/fetch_type_markers.py` | ensina a estrutura do GenBank, e as armadilhas da Fase 5 |
| identidade contra o painel | `scripts/markers/identity_vs_panel.py` | a diferença entre global e semi-global fica visível |
| teste do código genético | `tRNAscan-SE -E -s ...` | melhor exercício: um teste, um controle, um erro pego |
| descontaminação por contig | `scripts/descontaminacao/*.py` | o Kraken2 e o que "classificado" significa |
| ler um `short_summary` do BUSCO | — | saber o que C/S/D/F/M e `E:` querem dizer |

Horas, mecânico, pouco aprendizado por hora: os 17 BUSCOs da filogenômica,
`funannotate predict`, os IQ-TREE, o mapeamento de reads do teste de híbrido.

**Como rodar com segurança na máquina compartilhada:** sempre pelo
`run_detached.sh`, que aplica `nice 19` e teto de cgroup. Nunca `snakemake`
direto — um bash novo relê o perfil e derruba o PATH onde o apptainer vive, e o
sintoma (`apptainer: command not found`) parece erro de ferramenta.

---

## Limitações deste registro

**Fechado em 09/12/2026.** As nove medições que antes só existiam como número
em documento passaram a ter comando:

```bash
bash scripts/proveniencia/registrar.sh
```

Dispara três coisas que respondem perguntas diferentes:

| Pergunta | Script | Saída |
|---|---|---|
| com que **versão** de que ferramenta | `make_provenance_report.py` | `provenance/RELATORIO_REPRODUTIBILIDADE.md` |
| com que **comando** | `proveniencia/coleta_comandos.py` | `provenance/COMANDOS.md` |
| de que **cálculo** veio cada número | `medicoes/recalcula_medicoes.py` | `provenance/medicoes/MEDICOES.md` |

São três scripts e não um porque os dois primeiros apenas **leem** estado
(segundos, sem dependência) e o terceiro **computa** sobre os dados (precisa
das saídas da pipeline). Modos de falha distintos. Mas um comando os dispara, e
há um ganho em rodarem juntos: as invocações do script de medições são
capturadas pelo coletor de comandos.

Rodar **na máquina onde a pipeline rodou** — `results/` e `.snakemake/` vivem
lá e nenhum dos dois é versionado. Depois commitar `provenance/`, que é o que
tira o registro da máquina.

### Por que o coletor de comandos combina três fontes

Nenhuma basta sozinha:

1. **Linha que a ferramenta auto-reporta** — exata, mas só SPAdes e IQ-TREE
   fazem. funannotate e BUSCO não.
2. **Blocos de job do log do Snakemake** — trazem regra, curingas, entradas e
   saídas de *todo* job, mas **não o comando resolvido**: o Snakemake só o
   imprime com `-p`, que não foi usado nas corridas antigas.
3. **O molde `shell:` da regra versionada** — com as substituições da fonte 2,
   reconstrói a invocação.

**Correção de futuro, e é uma flag:** o `run_detached.sh` passa a chamar
`snakemake -p`, que imprime o comando resolvido de cada job no log da corrida.
O script resolve para trás; a flag resolve para frente.

Outras lacunas conhecidas:

- **ASTRAL sem suporte local** — o ASTER 1.3 do container não tem a opção, e
  passá-la dá segfault. Substituído pelo gCF do IQ-TREE.
- **Secretoma** planejado e não executado (`docs/PLANO_SECRETOMA.md`).
- **Anotação funcional pesada** (eggNOG, InterProScan, antiSMASH, dbCAN) não
  feita; o dbCAN nem foi baixado.
- **Primers diagnósticos** aprovados em princípio e não executados — e é o
  gargalo real: **sem designação de cepa, nada do R0003 é publicável.**
