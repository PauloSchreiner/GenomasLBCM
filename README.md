# GenomasLBCM

Pipeline Snakemake para montagem *de novo*, caracterização e posicionamento
filogenético de genomas de leveduras selvagens a partir de dados Illumina
paired-end. Construída no Laboratório de Biologia Computacional e Molecular
(LBCM) da UFRGS.

Desenhada para o caso de **espécie inédita**: sem genoma de referência, sem
RNA-seq, e sem valores esperados de tamanho de genoma ou heterozigose para
comparar. Isso guia várias decisões documentadas abaixo.

---

## Requisitos

- `snakemake` >= 9 e `pandas` (ambiente conda; só isso roda no host)
- `apptainer` (ou `singularity`) — todas as ferramentas vêm em containers
  BioContainers, nada mais precisa ser instalado
- `wget`, `curl`, `tar`

Todas as execuções usam `--use-apptainer`.

---

## Espaço em disco

O setup baixa bancos grandes. Tamanhos já descompactados (medidos nesta
máquina, exceto onde indicado):

| Item | Tamanho | Quando é necessário |
|---|---|---|
| Kraken2 (`k2_pluspf_08gb`) | **7,6 GB** | sempre (triagem de contaminação) |
| Cache de containers (SIF) | **~14 GB** | sempre; descartável, refaz sob demanda |
| BUSCO `saccharomycetes_odb12` | 694 MB | por lineage usada |
| BUSCO `microbotryomycetes_odb12` | 1,0 GB | idem |
| BUSCO `tremellomycetes_odb12` | ~1,2 GB¹ | idem |
| Índice humano do `hostile` | vários GB¹ | **só** se alguma amostra usar `decontaminate_human: yes` |

¹ Não medido aqui: a lineage `tremellomycetes_odb12` ainda não foi baixada
(o valor é extrapolado da `odb10`, que ocupa 1,2 GB), e o índice humano do
`hostile` nunca foi buscado neste projeto — nenhuma amostra pede depleção
de hospedeiro.

As lineages BUSCO são baixadas **sob demanda**, conforme o que estiver em
`samples.tsv` — não todas de uma vez.

### Orçamento de disco para a anotação

Medido na origem (download comprimido), para quando a Fase 3 entrar:

| Item | Tamanho | Observação |
|---|---|---|
| Bancos próprios do funannotate | **1,0 GB** | pfam 658 MB, dbCAN 130 MB, uniprot 94 MB, interpro 45 MB, go 37 MB, mibig 32 MB, demais < 10 MB |
| InterProScan (pacote com dados) | **7,0 GB** | opcional; o mais pesado da lista |
| eggNOG-mapper (bancos) | não medido | o host não respondeu à consulta; a documentação indica dezenas de GB |
| antiSMASH (bancos) | não medido | idem |
| BUSCO odb12, por lineage | 0,18–0,25 GB | expande ~3× ao descomprimir (0,22 GB → 694 MB medidos) |

> **Armadilha do InterProScan:** no mesmo diretório de download há um
> `lookup_service` de **633 GB** — é o cache de correspondências
> pré-calculadas, totalmente opcional. Baixar "tudo" enche o disco. Use o
> serviço de lookup online ou desative-o.

**Orçamento total do projeto**: partindo de ~58 GB em uso (4 amostras,
montagem em andamento), com margem larga para os itens não medidos, o teto
estimado é da ordem de **200 GB**, incluindo filogenômica. Não é uma medida
— é um limite superior conservador para dimensionar o disco.

```bash
./setup.sh
```

Baixa o Kraken2, pré-puxa os containers e prepara o índice do `hostile`.
As lineages BUSCO ficam a cargo da própria pipeline.

---

## Uso

```bash
snakemake -s workflow/snakefile <alvo> --cores all --use-apptainer
```

| Alvo | O que faz |
|---|---|
| `qc_only` | só o fastp — inspecionar a qualidade antes de gastar CPU |
| `assemble` | QC + montagem + caracterização + relatórios |
| `annotate` | anotação (**placeholder** — ver Limitações) |
| `phylogenomics` | árvores por clado a partir de ortólogos BUSCO |
| `barcodes` | extrai ITS e D1/D2 das montagens |
| `all` | montagem + anotação |
| `smoke` | teste rápido num dataset minúsculo |

### Workstation vs servidor

O `config.yaml` de base é dimensionado para a workstation local (7,8 GB de RAM).
Em máquina maior, **some** o override de recursos — o Snakemake faz merge
profundo, então o arquivo de override só precisa conter o que muda:

```bash
snakemake -s workflow/snakefile assemble \
  --configfile config.yaml config.server.yaml \
  --cores 2 --use-apptainer
```

[`config.server.yaml`](config.server.yaml) eleva o limite de RAM do SPAdes e do
KMC e **desliga o `--memory-mapping` do Kraken2** — essa opção existe para
máquina sem RAM suficiente e custa muito desempenho quando há RAM sobrando.

Em execução longa, rode destacado para não depender da sessão SSH:

```bash
setsid nohup snakemake -s workflow/snakefile assemble --configfile config.yaml config.server.yaml --cores 2 --use-apptainer > run_logs/run.log 2>&1 < /dev/null &
```

> **Pré-baixe os containers antes da primeira run** (`./setup.sh`). Baixar
> imagem durante a execução já causou falha de job aqui: o Snakemake registrou
> o `Pulling` e o passo rodou fora do container, falhando com
> `command not found` (exit 127).

Teste de fumaça (não precisa dos dados reais):

```bash
GENOMASLBCM_SAMPLES=samples_test.tsv snakemake -s workflow/snakefile smoke --cores 4 --use-apptainer
```

A variável `GENOMASLBCM_SAMPLES` troca o manifesto de amostras. O histórico de
runs arquiva o TSV realmente usado, não o `samples.tsv` fixo.

---

## `samples.tsv`

Uma linha por amostra. Linhas começando com `#` são ignoradas.

| Coluna | Valores | Observação |
|---|---|---|
| `sample` | texto | casa com `data/raw/<sample>_{1,2}.fq.gz` **ou** `.fastq.gz` |
| `decontaminate_human` | `yes`/`no` | `yes` exige o índice do `hostile` (~5 GB) |
| `downsample_to` | `none` ou nº de reads | normaliza profundidade |
| `spades_mode` | `--isolate`/`--careful` | mutuamente exclusivos no SPAdes |
| `spades_k` | `auto` ou lista (ex. `21,33,55`) | |
| `cov_cutoff` | `auto` ou número | |
| `filter_len` | pb | descarta contigs curtos |
| `reference_genome` | `none` ou caminho | `none` desliga o RagTag |
| `busco_lineage` | ex. `saccharomycetes_odb12` | clado mais específico disponível |

### Extensão dos arquivos brutos

Entregas de sequenciamento usam `.fq.gz` ou `.fastq.gz` conforme o fornecedor.
A leitura de `data/raw/` **aceita as duas** e as saídas internas ficam numa
convenção canônica (`.fastq.gz`), então nenhum passo seguinte precisa saber
como o arquivo original se chamava. Se as duas extensões existirem para a mesma
amostra, a pipeline falha explicitamente em vez de escolher uma.

> Não troque a extensão nas regras à mão. O `hostile`, em particular,
> **normaliza a saída para `.fastq.gz`** independente da entrada — editar esse
> caminho para `.fq.gz` faz o passo seguinte não achar o arquivo.

### Escolha da lineage BUSCO

Use o clado **mais específico** em que você confia. O ganho é grande: para um
isolado de Kriegeriales, `basidiomycota_odb10` tem 1764 genes contra 3077 em
`microbotryomycetes_odb12`.

A data de release é resolvida automaticamente a partir do manifest do ezlab —
não há data fixa no código, então lineages novas funcionam sem alteração.

> **odb12 exige BUSCO >= 6.** O BUSCO 5 recusa odb12 explicitamente. Além
> disso, o BUSCO 5 descomprime `refseq_db.faa.gz` *dentro* do diretório da
> lineage, o que **quebra** o BUSCO 6 — uma lineage já usada pelo 5.x precisa
> ser rebaixada.
>
> Scores odb12 **não são comparáveis** com valores odb10 publicados: conjuntos
> de genes diferentes, e o BUSCO 6 troca o preditor (miniprot em vez de
> Augustus/metaEuk).

---

## Etapas

### Montagem (`workflow/rules/assembly.smk`)

```
fastp → [hostile] → [seqtk downsample] → SPAdes → filtro de contigs
      → pypolca → [RagTag] → unify → KMC+GenomeScope2 / Kraken2 / QUAST / BUSCO
      → relatório por amostra → MultiQC → histórico + dashboard HTML
```

Etapas entre `[ ]` são condicionais, decididas por amostra no `samples.tsv`.

**Caracterização por k-meros (KMC + GenomeScope2).** Roda em paralelo à
montagem, sobre as reads limpas **completas** — subamostrar desloca os picos de
cobertura e invalida o ajuste. Entrega tamanho haploide, heterozigose, fração
repetitiva e ploidia. Sem isso não existe baseline para julgar a montagem de
uma espécie inédita.

O relatório traz `Assembly / Est. Size` (montagem ÷ tamanho haploide estimado):
~1,0 é o esperado; <1 indica montagem incompleta; bem acima de 1 sugere
haplótipos duplicados ou contaminação.

> **Convergir não garante resultado válido.** Com cobertura baixa o GenomeScope
> ajusta o pico de *erro* como se fosse o pico real e devolve um tamanho
> absurdo sem falhar. Por isso o relatório traz `Model Confidence`, que marca
> `LOW_CONFIDENCE` quando o ajuste está abaixo de 90% ou a taxa de erro acima
> de 2%. **Não leia as estimativas sem olhar esse campo.**

**Métrica `E:` do BUSCO** (só no BUSCO >= 6). Fração dos BUSCOs completos com
códon de parada interno.

> **Não leia `E%` como medida de frameshift em espécie inédita.** Media-se no
> SF104: `E = 31,3%`, mas o pypolca encontrou **0 indels** e QV de consenso
> **55,78** (~1 erro a cada 380 kb) — ou seja, a montagem praticamente não tem
> erro causador de frameshift. O `E%` alto reflete a **distância evolutiva**
> entre o genoma e as proteínas de referência do odb12: o miniprot alinha
> proteína divergente contra o genoma e introduz stops aparentes.
>
> Para julgar erro de base, use o **QV do pypolca** e a contagem de indels, que
> são medidas diretas. O `E%` só é interpretável como frameshift quando o
> organismo está bem representado no conjunto de referência.

**Kraken2** roda sobre a montagem. Para espécie inédita o organismo não está na
base: os *top hits* são o parente mais próximo e `unclassified` alto **não** é
contaminação, é novidade. Vale como triagem, não como identificação.

### Filogenômica (`workflow/rules/phylogenomics.smk`)

```
validação do layout → BUSCO por táxon → extração de ortólogos single-copy
  → MAFFT → ClipKIT → ┬→ IQ-TREE (supermatriz particionada)
                      └→ IQ-TREE -S (árvores por gene) → ASTRAL
```

Um **clado** = uma análise independente, com sua lineage BUSCO, seu conjunto de
referências e seu outgroup. Configurado em `config.yaml` sob `clades`.

Layout em `data/phylogenomics/<clado>/genomes/`:

| Prefixo | Papel |
|---|---|
| `SAMPLE_<nome>.fa.gz` | montagem gerada por esta pipeline |
| `REF_<táxon>.fa.gz` | referência pública (ingroup) |
| `OUTGROUP_<táxon>.fa.gz` | referência para enraizar (>= 1 obrigatório) |

O prefixo faz parte do rótulo nas árvores: abrindo o `.treefile` dá para ver na
hora quais pontas são suas amostras.

**Por que um BUSCO próprio**, e não o do módulo de montagem: a filogenômica
exige que *todos* os táxons sejam avaliados contra a **mesma** lineage, senão os
conjuntos de ortólogos não se cruzam. O módulo de montagem usa lineage por
amostra — correto para medir qualidade, inútil para uma matriz conjunta.

**Nível de proteína apenas.** O BUSCO 6 usa miniprot e não exporta mais `.fna`
nas sequências single-copy, só `.faa` + `.gff`. Para divergência profunda
proteína é preferível; para separar espécies próximas a resolução é menor — daí
os barcodes abaixo.

As duas árvores são complementares: concatenação assume uma história única,
coalescência (ASTRAL) acomoda conflito entre genes. **Divergência entre elas é
informação biológica** (ILS, introgressão), não necessariamente erro.

> O modelo default é `LG+F+G4` — rápido e padrão para proteína. `MFP` faz
> seleção por partição, mais correto porém **muito** mais lento (com ~1000
> partições pode levar dias).

### Barcodes (`barcode_rrna`, `barcode_extract`)

barrnap (banco `fun`) prediz o rDNA; um script extrai a **D1/D2** (extremidade
5' da LSU, região dos primers NL1/NL4) e o **ITS** (ITS1 + 5.8S + ITS2). São os
marcadores padrão para descrição de espécie nova de levedura, e o que permite
comparar com a literatura e com as bases de coleção (CBS/Westerdijk), onde a
maioria das espécies só tem esses loci.

O corte da D1/D2 é **posicional**, não definido por primer — confira os limites
à mão antes de submeter.

> O cluster de rDNA é altamente repetitivo e montador de short read costuma
> colapsá-lo ou fragmentá-lo. Se SSU e LSU caírem em contigs diferentes o ITS
> não é extraível: o script reporta isso em vez de inventar sequência.

---

## Saídas

```
results/
├── 01_clean_data/           reads após fastp
├── 01b_decontam/            [se decontaminate_human: yes]
├── 01c_downsample/          [se downsample_to != none]
├── 02_assembly/<amostra>/
│   └── final_assembly.fasta symlink relativo para a montagem final
├── 03_annotation/           placeholder
├── phylogenomics/<clado>/
│   ├── reports/             ocupância por gene, status por táxon
│   ├── trees/               concat.treefile, genetrees.treefile, astral.treefile
│   └── summary.txt
├── qc_reports/
│   ├── genomescope/<amostra>/   summary.txt + plots
│   ├── barcodes/<amostra>/      ITS, D1/D2, relatório
│   ├── busco/ quast/ kraken2/ fastp/ multiqc/
│   └── <amostra>_assembly_summary.txt
├── logs/
└── full_report.html         dashboard com abas por amostra

run_history/
├── master_assembly_log.tsv  log longitudinal acumulado (36 colunas)
└── capsules/run_<data>/     snapshot de config + samples + relatórios
```

O `master_assembly_log.tsv` acumula entre runs. Se o esquema de colunas mudar,
o log antigo é **rotacionado** (`master_assembly_log.<data>.cols<N>.tsv`) em vez
de misturar formatos incompatíveis.

---

## Verificação de identidade de amostra

A pipeline confere se a montagem contém a D1/D2 obtida por Sanger para aquele
isolado (`verify_sample_identity`, nos alvos `all` e `assemble`). Sem isso,
nada liga a atribuição taxonômica — feita sobre o marcador — ao genoma.

**Essa etapa já pagou por si.** Na entrega CT185-013 ela detectou que dois dos
quatro isolados não eram o organismo barcodeado: um era duplicata de outra
amostra (Jaccard de 31-meros 80,9%, ou seja o mesmo organismo) e o outro era
uma *Ogataea* sp. já descrita. Os dois basidiomicetos pretendidos estavam
ausentes dos dados — provável sobrecrescimento por ascomiceto de crescimento
rápido em cultura não-pura. Registro completo em
[`provenance/DIAGNOSTICO_IDENTIDADE_AMOSTRAS.md`](provenance/DIAGNOSTICO_IDENTIDADE_AMOSTRAS.md).

Uma troca de amostra ou sobrecrescimento **não produz erro algum** na análise:
a montagem sai boa, o BUSCO pode até sair alto contra a linhagem errada, e a
espécie errada seria publicada. O custo da verificação é de segundos.

Cadastre as sequências em [`data/barcodes/sanger_d1d2.fa`](data/barcodes/sanger_d1d2.fa),
com o cabeçalho igual ao nome da amostra. Amostra sem Sanger cadastrada passa
com aviso de "sem verificação" — ausência de dado não é falha.

### Como ler um BUSCO baixo

BUSCO baixo com montagem boa (contiguidade razoável, tamanho compatível com a
estimativa de k-meros) aponta para **linhagem errada ou organismo errado**, não
para montagem ruim. O teste decisivo é rodar o BUSCO contra a linhagem do clado
oposto: no diagnóstico acima, 11% contra basidiomiceto virou 99% contra
ascomiceto.

### Como ler a contaminação do Kraken2

O relatório do Kraken2 conta **contigs**, não pares de base, e por isso
superestima contaminante fragmentado em contigs pequenos. No SF118, 51% dos
contigs eram *Staphylococcus* mas apenas **10,17% das bases**. Para decidir
filtragem antes de submeter, pese por base — a coluna 4 da saída do Kraken2 é o
tamanho do contig, e a coluna 3 é o **taxid numérico**, não o nome do táxon.

## Reprodutibilidade

Três mecanismos, em camadas:

**1. Versões fixadas.** Toda ferramenta roda em container BioContainers com tag
fixa (`config.yaml`, seção `containers`). Nenhuma ferramenta é lida do ambiente
do host, então a máquina onde roda não altera o resultado.

**2. Cápsulas por run.** Cada execução arquiva `run_history/capsules/run_<data>/`
com o config e o manifesto de amostras vigentes, mais os relatórios — sobrevive
a `results/` ser apagado. O `master_assembly_log.tsv` acumula todas as runs.

**3. Relatório de proveniência gerado do estado real:**

```bash
python3 scripts/make_provenance_report.py --configfile config.yaml config.server.yaml
```

Produz `provenance/RELATORIO_REPRODUTIBILIDADE.md` com ambiente, commit do
código (avisando se havia alterações não commitadas), parâmetros efetivos,
digests sha256 das imagens realmente executadas, checksums das entradas e as
métricas por amostra. É gerado, não escrito à mão, para não envelhecer.

### Integridade dos dados de entrada

Verifique os checksums do fornecedor **antes** de processar:

```bash
cd data/raw/<entrega>/Data/rawdata && md5sum -c data_md5.txt
```

Os resultados ficam em `provenance/`. Sem isso não há como distinguir um
problema de montagem de um download corrompido.

### Determinismo

A subamostragem usa `seqtk sample -s 42` — semente fixa, reproduzível bit a
bit. SPAdes e BUSCO não são semeados explicitamente; variação residual entre
execuções é possível, ainda que marginal.

## Anotação — metodologia definida

Ainda não implementada; `annotation.smk` é um placeholder. A metodologia está
definida e as decisões abaixo são deliberadas.

### Os quatro genomas não são um grupo homogêneo

Esta é a observação central, e é fácil passar batido:

| | SF104, SF118 | SF072, SF109 |
|---|---|---|
| Grupo | Saccharomycetes (Ascomycota) | Tremellomycetes / Microbotryomycetes |
| Íntrons | **pobres** (em *S. cerevisiae*, ~5% dos genes) | **ricos** (~5–6 por gene) |
| Predição de genes | comparativamente fácil | genuinamente difícil |

Preditores *ab initio* treinados em ascomiceto erram em basidiomiceto, porque a
estrutura éxon/íntron é outra. **Não usar um só conjunto de parâmetros nas
quatro amostras** — o risco de anotação ruim se concentra nos dois
basidiomicetos.

### Ferramenta: funannotate

**BRAKER3 está descartado por motivo técnico**, não de preferência: ele exige
RNA-seq, e sem isso recai no modo BRAKER2 (só proteína). O benchmark em que o
BRAKER3 supera o funannotate é no cenário *com* RNA-seq, que não é o nosso.

Funannotate é específico para fungo, treina os preditores no genoma alvo
(endereçando a diferença acima), combina vários preditores por consenso (EVM),
e o `funannotate annotate` já encapsula eggNOG, InterProScan, antiSMASH, dbCAN,
MEROPS e Pfam — em vez de colar ferramentas separadas.

Via container (1.8.9), coerente com o resto do projeto. Note que é uma versão
**mais antiga que o upstream** — a escolha privilegia versão fixada.

### GeneMark é opcional — começar sem

No funannotate os preditores são Augustus, SNAP, GlimmerHMM, CodingQuarry e,
opcionalmente, GeneMark-ES. O GeneMark exige aceitar licença e baixar uma chave,
renovada a cada ~400 dias — passo manual que impede automação completa.

Começar **sem** GeneMark mantém a pipeline reprodutível de ponta a ponta. Se os
basidiomicetos vierem ruins, aí vale adicioná-lo (é auto-treinável e
particularmente bom em fungo). Assim a chave é melhoria opcional, não bloqueio.

### Evidência proteica específica do clado

O funannotate **falha com os conjuntos OrthoDB muito grandes**, então o correto
não é usar tudo:

- SF104, SF118 → proteomas de Saccharomycetes
- SF072 → Tremellomycetes
- SF109 → Microbotryomycetes / Pucciniomycotina

Além de evitar o problema de escala, homólogo mais próximo dá inferência de
sítio de splice melhor — exatamente o que os basidiomicetos precisam.

### Controle de qualidade da anotação

**BUSCO em modo proteína**, sobre o proteoma predito. O BUSCO que a pipeline
roda hoje é modo genoma e mede a *montagem*; o modo proteína mede a *anotação*.

Para antecipar problema de predição, use o **QV do pypolca** e a contagem de
indels — não o `E%`, que em espécie inédita é dominado pela divergência frente
às proteínas de referência e não pela qualidade da montagem (ver a nota na
seção de montagem).

### Limitação que precisa constar na publicação

Sem RNA-seq, **UTRs e splicing alternativo não são recuperáveis**, e os limites
de íntron nos basidiomicetos terão erro real. Para descrição de espécie isso é
aceitável. Mas afirmações sobre família gênica específica (CAZymes, BGCs)
dependem dos modelos de gene — e antiSMASH e dbCAN operam sobre proteínas
preditas, herdando o erro de predição. Curadoria manual dos locus relevantes é
prática padrão nesse caso.

A literatura é consistente em que a maior melhoria disponível seria gerar
**algum** RNA-seq, mesmo em pouca quantidade.

## Limitações conhecidas

- **Anotação não implementada** (ver a seção Anotação abaixo para a
  metodologia definida e suas limitações).
- **RagTag é peso morto neste projeto**: sem referência, `reference_genome` é
  `none` nas quatro amostras e o caminho nunca executa.
- **Sem tratamento de duplicação haplotípica.** Se a heterozigose vier alta, o
  SPAdes monta os dois haplótipos separados (BUSCO `D` alto, `Asm_vs_GS_Ratio`
  acima de 1). A solução seria `purge_dups`, ainda não integrado.
- **Ploidia é global** (`genomescope.ploidy`), não por amostra.
- `barrnap` 1.10 usa nhmmer e leva **minutos** por genoma.
