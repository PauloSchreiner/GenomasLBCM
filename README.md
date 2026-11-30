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
`samples.tsv` — não todas de uma vez. Reserve ~25 GB para um projeto típico.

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

**Métrica `E:` do BUSCO.** Fração dos BUSCOs completos com códon de parada
interno — medida direta de frameshift, ou seja do erro de indel que o pypolca
deveria corrigir. Existe só no BUSCO >= 6. É o que mais importa para a fase de
anotação, já que frameshift arrebenta predição de gene.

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

## Limitações conhecidas

- **Anotação não implementada.** `annotation.smk` é um placeholder. Sem RNA-seq,
  o passo difícil é a anotação *estrutural* (predição de genes) — e as
  ferramentas funcionais (eggNOG, InterProScan, antiSMASH, dbCAN) todas exigem
  um proteoma pronto. O caminho previsto é **funannotate** (específica para
  fungos, funciona só com evidência proteica, e já encapsula a parte funcional).
- **RagTag é peso morto neste projeto**: sem referência, `reference_genome` é
  `none` nas quatro amostras e o caminho nunca executa.
- **Sem tratamento de duplicação haplotípica.** Se a heterozigose vier alta, o
  SPAdes monta os dois haplótipos separados (BUSCO `D` alto, `Asm_vs_GS_Ratio`
  acima de 1). A solução seria `purge_dups`, ainda não integrado.
- **Ploidia é global** (`genomescope.ploidy`), não por amostra.
- `barrnap` 1.10 usa nhmmer e leva **minutos** por genoma.
