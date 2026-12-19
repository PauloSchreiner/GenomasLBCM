# Estado do projeto — retomar daqui

**Atualizado:** 18/12/2026 (filogenômica das três amostras **encerrada**)
**Repositório:** `PauloSchreiner/GenomasLBCM`, branch `refactor/organizacao`
**Servidor:** `paulo@143.54.32.89` (fedora, 24 cores, 91 GB RAM) — projeto em
`~/GenomasLBCM`, sincronizado por `git pull`

---

## 1. Situação das quatro amostras

| Amostra | Organismo | Montagem | Anotação | Veredito |
|---|---|---|---|---|
| **SF104** | o pretendido ✓ | 33 contigs, N50 1,33 Mb, BUSCO 99,3% | **5.353 genes, BUSCO prot 97,5%** | **completo** |
| **SF118** | o pretendido ✓ | **166 contigs** ≥1 kb após filtrar (419 incluía 253 bacterianos), N50 323 kb, BUSCO 98,9% | **5.718 genes, BUSCO prot 96,9%** | **completo**, filtrar 1,36 Mb de bactéria |
| SF072 | grupo **SF090/SF118/SF119** (genoma não diz qual) + pretendido a ~7% | 185 contigs (181 após filtrar) | — | mistura, **não híbrido** |
| SF109 | ***Ogataea* sp. R0003** | 142 contigs ≥1 kb + **mitogenoma circular 45 kb** | **5.426 genes, BUSCO prot 96,6%** | troca de tubo; **espécie não descrita, com filogenômica e anotação** |

> **Se um termo não fizer sentido:** `docs/GLOSSARIO.md`, organizado do básico ao
> específico, com o erro que cometi junto de cada definição.
>
> **Para entender o projeto, e não só retomá-lo:** leia
> `docs/TRILHA_DO_PROJETO.md`. É a história em ordem cronológica, com o comando
> que reproduz cada passo, os erros cometidos em cada fase e a ordem em que os
> outros documentos fazem sentido. Este arquivo aqui é o ponto de retomada
> operacional; aquele é a trilha de aprendizado.

Registros completos:
- `provenance/DIAGNOSTICO_IDENTIDADE_AMOSTRAS.md` — como o problema foi
  detectado, evidências, correções
- `provenance/ANALISE_OGATAEA_R0003.md` — análise taxonômica do SF109
- `entregas/RESUMO_POR_GENOMA.md` — métricas e problemas por genoma

---

## 1b. Taxonomia — onde cada uma parou (18/12/2026)

| Amostra | Posição filogenômica | Suporte | gCF | Pergunta aberta |
|---|---|---|---|---|
| **R0003** (SF109) | dentro de *Ogataea*, fora do clado da espécie-tipo | 100/100 | 97,6% | nenhuma |
| **SF118** | grupo-irmão de *Taiozyma bovis* | 100/100 | 94,7% | *Taiozyma* ou *Wickerhamomyces*? (nomenclatura) |
| **SF104** | grupo-irmão do gênero *Isabelozyma* | 100/100 | 16–21% | **gênero novo ou *Isabelozyma* ampliado?** |

**As três são espécies não descritas** — nenhuma chega a 95% de ITS contra
material-tipo.

**A única pergunta realmente aberta é a de SF104, e ela não é empírica.** A
posição foi confirmada por quatro abordagens de premissas diferentes
(concatenação, coalescência, modelo heterogêneo entre sítios, identidade de
proteomas) e o teste AU excluiu as seis alternativas. O que falta é **convenção
taxonômica**: em Debaryomycetaceae gênero não é delimitado por identidade —
*Hyphopichia* abriga internamente mais divergência (72,55%) do que separa
*Debaryomyces* de *Schwanniomyces* (72,70%). Ver
`provenance/filogenomica/IDENTIDADE_PROTEOMAS.md`.

> **Não adianta rodar mais filogenômica em SF104.** Já foi testado: de 22 para 24
> táxons o gCF **caiu** (29,2% → 20,6%), e filtrar pelos 600 genes de maior sinal
> baixou mais ainda (16,4%). O gCF baixo é falta de poder por gene num nó
> profundo (gDFP de 65%), não ruído removível.

---

## 2. O que está feito

- **Montagem** das 4 (SPAdes, downsample a ~100× do tamanho medido por
  GenomeScope)
- **Anotação estrutural** de SF104 e SF118 (funannotate; SF104 com tabela 12)
- **Verificação de identidade** contra D1/D2 Sanger — foi o que detectou o
  problema
- **Barcodes** (ITS e D1/D2) extraídos de SF104, SF072 e SF109
- **ANI** do *Ogataea* R0003 contra 12 espécies do gênero
- **Identificação multi-lócus do R0003** — painel de material-tipo das **58
  espécies descritas** do gênero (5 marcadores), identidade par-a-par,
  supermatriz particionada de 9.115 colunas e árvores. Conclusão: não é
  nenhuma das descritas; grupo-irmão de um clado de 5 espécies com suporte
  100/100. Ver `provenance/ANALISE_OGATAEA_R0003.md`.
- **Mitogenoma do R0003** — 44.967 bp, circular, 888× (GetOrganelle)
- **Descontaminação por contig** das 4 (`scripts/descontaminacao/`), validada:
  zero genes BUSCO em contig removido. Montagens limpas em
  `results/08_descontaminacao/*_limpo.fasta`
- **Teste de hibridação de SF072** (`scripts/hibridacao/`) — rejeitado; e o
  teste derrubou o descarte de SF118 como fonte do dominante. Ver
  `provenance/HIPOTESE_HIBRIDO_SF072.md`
- **Marcadores de SF104 e SF118** — painéis de material-tipo do clado de cada
  uma, 4 marcadores (ITS, LSU, SSU, TEF1). Ver
  `provenance/identificacao_SF104_SF118/MARCADORES_SSU_TEF1.md`
- **Filogenômica dos três**, painéis independentes: *Ogataea* (17 táxons, 2.295
  genes), Phaffomycetales (16, 2.306), Debaryomycetaceae (24, 2.300). Com gCF/sCF,
  ASTRAL e md5 do conteúdo conferido contra duplicata GCA/GCF.
- **Fechamento de SF104** — teste de politomia, identidade de proteomas, teste AU
  das 7 topologias, e modelo `LG+C20+F+G` (PMSF) com braço de controle.
- **Relatório consolidado** para apresentação:
  `provenance/filogenomica/RELATORIO_LAB_FILOGENOMICA.html`
- **Bancos baixados**: funannotate 9,5 GB, eggNOG 48 GB, InterProScan 35 GB,
  antiSMASH 7 GB, kraken2 7,6 GB, BUSCO odb12 3,3 GB. Projeto em ~156 GB.

## 3. O que está escrito e NÃO rodado

| Módulo | Alvo | Estado |
|---|---|---|
| Identificação multi-lócus | `scripts/markers/run_identificacao.sh` | **rodado em dado real**; é script, não regra Snakemake, porque os parâmetros ainda estavam sendo ajustados |
| Caracterização (telômeros, mitogenoma, ANI) | `caracterizacao` | testado em fixture, não em dado real exceto o ANI |
| Filogenômica | `phylogenomics` | **módulo inteiro rodado em dado real** no clado `ogataea`: 17 táxons, 2.295 genes, concatenada + árvores por gene + ASTRAL + gCF. Nada mais pendente |
| Barcodes | `barcodes` | script validado; a regra nunca rodou pelo Snakemake |
| Anotação funcional | — | bancos prontos, regras **não escritas** |
| Anotação estrutural de SF109 | — | **feita**; via de metanol confirmada no proteoma |
| Secretoma | — | só plano: `docs/PLANO_SECRETOMA.md` |

## 4. Próximos passos, por retorno

**Para o *Ogataea* R0003** (ver seção 7 de `ANALISE_OGATAEA_R0003.md`)
0. ~~Filogenômica~~ — **feita**. Relatório com figuras, ecologia das vizinhas e log
   de comandos em `provenance/filogenomica/RELATORIO_FILOGENOMICA_OGATAEA.html`
1. **Primers diagnósticos no ITS** para descobrir de qual isolado veio o
   genoma. É o gargalo: sem designação de cepa nada disso é publicável. O ITS
   é o alvo certo porque é o marcador que discrimina — 92,6% da espécie mais
   próxima dá margem ampla. A D1/D2 não serviria.
2. Filogenômica contra os 12 genomas de *Ogataea* — painel já em
   `data/referencias/SF109/`. Não substitui os marcadores para descrição
   formal, mas testaria se a linhagem cai num dos gêneros não descritos.
3. Anotar o mitogenoma (conteúdo e ordem dos genes) — publicável por si
4. Fechar o TEF1, truncado na borda do contig NODE_19 (perde ~340 nt)

**Para SF104 e SF118**
4. Anotação funcional (eggNOG → antiSMASH → dbCAN → InterProScan por último,
   medindo o ganho marginal)
5. `caracterizacao` — telômeros podem transformar "33 contigs" em "N
   cromossomos completos" no SF104
6. Filtrar os 1,36 Mb de bactéria do SF118 antes de submeter

**Para SF072**
7. O dominante como **segundo genoma da espécie não descrita** (as 4.895
   diferenças vs SF118 são diversidade intraespecífica real)

## 5. Decisões pendentes do usuário

- **Opção de predição transmembrana** para o secretoma (DeepTMHMM com cadastro,
  `tmhmm.py` sem cadastro, ou heurística) — ver `PLANO_SECRETOMA.md`
- **Âncora GPI** entra no secretoma ou não
- **Primers para identificar o isolado** do R0003 (e de SF072) — foi aprovado
  em princípio, não executado
- Comparabilidade dos scores odb12 com valores odb10 que já tenham sido
  apresentados

---

## 6. Como operar (armadilhas que custaram horas)

### Rodar no servidor

```bash
cd ~/GenomasLBCM
setsid nohup ./run_detached.sh -s workflow/snakefile <alvo> \
  --configfile config.yaml config.server.yaml \
  --cores 6 --use-apptainer --rerun-triggers mtime > run_logs/x.log 2>&1 < /dev/null &
./scripts/run_status.sh      # progresso, etapa, erros, sentinela
```

- **`run_detached.sh` é obrigatório**, não chamar `snakemake` direto: ele ativa
  o env conda DENTRO do processo destacado. Um bash novo relê o perfil e refaz
  `conda activate base`, derrubando o PATH onde o apptainer vive — o sintoma é
  `apptainer: command not found` (exit 127) e parece erro da ferramenta.
- **`APPTAINER_UNSQUASH=1`** (está no wrapper): ferramenta em **java** TRAVA
  indefinidamente lendo o JDK de um SIF montado por squashfuse. Afeta BUSCO 6
  (chama `stats.sh` do BBMap) e o InterProScan.
- **`--rerun-triggers mtime`**: sem isso, mudar o `config.yaml` refaz as
  montagens.
- **Máquina compartilhada**: o histórico do sysstat mostra outro workload usando
  8–18 dos 24 cores em 70–85% do dia. O wrapper já aplica `nice 19` + teto
  rígido por cgroup (CPUQuota 600%, MemoryMax 24G). **Não passar de 6 cores sem
  aval.** O `ionice` foi removido: o NVMe usa escalonador `none` e não arbitra
  prioridade de I/O.

### Amostras removidas do manifesto

SF072 e SF109 estão comentadas em `samples.tsv`. Para análise ad hoc sobre elas:

```bash
GENOMASLBCM_SAMPLES=samples_diagnostico.tsv snakemake ...
```

Sem isso o Snakemake estoura com `KeyError` ao resolver a regra que produz os
arquivos — mesmo quando os arquivos já existem.

### funannotate

- `AUGUSTUS_CONFIG_PATH` precisa apontar para cópia **gravável** no host, e o
  nome final do diretório **precisa ser `config`** — o funannotate só atribui
  `AUGUSTUS_BASE` se `basename(path) == "config"`, e sem isso estoura com
  `UnboundLocalError` depois de ~1,5 h de trabalho.
- `EVM_HOME`, `PASAHOME`, `TRINITYHOME` não são exportadas pelo container; o
  módulo descobre por glob em `/usr/local/opt`.
- O banco BUSCO **interno** do funannotate é separado das lineages odb12 do QC.
  `setup -i all` instala só `dikarya`; `saccharomycetes` foi adicionado à parte.

### Downloads com falha silenciosa

- `download_eggnog_data.py` do eggnog-mapper 2.1.9 tem o host
  `eggnogdb.embl.de` fixo no código, e **esse host não resolve**. Criava
  arquivos de 0 byte **saindo com exit 0**. O correto é `eggnog5.embl.de` —
  `scripts/download_functional_dbs.sh` já baixa direto e valida tamanho.
- No diretório do InterProScan há um `lookup_service` de **633 GB**, opcional.
  Não baixar.

### rsync para o servidor

Com **múltiplas origens**, arquivo vai para o destino raiz, não para o
subdiretório correspondente. `rsync a scripts/x.py host:~/proj/` põe `x.py` na
raiz. Preferir `git pull` no servidor.

### git pull no servidor aborta

Costuma ser arquivo untracked que o merge sobrescreveria (rsyncado antes de
commitar). Remover o bloqueador e repetir — o conteúdo é idêntico ao commitado.

---

## 7. Interpretação de métricas (erros que eu cometi)

- **BUSCO baixo com montagem boa** = lineage ou organismo errado, não montagem
  ruim. Testar contra o clado oposto: 11% e 27% viraram 99,1%.
- **`E:` do BUSCO não mede frameshift** em espécie divergente. SF104 tem
  E = 31,3% com zero indels e QV 55,78. Para erro de base, usar QV e indels.
- **Kraken2 conta contigs, não bases.** "51% dos contigs do SF118 são
  *Staphylococcus*" = 10,17% das bases. A coluna 3 da saída é **taxid
  numérico**, não nome do táxon.
- **Comparação de sequência precisa de gaps.** Comparação posição a posição
  dava 87,25% onde o alinhamento global dá 100,00% — um indel desloca o frame.
  Corrigido em `verify_sample_identity.py`, mas o princípio vale em geral.
- **Binning por cobertura não separa organismos** no SF072: o bin de cobertura
  baixa tinha 7 contigs humanos, 6 de *Debaryomyces*, 2 bacterianos e só 2
  basidiomicetos. O que funcionou foi **identificação por homologia** contra
  sequência conhecida — problema diferente e muito mais fácil.
- **A estimativa por k-meros subestima** o tamanho real; razões de 0,89–0,92
  não são 8–11% de genoma faltante.

---

## 8. Armadilhas do GenBank (identificação por marcador)

Encontradas ao montar o painel de material-tipo. Qualquer repetição da análise
em outro gênero vai topar com elas. Detalhe e números em
`provenance/ANALISE_OGATAEA_R0003.md`, seção 4.

- **Sinonímia anamorfo/teleomorfo**: `Ogataea X` e `[Candida] X` têm taxids
  separados no NCBI e são o mesmo organismo. Sem fundir, a espécie entra duas
  vezes e a árvore ganha ramo falso de divergência zero.
- **Registro de rDNA cita vários marcadores no título.** Busca por título põe o
  mesmo acesso nos painéis de ITS, SSU e LSU. Eram 17/58 no LSU e 15/53 no SSU.
  Corrigido com `NOT "internal transcribed spacer"[Title]` nas buscas de LSU e
  SSU.
- **"Small subunit" no título também casa PROTEÍNA** (componente
  mitorribossomal codificado no núcleo). Corrigido com `NOT biomol_mrna[PROP]`
  — filtro por tipo de molécula, que é propriedade do registro, não palavra.
- **Regiões extraídas por homologia se sobrepõem.** Com margem, a "SSU" continha
  o ITS inteiro, e uma referência de ITS cobria 98% dela: número errado com cara
  de certo. Os marcadores de rRNA passaram a ser recortados pelas coordenadas do
  barrnap; homologia só onde não há alternativa (TEF1, SSU mitocondrial).
- **Cobertura de referência precisa ser RELATIVA ao máximo possível.** Uma
  referência de 1.323 nt não pode ser coberta mais de 52% por um ITS de 683 nt.
  Limiar absoluto tratava aritmética como falha.
- **Alinhador global fragmenta referência curta dentro de query longa.** O MAFFT
  dava 30% de identidade onde o valor real é 99,45%. Usar semi-global (EMBOSS
  `needle`, pontas livres) e manter o guarda `span_suspeito`.

### Ferramenta em container sem Python

Os BioContainers de `blast` e `emboss` não têm interpretador Python. O padrão
que funciona é o inverso do intuitivo: **Python roda no host e cada ferramenta
entra por um wrapper no PATH** que chama `apptainer exec`. Ver
`scripts/markers/run_identificacao.sh`.

E `APPTAINER_UNSQUASH` fica **desligado** ali: é obrigatório para ferramenta em
java, mas com ele ligado cada uma das ~240 chamadas de alinhamento re-extrairia
o SIF inteiro.

---

## 9. Divergência entre montagens, e descontaminação

### NM do minimap2 NÃO é divergência

`NM` é **distância de edição**: um indel de 100 bp conta 100. Entre SF072 e
SF118 o NM de 4.895 (0,0416%) decompõe em **287 substituições (0,00255%)** mais
41 eventos de indel — **21% das bases de indel são corridas de `n`**, isto é
gap de scaffold alinhado contra sequência real, artefato de montagem. Usar o NM
cru levou a concluir que duas amostras eram linhagens distintas quando a
divergência de substituição está **2,6× abaixo do piso de erro** das próprias
montagens (QV 44,56 + 45,19 ⇒ 0,00653%).

**Regra:** para separar linhagem, contar **substituições**, em alinhamentos
sintênicos longos, e comparar com o piso de erro dado pelos QV. Indel e
alinhamento curto (repetição) vão em colunas separadas.

### Remontar sem contaminante não melhora a levedura

Medido nas quatro amostras: **nenhum contig ≥10 kb é contaminante**, e contigs
≥5 kb têm fração bacteriana de 0,0002 — **não há quimera**. Organismos
divergentes formam componentes desconexos no grafo de de Bruijn; as reads nunca
se encontraram. Filtrar read a read é **pior**: classificação de 150 bp erra em
região conservada (rRNA, proteína ribossomal, housekeeping) e abre buracos no
genoma. Filtrar **contig** usa milhares de bases mais cobertura e GC.

Validação exata da filtragem, melhor que re-rodar BUSCO: cruzar o
`full_table.tsv` do BUSCO original com a lista de contigs removidos. Em SF104 e
SF118, **zero** genes BUSCO em contig removido.

### Classificar contig pelo Kraken2

- O **taxid da coluna 3 é o LCA de todos os k-meros** e um punhado de k-meros
  espúrios o arrasta: o `NODE_3` de SF118, 695 kb de levedura, tem 11 k-meros
  humanos. Filtrar por LCA descartaria genoma real.
- Usar a fração dos k-meros **CLASSIFICADOS** (`0:` é a maioria em espécie não
  descrita). Sobre o total, um contig bacteriano puro de 500 nt aparece com
  "6% de bactéria" e escapa de qualquer limiar.
- `"small subunit"` no título **também casa proteína** — um componente
  mitorribossomal codificado no núcleo entrou como rRNA. Filtrar
  `biomol_mrna[PROP]`.
- **Adenovírus humano 5 em três das quatro amostras** (8,6 kb a 15,6× em SF118;
  4,1 kb a 29,3× em SF072). Contaminante de reagente, não de cultura.

### Cobertura: k-mero do SPAdes ≠ cobertura de base

Os `cov_42.4` dos nomes de contig são **cobertura de k-mero do SPAdes sobre o
conjunto downsampled**. A cobertura de base das reads limpas de SF072 é
**210×**. Confundir os dois fez um teto de profundidade de 200× descartar
metade das variantes e deixar só a fração de baixa cobertura.

### Coordenadas de montagens diferentes colidem

Os nomes `NODE_n` repetem entre montagens. Cruzar janelas em coordenadas do
alvo do minimap2 com sítios em coordenadas da query dá sobreposição zero e
parece achado. Rodar o alinhamento com o **mesmo** alvo dos dois lados.

---

## 10. Filogenômica: o que aprendi rodando o módulo

### Bootstrap de 100/100 não é concordância de genes

Na supermatriz de 2.295 genes, 13 dos 14 nós deram 100/100. Mas o **gCF** — fração
das árvores de gene individuais que recupera cada ramo — varia de **34,5% a 97,6%**,
com mediana de 71,9%. Os nós do esqueleto do gênero têm metade a dois terços dos
genes os sustentando.

**Reportar só o bootstrap transmite mais certeza do que o dado tem.** Rodar
`iqtree3 -t arvore --gcf genetrees --scf 100` custa minutos e é o que mostra isso.

E o gCF refinou uma conclusão: 97,6% dos genes põem R0003 num clado com
*methanolica*, *salicorniae* e *trehalophila*, mas só 51,9% recuperam o clado das
três **excluindo** R0003. Logo o robusto é a **pertinência** ao clado; a posição
exata dentro dele é menos firme do que o 100/100 sugeria.

### `-p` com milhares de partições estoura a memória

Uma partição por gene (2.295) consumiu ~6 h de CPU e foi morta pelo OOM killer em
24 GB — o teto do nosso cgroup — na última etapa, **depois** de concluir a busca de
ML e o SH-aLRT. Custo pago inteiro, resultado perdido, e o Snakemake apagou o
treefile por suspeita de corrupção.

A mesma matriz **sem particionar** rodou em minutos com 2 cores e deu topologia
idêntica com os mesmos suportes. `concat_partitioned: false` é o default agora.

### Python dentro de regra com `container:` roda DENTRO do container

Reintroduzi essa armadilha ao corrigir o OOM: pus `python3` no bloco `shell:` de uma
regra com `container:`, e a imagem do IQ-TREE não tem Python —
`python3: command not found`. O projeto já a tinha documentado para `blast` e
`emboss`.

**Regra:** script Python precisa de regra **sem** `container:`, ou de wrapper que
chame a ferramenta de fora. Separar também fez o Snakemake cachear a supermatriz.

### Verificar execução por processo e status, nunca por conteúdo de log

Falhei nisso duas vezes nesta corrida. Às 06:00 li o fim do log do IQ-TREE, vi
"Creating bootstrap support values" e reportei progresso — o log estava **estático
desde a falha às 02:12**, e o `.ultima_run_status` dizia `FALHA`. Depois contei
2.295 linhas no `genetrees.treefile` e reportei as árvores como prontas: era a
escrita **inicial** de árvores de partida.

**Checar, nesta ordem:** `pgrep` do processo, `mtime` do log, `.ultima_run_status`
(apagá-lo antes de relançar), e só então o conteúdo.

### ASTER 1.3 não anota suporte

Não tem `-u`; passar a flag dá **segfault**. Usar o gCF/sCF do IQ-TREE em vez da
posterior local.

### Pares GCA/GCF do NCBI são a mesma montagem

GenBank e RefSeq do mesmo acesso. Baixar `--n 2` de um táxon costuma trazer o par, e
mantê-los põe **pontas idênticas** na árvore. Conferir antes de montar o painel.

---

## 11. Código genético: testar, não assumir

A tabela de tradução vinha de argumento taxonômico. O peso é alto: em SF104,
**3.204 das 5.353 proteínas** diferem entre as tabelas 1 e 12, e um erro ali é
sistemático em todo o proteoma sem aparecer em nenhuma métrica.

**Teste:** espécies do clado CUG-Ser1 têm um seril-tRNA de anticódon CAG, quimérico.
Rodar `tRNAscan-SE -E -s <saida>` e, para o tRNA de anticódon CAG, comparar o escore
do modelo **Leu** contra o do **Ser**.

**A coluna `Type` da saída padrão NÃO serve:** é derivada do anticódon pelo código
padrão, e anticódon CAG sempre sai como Leu. A primeira versão do teste deu zero em
todas as amostras, inclusive no controle positivo.

**Sempre incluir controle positivo.** SF104 (Metschnikowiaceae, CUG-Ser1) é o
controle aqui. Foi ele que revelou que o teste estava vazio — sem ele, "ausente em
SF109" teria passado por confirmação.

Resultados: SF104 Leu 77,1 / **Ser 86,9** (tabela 12 ✓); SF109 **Leu 74,9** / Ser 61,0
(tabela 1 ✓); SF118 **Leu 60,2** / Ser 33,4 (tabela 1 ✓).
Ver `provenance/codigo_genetico/`.

## 12. Testar presença de via metabólica exige controle negativo

A via de utilização de metanol foi testada no proteoma de R0003 por BLAST contra
referências de *Ogataea*/*Komagataella*. **SF104 e SF118 entraram como controles
negativos** — e foi o que deu escala ao resultado:

- **AOX (álcool oxidase), a enzima-assinatura: presente só em R0003** (três
  parálogos, 94,7% / 85,7% / 83,9%, ~663 aa), ausente nas outras duas
- Os outros seis genes aparecem nas três, porque têm função geral (catalase,
  detoxificação de formaldeído, peroxissomo) — mas com identidades sistematicamente
  menores

Sem os controles, "gene presente em R0003" não significaria nada: metade da via
está em qualquer levedura.

**Ressalva:** presença de gene não é fisiologia. O que o dado sustenta é que a
maquinaria está lá e íntegra.
