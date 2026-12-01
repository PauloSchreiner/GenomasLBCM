# Estado do projeto — retomar daqui

**Atualizado:** 01/12/2026 (identificação multi-lócus do R0003 concluída)
**Repositório:** `PauloSchreiner/GenomasLBCM`, branch `refactor/organizacao`
**Servidor:** `paulo@143.54.32.89` (fedora, 24 cores, 91 GB RAM) — projeto em
`~/GenomasLBCM`, sincronizado por `git pull`

---

## 1. Situação das quatro amostras

| Amostra | Organismo | Montagem | Anotação | Veredito |
|---|---|---|---|---|
| **SF104** | o pretendido ✓ | 33 contigs, N50 1,33 Mb, BUSCO 99,3% | **5.353 genes, BUSCO prot 97,5%** | **completo** |
| **SF118** | o pretendido ✓ | 419 contigs, N50 286 kb, BUSCO 98,9% | **5.718 genes, BUSCO prot 96,9%** | **completo**, filtrar 1,36 Mb de bactéria |
| SF072 | **SF090** (não SF118) + pretendido a ~7% | 185 contigs, 99,1% vs lineage certa | — | mistura |
| SF109 | ***Ogataea* sp. R0003** | 143 contigs + **mitogenoma circular 45 kb** | — | troca de tubo; **espécie não descrita, identificada** |

Registros completos:
- `provenance/DIAGNOSTICO_IDENTIDADE_AMOSTRAS.md` — como o problema foi
  detectado, evidências, correções
- `provenance/ANALISE_OGATAEA_R0003.md` — análise taxonômica do SF109
- `entregas/RESUMO_POR_GENOMA.md` — métricas e problemas por genoma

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
- **Bancos baixados**: funannotate 9,5 GB, eggNOG 48 GB, InterProScan 35 GB,
  antiSMASH 7 GB, kraken2 7,6 GB, BUSCO odb12 3,3 GB. Projeto em ~156 GB.

## 3. O que está escrito e NÃO rodado

| Módulo | Alvo | Estado |
|---|---|---|
| Identificação multi-lócus | `scripts/markers/run_identificacao.sh` | **rodado em dado real**; é script, não regra Snakemake, porque os parâmetros ainda estavam sendo ajustados |
| Caracterização (telômeros, mitogenoma, ANI) | `caracterizacao` | testado em fixture, não em dado real exceto o ANI |
| Filogenômica | `phylogenomics` | BUSCO/extração/MAFFT/ClipKIT validados em dado real; o **IQ-TREE já foi exercitado** pela identificação multi-lócus (particionado, com ModelFinder e bootstrap); **ASTRAL segue nunca exercitado** |
| Barcodes | `barcodes` | script validado; a regra nunca rodou pelo Snakemake |
| Anotação funcional | — | bancos prontos, regras **não escritas** |
| Secretoma | — | só plano: `docs/PLANO_SECRETOMA.md` |

## 4. Próximos passos, por retorno

**Para o *Ogataea* R0003** (ver seção 7 de `ANALISE_OGATAEA_R0003.md`)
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
