# Plano — filogenômica e anotação do *Ogataea* sp. R0003

**Escrito em:** 02/12/2026 · **Status: aguardando aval**
**Amostra:** SF109 (tubo R0003) — 143 contigs, 14,02 Mb, N50 239 kb, QV 44,92,
BUSCO 99,1% contra `saccharomycetes_odb12`, mitogenoma circular de 45 kb

---

## 0. Antes de tudo: o que cada coisa responde

Você escreveu que estamos tentando entender **o que houve na bancada**. Preciso
ser direto: **a filogenômica não responde isso.** Ela responde onde a linhagem
se encaixa no gênero. As duas perguntas são independentes, e vale separá-las
para não investir no lugar errado.

| Pergunta | O que responde | Custo |
|---|---|---|
| Onde esta linhagem se encaixa em *Ogataea*? | **Trilha A** — filogenômica | ~5 h de máquina |
| Quais são os genes dela? | **Trilha B** — anotação | ~6 h de máquina |
| **De qual isolado veio este tubo?** | **Trilha C** — primers + triagem | ~1 h de máquina + bancada |
| Houve troca sistemática ou pontual? | **Trilha C**, estendida aos outros tubos | bancada |

**A Trilha C é a única que ataca a pergunta da bancada**, e é a mais barata.
Recomendo autorizá-la junto com as outras, não depois.

---

## 1. Trilha A — Filogenômica

### 1.1 O que ela acrescenta ao que já sabemos

A análise multi-lócus já deu suporte **100/100** para R0003 ser grupo-irmão do
clado *cecidiorum / degrootiae / methanolica / salicorniae / trehalophila*. A
filogenômica não vai desmentir isso. O que ela acrescenta é outra coisa:

1. **Centenas de genes em vez de cinco**, com suporte independente e
   comprimentos de ramo informativos sobre profundidade da divergência.
2. **A pergunta que os marcadores não alcançam:** a literatura reconhece que
   *Ogataea* é heterogêneo e **contém pelo menos cinco gêneros não descritos**.
   R0003 está em *Ogataea* sensu stricto ou num desses? Isso só se responde com
   a **espécie-tipo do gênero** na árvore e com outgroups que a delimitem.
3. **Teste de conflito entre genes** (coalescente vs concatenação). Se as duas
   discordarem, a posição é menos firme do que o suporte da concatenação sugere.

### 1.2 O painel precisa de três adições — e uma é indispensável

O painel que baixei tem 12 genomas de *Ogataea*, escolhidos para o ANI (um
representante por espécie). Para filogenômica falta:

| Adição | Por quê | Disponível |
|---|---|---|
| ***Ogataea minuta*** | **ESPÉCIE-TIPO do gênero.** Sem ela, não se pode afirmar nada sobre pertencer ou não a *Ogataea* sensu stricto — é ela que define o gênero | **2 montagens** |
| ***Ogataea boidinii*** | metilotrófico central do grupo; é a única espécie com material-tipo nos cinco marcadores | 23 montagens |
| **Outgroups** (≥1 é obrigatório no módulo) | sem raiz, "fora do clado" não tem sentido direcional | ver abaixo |

**Outgroup — recomendo dois**, de Pichiaceae mas fora de *Ogataea*:
*Komagataella phaffii* (140 montagens, genoma excelente) e *Kuraishia
capsulata* (2). Dois em vez de um porque um único outgroup distante pode atrair
artificialmente o ramo mais divergente do ingroup, e dois permitem checar se a
raiz é estável.

**Painel final: 17 táxons** = 12 atuais + *minuta* + *boidinii* + 2 outgroups +
R0003.

### 1.3 Etapas

| # | Etapa | Ferramenta | Custo |
|---|---|---|---|
| A1 | Baixar as 4 adições | `fetch_reference_genomes.py` | minutos, ~15 MB |
| A2 | Montar `data/phylogenomics/ogataea/genomes/` com prefixos `SAMPLE_`/`REF_`/`OUTGROUP_` | — | minutos |
| A3 | Configurar o clado em `config.yaml` (hoje `clades: {}`) | — | — |
| A4 | BUSCO genoma nos 17, **todos contra `saccharomycetes_odb12`** | BUSCO 6.1.0 | **~2 h** |
| A5 | Extrair ortólogos single-copy compartilhados | `extract_orthologs.py` | minutos |
| A6 | Alinhar e trimar por gene | MAFFT + ClipKIT | ~30 min |
| A7 | Supermatriz concatenada + árvore | IQ-TREE 3 | ~1 h |
| A8 | Árvores por gene + coalescente | IQ-TREE `-S` + ASTRAL | ~2 h |
| A9 | Relatório comparando com o resultado multi-lócus | — | — |

**Total ≈ 5–6 h.** Roda numa noite.

### 1.4 Parâmetros que proponho mudar

| Parâmetro | Hoje | Proposto | Motivo |
|---|---|---|---|
| `min_taxa_per_gene` | 4 | **14** (de 17) | com 17 táxons, exigir 4 deixa entrar gene presente em 23% deles e enche a matriz de gap |
| `iqtree_model` | `LG+F+G4` | manter na concatenação | `MFP` por partição com ~2.000 genes levaria dias; e o ganho em 17 táxons é pequeno |
| `min_busco_completeness` | 50 | manter | 50% é piso razoável para excluir referência ruim |

### 1.5 O que a Trilha A **não** vai resolver

- **Não diz de qual isolado veio o tubo.** Nenhuma análise do genoma diz.
- **Não substitui os marcadores para descrição formal.** Descrição de espécie
  nova exige locos comparáveis às espécies-tipo, e a maioria delas só tem
  D1/D2 e ITS.
- **Com 2 montagens de *O. minuta*, a delimitação do gênero fica indicativa.**
  Vou conferir a qualidade das duas antes de usar; se forem ruins, a conclusão
  sobre *sensu stricto* precisa sair como provisória, não como resultado.

---

## 2. Trilha B — Anotação

Sim, dá para seguir. O caminho é o mesmo de SF104 e SF118, que deram BUSCO de
proteoma de 97,5% e 96,9%. Decisões específicas desta amostra:

### 2.1 Código genético: tabela 1 (padrão)

*Ogataea* está em **Pichiaceae**, fora do clado **CUG-Ser1** (que é
Debaryomycetaceae, Metschnikowiaceae e Cephaloascaceae). Logo CUG = leucina, e
a tabela é a 1 — ao contrário de SF104, que precisou da tabela 12.

**Não vou assumir isso por convenção.** O `translate_cds.py` traduz nas duas
tabelas e reporta quantas proteínas diferem. Em SF104, 3.204 de 5.353 proteínas
mudavam — sinal inequívoco. Se em R0003 o número for igualmente alto, a
premissa está errada e paro para rever. É checagem de graça.

### 2.2 Semente do Augustus: `debaryomyces_hansenii`

Não há *Ogataea*, *Hansenula* nem *Komagataella* entre as 108 espécies do
Augustus. Das 10 leveduras disponíveis, nenhuma é parente próximo.

A escolha é de **baixo impacto**: o módulo passa a semente como
`--busco_seed_species`, isto é, apenas o ponto de partida para o funannotate
**treinar** um modelo novo a partir dos genes BUSCO deste genoma. Critério
então é prático — **GC**: R0003 tem 35,79%, e `debaryomyces_hansenii` (~36%) é
o mais próximo, contra 38% de *S. cerevisiae*.

A semente ser de um clado CUG-Ser1 **não** contamina a tradução: os parâmetros
do Augustus descrevem sítio de splice, intron e estatística de códon, e o
código genético é aplicado em passo separado.

### 2.3 Anotar a montagem descontaminada

A regra hoje lê `results/02_assembly/{sample}/final_assembly.fasta`. Proponho
apontar para `results/08_descontaminacao/{sample}_limpo.fasta`.

Em SF109 a diferença é pequena (26 kb, 40 contigs: bactéria e um contig
humano), mas anotar sequência que vai ser removida na submissão gera gene que
depois precisa ser retirado do GFF — retrabalho e risco de inconsistência. E é
a mudança certa para as outras amostras também.

**Dependência:** corrigir antes a falha do filtro registrada em
`RECUPERACAO_BASIDIOMICETO_SF072.md` §6 — `root` e `cellular organisms` contam
como "classificado" e diluem a fração do clado real, o que deixou um contig de
*E. coli* de 8,8 kb passar em SF072. Correção de minutos.

### 2.4 Etapas

| # | Etapa | Custo |
|---|---|---|
| B0 | Corrigir o filtro (`root` fora do denominador) e refazer as montagens limpas | ~15 min |
| B1 | Entrada `annotation.per_sample.SF109` no config | — |
| B2 | `funannotate sort` → `mask` (tantan) | ~20 min |
| B3 | `funannotate predict` | **~3–4 h** |
| B4 | Proteoma + tradução nas duas tabelas | minutos |
| B5 | BUSCO modo proteína | ~20 min |
| B6 | `funannotate annotate` (anotação funcional básica) | ~1 h |
| B7 | Resumo da anotação | — |

**Total ≈ 5–6 h.**

### 2.5 Armadilhas já conhecidas, já tratadas no módulo

`AUGUSTUS_CONFIG_PATH` em cópia gravável com diretório chamado exatamente
`config`; `EVM_HOME`/`PASAHOME`/`TRINITYHOME` descobertos por glob;
`APPTAINER_UNSQUASH=1` para o java do BUSCO; `GENOMASLBCM_SAMPLES=samples_diagnostico.tsv`
porque SF109 está comentada em `samples.tsv`.

---

## 3. Trilha C — a pergunta da bancada

Esta é a que responde "o que houve". Proponho fazê-la **primeiro**, porque é a
mais barata e destrava a publicação — sem designação de cepa, nada do que as
trilhas A e B produzirem é publicável.

### 3.1 Desenhar primers diagnósticos no ITS

O ITS é o alvo certo, e isso é medido, não suposto: a espécie descrita mais
próxima está a **92,62%** no ITS, contra 99,67% na LSU. Margem ampla para
primer específico. A D1/D2 não serviria — 22 espécies ficam a ≥98% dela.

Entregável: 2–3 pares de primers, com Tm, tamanho de produto e checagem de
especificidade *in silico* contra o painel das 58 espécies e contra os barcodes
do laboratório.

### 3.2 Triar os isolados candidatos

Com o primer, a bancada testa os 17 isolados rotulados *O. cecidiorum* —
começando por **SF107, SF108 e SF110**, que são os suspeitos por contexto de
placa (mesma corrida, 2025-10-22). O que o resultado distingue:

- **um isolado positivo** → troca pontual de tubo, identificada; a cepa passa a
  ter designação e tudo se torna publicável
- **vários positivos** → o grupo rotulado *cecidiorum* contém mais de uma coisa,
  e o problema é de identificação por D1/D2, não de troca
- **nenhum positivo** → o tubo não veio da coleção rotulada *cecidiorum*, e a
  busca se amplia

### 3.3 O que também vale cruzar

A D1/D2 e o ITS de R0003 contra **todo** o banco de barcodes do laboratório,
não só os 17 — se a troca cruzou grupos, o parente pode estar em outra pasta.
Custo: minutos, e já temos as sequências.

---

## 4. Trilha D — baratas, e já escritas

| Item | Estado | Custo | Rende |
|---|---|---|---|
| Anotar o mitogenoma (MITOS/MFannot) | ferramenta a escolher | ~1 h | unidade publicável por si; caracteres filogenéticos independentes |
| Telômeros (`tidk`) | **escrito, nunca rodado em dado real** | ~20 min | transforma "143 contigs" em "N cromossomos" se houver telômero nas pontas |
| Fechar o TEF1 | — | ~30 min | o marcador está truncado na borda do `NODE_19`, perde ~340 nt |

---

## 5. Ordem que proponho

```
1.  Trilha C (primers)         ~1 h   -> destrava a publicação; vai para a bancada
2.  B0 (corrigir o filtro)     ~15 min -> pré-requisito de B
3.  Trilha A (filogenômica)    ~6 h   -> noite 1
4.  Trilha B (anotação)        ~6 h   -> noite 2
5.  Trilha D                   ~2 h   -> encaixa nos intervalos
```

A e B **não** rodam juntas: as duas querem 6 cores e a máquina é compartilhada.

---

## 6. Decisões que preciso de você

| # | Decisão | Minha recomendação |
|---|---|---|
| 1 | Outgroup da filogenômica | **Dois**: *Komagataella phaffii* + *Kuraishia capsulata* |
| 2 | Incluir *O. minuta* (espécie-tipo) e *O. boidinii* | **Sim** — sem a tipo, nada se afirma sobre o gênero |
| 3 | Anotar a montagem limpa em vez da bruta | **Sim**, com B0 antes |
| 4 | Rodar ASTRAL (nunca exercitado no projeto) | **Sim** — é barato e é o teste de conflito entre genes |
| 5 | Trilha C antes das outras | **Sim** — é a que responde a sua pergunta |
| 6 | Teto de 6 cores, `nice 19`, durante a noite | manter |
| 7 | `min_taxa_per_gene` 4 → 14 | **Sim** |

---

## 7. Riscos

| Risco | Probabilidade | Mitigação |
|---|---|---|
| **ASTRAL nunca foi exercitado** neste projeto | média | roda por último; se falhar, a concatenação já é resultado completo |
| As 2 montagens de *O. minuta* podem ser ruins | média | conferir N50 e BUSCO em A4 e, se necessário, reportar a conclusão de gênero como provisória |
| `funannotate predict` já falhou aqui depois de 1,5 h | baixa (causa conhecida e corrigida) | `run_status.sh` e conferir o log cedo |
| Concatenação e coalescente discordarem | média | **não é falha, é resultado** — e seria a informação mais interessante da trilha A |
| Vizinho na máquina | constante | `nice 19` + cgroup já no wrapper |

---

## 8. O que eu NÃO vou fazer sem pedir de novo

- Anotação funcional pesada (eggNOG, InterProScan, antiSMASH, dbCAN) — são
  dezenas de horas e fazem sentido depois da estrutural, medindo ganho marginal
- Submissão a banco público
- Qualquer reanálise de SF104/SF118 além do B0
