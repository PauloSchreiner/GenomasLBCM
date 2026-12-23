# Guia para refazer este projeto você mesmo

**Escrito em:** 23/12/2026, nas últimas horas de servidor
**Para:** as semanas de recesso (só laptop) e o ano que vem (servidor de volta)

---

## Por que este documento existe

Você me disse que delegou demais e não aprendeu o que queria. Isso é verdade, e
é consequência de uma escolha razoável sob pressão de prazo — mas o conhecimento
ficou comigo, não com você. Este guia tenta transferir o que der.

**Este documento é o roteiro de REPRODUÇÃO.** Ele responde "como rodar e como
conferir se deu certo". Ele **não** explica como as ferramentas funcionam — isso
está em `docs/FERRAMENTAS_E_METODOS.md`, que responde "por que esta ferramenta
existe e o que ela está realmente calculando".

Se o seu objetivo é **entender**, comece por aquele e volte para este. Se o
objetivo é **rodar**, este basta e aquele vira consulta.

A estrutura aqui é: **o que você pode fazer agora, no laptop, sozinho** (Parte A) e
**como refazer tudo quando o servidor voltar** (Parte B). A Parte C lista onde eu
erraria de novo se fizesse tudo outra vez — leia antes de repetir meus passos.

O princípio que organiza tudo: **cada exercício da Parte A tem um número que eu já
obtive.** Você roda, compara, e sabe se entendeu. Sem isso, estudar vira leitura
passiva — exatamente o problema que queremos resolver.

---

## Parte 0 — O que foi salvo, e o que morre com o servidor

### Salvo (está no seu disco agora)

| | tamanho | o que permite |
|---|---|---|
| `kit_estudo/` | ~800 MB | refazer tudo **depois** da montagem e conferir cada número |
| `data/raw/` | 11 GB | refazer **desde a montagem** — é o único dado irrecuperável |
| `kit_estudo/paineis_genomas/` | ~230 MB | os 57 genomas de referência exatos dos painéis |
| repositório git | ~30 MB | scripts, documentos, painéis de marcadores, proveniência |

Dentro do `kit_estudo/`, o que mais importa:

- `filogenomica/<clado>/trimmed/aln/` — **2.300 alinhamentos aparados por clado**.
  É o ponto de partida para refazer supermatriz, árvores e concordância num laptop.
- `filogenomica/<clado>/orthologs/` — os ortólogos extraídos, antes do alinhamento.
- `anotacao_funcional/<amostra>/*.annotations.txt` — a tabela final de anotação.
- `go/` — as tabelas de Gene Ontology (382 mil pares em SF104).
- `logs/` — **94 arquivos de log**. São o registro de qual comando rodou, com quais
  parâmetros, e o que ele imprimiu. Vale mais que qualquer resumo meu.

### Morre com o servidor

| | por quê não foi salvo |
|---|---|
| bancos (110 GB): eggNOG, InterProScan, antiSMASH, Kraken2, funannotate | re-baixáveis pelo `setup.sh` |
| reads limpas e reduzidas (8 GB) | re-derivadas das brutas pelo `fastp` + `seqtk` |
| saídas intermediárias do BUSCO (1,1 GB) | re-derivadas, mas custam ~2 h de servidor |
| arquivos `.sqn` de submissão | regerados pelo `funannotate annotate` |

**Nada científico se perde.** O que se perde é tempo de recomputação.

### O que confere que a cópia está íntegra

```bash
md5sum -c provenance/md5_entradas_pipeline.txt
```

Faça isso **antes** de confiar nas reads. Uma cópia truncada por queda de VPN
abre normalmente — o `.gz` só acaba antes da hora.

---

## Parte A — As próximas semanas, só com o laptop

Oito exercícios, do mais barato ao mais caro. Cada um tem **o número que eu
obtive**. Se o seu bater, você reproduziu; se não bater, a diferença é o que vale
investigar.

### Antes de começar

Leia nesta ordem, sem tentar decorar:

1. **`docs/GLOSSARIO.md`** — deixe aberto ao lado de tudo. Organizado do básico ao
   específico, com o erro que cometi junto de cada definição.
2. **`docs/FERRAMENTAS_E_METODOS.md`** — **as ferramentas e os métodos**: o que
   cada uma faz, como funciona por dentro, e como ela engana. É o material de
   compreensão; os exercícios abaixo ficam muito mais úteis depois dele.
3. **`docs/TRILHA_DO_PROJETO.md`** — a história em ordem, fase por fase.
4. **`provenance/filogenomica/RELATORIO_LAB_FILOGENOMICA.html`** — o panorama dos
   resultados, no navegador.

Instale só o mínimo: `python3` com `numpy`, e (para os exercícios 6-8)
`mafft`, `clipkit` e `iqtree` — todos existem no `conda`/`pip` e rodam em laptop.

---

### Exercício 1 — Quantos genes não têm função?

**Pergunta:** qual fração das proteínas é "hypothetical protein"?

```bash
cd kit_estudo/anotacao_funcional/SF104
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="Product") k=i; next}
            {t++; if ($k ~ /[Hh]ypothetical/) h++}
            END{printf "%d de %d = %.1f%%\n", h, t, 100*h/t}' *.annotations.txt
```

**Meu resultado:** `2355 de 5544 = 42.5%`

**O que ensina:** a tabela de anotação é um TSV comum, e as perguntas mais úteis
sobre ela se respondem com `awk`. Antes da anotação funcional pesada esse número
era 76,7% — a comparação está em `provenance/anotacao/cobertura_funcional.tsv`.

---

### Exercício 2 — Por que a LSU não serve para nomear espécie

**Pergunta:** quantas espécies-tipo ficam acima de 95% de identidade com SF104?

```bash
cd provenance/identificacao_SF104_SF118     # a partir da raiz do repositorio
export LC_ALL=C     # sem isto o awk trunca os decimais em locale pt_BR
for M in ITS LSU SSU TEF1; do
  printf "%-5s " $M
  awk -F'\t' -v m=$M 'NR>1 && $4=="sim" && $14>=85 && $5>=95 {n++}
       END{printf "%d especies-tipo >=95%%\n", n+0}' SF104_identidade_$M.tsv
done
```

**Meu resultado:** `ITS 0`, `LSU 2`, `SSU 195`, `TEF1 0`

**O que ensina:** o marcador que todo mundo usa primeiro (D1/D2 da LSU) quase não
discrimina, e a SSU não discrimina nada — 195 espécies empatadas. É a razão de
todo o resto do projeto existir. Repare também na coluna 14 (`cob_relativa`): sem
filtrar por cobertura, comparações parciais entram como se fossem completas.

---

### Exercício 3 — Redesenhar uma árvore

```bash
python3 scripts/phylogenomics/plot_tree_svg.py \
  --treefile kit_estudo/filogenomica/debaryomycetaceae/trees/concord.cf.tree \
  --out /tmp/minha_arvore.svg \
  --titulo "SF104 — minha versao" \
  --destacar SAMPLE_SF104 --destaque-abaixo 50 --campo-destaque 3
xdg-open /tmp/minha_arvore.svg
```

**Meu resultado:** `24 folhas`, **13** nós destacados em laranja.

**O que ensina:** o `--campo-destaque 3` escolhe o gCF dentro do rótulo
`SH-aLRT / UFBoot / gCF / sCF`. Troque para `1` e nada fica destacado — porque o
SH-aLRT satura em 100. É a armadilha central do projeto, e dá para vê-la mudando
um número.

---

### Exercício 4 — O teste de politomia

```bash
cd kit_estudo/filogenomica/debaryomycetaceae/trees
python3 ../../../../scripts/phylogenomics/teste_politomia.py \
  --cf-stat concord.cf.stat --cf-branch concord.cf.branch \
  --out /tmp/politomia.tsv
```

**Meu resultado:** 21 ramos testados, **0 indistinguíveis de politomia**. O nó de
SF104 (`Isabelozyma gotoi + 3 outros`) tem gCF 20,59% e gDFP 64,98%.

> Os três comandos acima foram **testados hoje, a partir do kit**, antes de este
> guia ser commitado. Se algum não rodar para você, é o guia que está errado.

**O que ensina:** um teste pode rejeitar a hipótese nula e ainda assim não
resolver nada. Com 2.300 genes, "sinal estatisticamente não-nulo" é piso
baixíssimo — até o ramo de gCF 10,85% rejeita politomia. O número que informa é o
**gDFP**: dois terços dos genes nem formam um dos três arranjos.

---

### Exercício 5 — A régua de gênero que não separa

```bash
python3 scripts/phylogenomics/identidade_proteomas.py \
  --aln-dir kit_estudo/filogenomica/debaryomycetaceae/trimmed/aln \
  --out-matriz /tmp/matriz.tsv --out-pares /tmp/pares.tsv \
  --amostra SAMPLE_SF104
```

*(~10 min num laptop; são 2.300 alinhamentos × 276 pares)*

**Meu resultado:** mesmo gênero vai de **72,55%** a 95,21%; gêneros diferentes vão
até **72,70%**. As faixas se tocam, e o script avisa isso em voz alta.

**O que ensina:** o valor de uma régua depende de ela separar. Aqui *Hyphopichia*
é internamente mais diverso que a distância entre *Debaryomyces* e
*Schwanniomyces* — então "gênero novo" não é pergunta puramente empírica neste
grupo. É a conclusão mais importante do projeto sobre SF104, e sai de uma análise
que roda em laptop.

---

### Exercício 6 — Refazer a supermatriz e uma árvore pequena

```bash
# 1. supermatriz dos 2.300 genes (rápido)
python3 scripts/phylogenomics/concat_alignments.py \
  --aln-dir kit_estudo/filogenomica/debaryomycetaceae/trimmed/aln \
  --out-fasta /tmp/super.fa --out-particoes /tmp/particoes.txt

# 2. um SUBCONJUNTO, para a árvore caber no laptop
mkdir -p /tmp/sub && ls kit_estudo/filogenomica/debaryomycetaceae/trimmed/aln \
  | head -150 | while read g; do
      cp kit_estudo/filogenomica/debaryomycetaceae/trimmed/aln/$g /tmp/sub/; done
python3 scripts/phylogenomics/concat_alignments.py \
  --aln-dir /tmp/sub --out-fasta /tmp/sub.fa --out-particoes /tmp/sub.part.txt

# 3. a árvore
iqtree3 -s /tmp/sub.fa -m LG+F+G4 -B 1000 --alrt 1000 -T 4 --prefix /tmp/sub
```

**Meu resultado na matriz cheia:** 24 táxons, **1.380.993 colunas**.
Com 150 genes dá ~90 mil colunas e a árvore sai em minutos.

**O que esperar:** com 150 genes o clado `(SF104, Isabelozyma)` provavelmente
ainda aparece, mas com suporte menor. **Compare com
`trees/concat.treefile`** — se a topologia bater com um décimo dos genes, isso
diz algo sobre quanto sinal havia de sobra.

---

### Exercício 7 — Ranquear genes por sinal

```bash
python3 scripts/phylogenomics/ranqueia_genes.py \
  --genetrees kit_estudo/filogenomica/debaryomycetaceae/trees/genetrees.treefile \
  --particoes kit_estudo/filogenomica/debaryomycetaceae/trees/genetrees.best_model.nex \
  --out /tmp/ranking.tsv --top 600 --out-top /tmp/top600.txt
```

**Meu resultado:** 2.300 genes, treeness de **0,067 a 0,546**, mediana 0,216; o
corte dos 600 melhores fica em 0,237.

**O que ensina:** `treeness` é ramos internos sobre ramos totais — mede se a
divergência do gene está onde informa topologia. E o resultado contraintuitivo
que medi: usar só os 600 melhores **baixou** o gCF de 20,6% para 16,4%. Selecionar
por treeness não melhora concordância naquele nó.

---

### Exercício 8 — A pipeline inteira, no conjunto de teste

Este é o exercício que mais ensina sobre a **mecânica**, e roda em minutos:

```bash
# o conjunto de teste tem 15 MB e já está no repositório
ls -la data/raw/test_sample_*.fastq.gz

GENOMASLBCM_SAMPLES=samples_test.tsv snakemake -s workflow/snakefile \
  --configfile config.yaml --cores 4 --use-apptainer -n     # -n = simulação
```

Comece com `-n` (dry-run) e **leia a lista de jobs**. Depois tire o `-n`.

**O que ensina:** como o Snakemake decide o que rodar (comparando datas de
arquivo), o que é uma regra, e por que `--rerun-triggers mtime` existe. E a
armadilha que me pegou duas vezes: **uma etapa que o Snakemake julga pronta não
tem suas entradas construídas** — se faltar uma entrada de uma etapa já
considerada concluída, ela é silenciosamente ignorada. Veja o comentário em
`workflow/snakefile`, na regra `anotacao_funcional_pesada`.

---

## Parte B — Ano que vem, com o servidor

### Ordem recomendada, e por quê

Não repita minha ordem cronológica — ela foi ditada por descobertas, não por
lógica. Esta é a ordem que eu seguiria sabendo o que sei:

| # | Etapa | Custo | Por que aqui |
|---|---|---|---|
| 1 | `setup.sh` — baixar bancos | ~6 h, 110 GB | tudo depende |
| 2 | **Verificação de identidade** das amostras | minutos | **antes de qualquer análise** — foi o que descobriu os dois tubos trocados |
| 3 | QC + montagem + BUSCO | ~4 h | |
| 4 | Descontaminação por contig | ~1 h | antes de anotar, senão anota bactéria |
| 5 | Marcadores contra material-tipo | ~2 h | resposta taxonômica barata e cedo |
| 6 | Anotação estrutural | ~6 h | |
| 7 | Filogenômica | ~8 h por clado | |
| 8 | Anotação funcional pesada | ~10 h | |

**A etapa 2 é a mais importante e a mais barata.** Eu a fiz tarde, e por isso
montei e anotei duas amostras que não eram o organismo pretendido.

### Checkpoints — compare com os meus números

| Etapa | O que conferir | Meu valor |
|---|---|---|
| montagem SF104 | contigs, N50, BUSCO | 33 contigs, N50 1,33 Mb, 99,3% |
| descontaminação SF118 | bases removidas | 1,36 Mb de bactéria |
| marcadores SF104 | ITS vs tipo | máx. 93,33%, zero ≥95% |
| filogenomia SF118 | gCF do nó da amostra | 94,7% |
| filogenomia SF104 | gCF do nó da amostra | 16–21% |
| anotação SF104 | hipotéticas | 76,7% → 42,5% |
| GO SF104 | proteínas com GO | 3.665 |

Se um número seu divergir muito, **não assuma que errou**: versões de banco mudam
(o eggNOG 5.0.2 é de uma data; o dbCAN 14.0 também). Divergência pequena é
esperada; divergência grande merece investigação.

### As armadilhas que vão te morder

Estão todas na tabela "Os erros, reunidos" em `docs/TRILHA_DO_PROJETO.md`, mas
estas cinco são as que custam horas:

1. **`APPTAINER_UNSQUASH`** — obrigatório para ferramenta em Java (o BUSCO trava
   lendo o JDK), e tem de ficar **desligado** quando há muitas chamadas pequenas.
2. **Python dentro de container** — o bloco `shell:` roda *dentro* do container, e
   os containers do blast, emboss e iqtree **não têm Python**. Regra que chama
   script precisa ser **sem** `container:`.
3. **`git pull` no servidor aborta** se um script foi enviado por `scp` antes de
   ser commitado. Apague a cópia não-rastreada primeiro.
4. **funannotate ignora o `-o`** e deriva a saída da localização do GFF, enquanto
   imprime "completed successfully".
5. **Verifique processo, não log.** Eu dei por abortado um InterProScan que
   rodava, e por terminada uma corrida que estava no meio. Ordem certa: `pgrep`,
   `mtime` do arquivo, arquivo de status, e **só então** conteúdo.

### Sobre os painéis

`provenance/filogenomica/manifesto_paineis.tsv` tem, para cada um dos 57 genomas:
md5 do conteúdo, contagem de contigs e bases, e o acesso da primeira sequência.
**24 dos 57 têm o acesso de montagem (GCA/GCF) resolvido**; para os outros, cole o
prefixo WGS do `primeiro_acesso_seq` (por exemplo `PPLF02`) na busca do NCBI.

Os arquivos exatos estão em `kit_estudo/paineis_genomas/`, então você não precisa
re-baixar — e o md5 confere que são os mesmos.

> **Uma pasta ficou fora do manifesto:** `clade1/ref_genomes/`, com genomas de
> basidiomiceto. É sobra de antes do diagnóstico de identidade, quando se
> supunha que SF072 e SF109 eram basidiomicetos. **Não entra em nenhum
> resultado** — ficou de fora porque a subpasta se chama `ref_genomes` e não
> `genomes`. Os arquivos vieram no kit mesmo assim.

> **Era uma lacuna real:** eu montei os painéis sem registrar os acessos, e só
> percebi hoje, com o servidor prestes a sair. Se não tivesse gerado o manifesto,
> `REF_Isabelozyma_heimii` seria um nome sem procedência — e *Isabelozyma* tem
> mais de uma montagem no NCBI.

---

## Parte C — O que eu faria diferente

Honestamente, e em ordem de quanto custaria menos:

**1. Verificar identidade das amostras ANTES de montar.** Montei e anotei SF072 e
SF109 antes de descobrir que não eram os organismos barcodeados. Custou dias.

**2. Ter expectativa quantitativa antes de olhar qualquer resultado.** Quase todos
os meus erros foram pegos assim, e os que não foram pegos passaram porque eu não
tinha um número esperado. "O filtro removeu zero contigs" só vira suspeita se você
esperava que removesse alguns.

**3. Controle positivo e negativo em todo teste.** O teste de código genético não
discriminava nada — zero em todas as amostras, inclusive no controle positivo. Foi
o controle que pegou. A via de metanol só significou algo contra os dois controles
negativos.

**4. Não trocar duas coisas ao mesmo tempo.** No teste do modelo C20 eu quase
atribuí ao modelo um efeito que era de perda de poder — só não aconteceu porque
rodei um braço de controle. E na injeção de GO eu *de fato* caí nisso: corrigi um
parâmetro que já estava certo porque o sintoma não mudou, sem saber que outro bug
produzia o mesmo sintoma.

**5. Ler o código-fonte da ferramenta mais cedo.** Afirmei três vezes que o
funannotate "não emite GO" antes de abrir o fonte. Para as fontes automáticas era
verdade; para injeção manual era falso. A diferença foram cinco minutos de `grep`
que eu adiei porque "limitação da ferramenta" explicava o sintoma.

**6. Registrar procedência no momento em que o arquivo entra**, não depois. O
manifesto dos painéis foi feito no último dia de servidor. Se a VPN tivesse caído
hoje, 33 genomas ficariam sem procedência.

---

## O que ainda não foi feito

Para você decidir se vale, ano que vem:

| | custo | por que importa |
|---|---|---|
| **Secretoma** (`docs/PLANO_SECRETOMA.md`) | ~1 dia | cruzamento secretoma ∩ CAZymes é o achado funcional mais interessante possível; os CAZymes já estão prontos |
| **Comparar com as referências** | ~3 dias | "SF104 tem 146 CAZymes" só significa algo contra um número de referência anotado pelo mesmo método |
| **Primers diagnósticos de ITS** | ~1 dia in silico | é o bloqueador real de publicação do R0003 |
| **Sanger de ITS** em SF090/SF118/SF119 | ~R$ 150 | o teste de bancada mais barato e de maior consequência: diz se são o mesmo isolado |
| **Dados fisiológicos** | semanas de bancada | nenhum dos três tem caracterização nenhuma |

E as duas decisões taxonômicas que **só o seu orientador resolve**, e que travam
qualquer publicação: se SF104 vira gênero novo ou *Isabelozyma* ampliado, e se
SF118 é *Taiozyma* ou *Wickerhamomyces*.
