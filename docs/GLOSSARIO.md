# Glossário — os termos usados nos documentos deste projeto

Para ler junto com `TRILHA_DO_PROJETO.md`. Cada termo traz, quando faz sentido,
**onde ele aparece** no projeto e **o erro associado**, porque vários destes
termos só ficaram claros para mim depois de eu usar errado.

Ordem: dos conceitos mais básicos para os mais específicos, não alfabética.
Quem quiser alfabética, use `Ctrl+F`.

---

## 1. Montagem e genes

**Contig** — um pedaço contínuo de sequência que o montador conseguiu reconstruir
a partir das reads. Um genoma de levedura montado só com Illumina sai em dezenas
ou centenas de contigs, não em cromossomos inteiros.

**Scaffold** — contigs unidos por estimativa de distância, com os vãos
preenchidos por `N` (base desconhecida). Os `n` em corridas longas são esses vãos,
e **não** devem ser contados como divergência.

**N50** — metade das bases da montagem está em contigs deste tamanho ou maior.
É a medida usual de "quão fragmentada" está a montagem. N50 alto = menos pedaços.

**Cobertura** — quantas vezes, em média, cada base foi lida. Atenção: o `cov_`
no nome dos contigs do SPAdes é **cobertura de k-mero sobre as reads reduzidas**,
não cobertura de base. Confundir os dois me fez pôr um teto de 200× numa amostra
de cobertura real 210×, descartando metade dos dados.

**k-mero** — subsequência de comprimento fixo *k* (aqui, 21 ou 31). Montadores e
classificadores trabalham com k-meros em vez da sequência inteira porque é mais
rápido comparar.

**Proteoma** — o conjunto de todas as proteínas que o genoma codifica, previsto
pela anotação.

---

## 2. Ortólogos e BUSCO

**Ortólogo** — o "mesmo gene" em duas espécies diferentes, descendente de um gene
único no ancestral comum. É o que permite comparar espécies gene a gene.

**Cópia única** — gene que aparece **uma vez só** no genoma. São os úteis para
filogenia: se houvesse duas cópias, não se saberia qual comparar com qual.

**BUSCO** — ferramenta que procura um conjunto de genes que *deveriam* existir em
cópia única em todo o grupo (aqui, `saccharomycetes_odb12`, leveduras).
Devolve quatro números:

| | significa |
|---|---|
| **C** | completude — quantos dos genes esperados foram achados |
| **S** | achados em cópia única |
| **D** | **duplicados** — achados em mais de uma cópia |
| **F** | fragmentados |
| **M** | ausentes |

**Por que o `D` importa neste projeto:** genoma contaminado (duas espécies
misturadas) ou híbrido tem muitos genes em cópia dupla. Usei o `D` como
**sentinela**: nas três amostras ele ficou em 0,1%, descartando contaminação e
alodiploidia.

**Alodiploidia** — ter dois conjuntos cromossômicos vindos de **espécies
diferentes** (resultado de hibridação). Infla o `D` do BUSCO.

---

## 3. Alinhamento

**Alinhamento** — pôr duas ou mais sequências lado a lado inserindo lacunas, de
modo que posições correspondentes fiquem na mesma coluna.

**Gap** (lacuna) — o `-` no alinhamento. Representa **ausência de informação**
naquela posição, não diferença. Contar gap como divergência mistura inserção/
deleção com substituição — erro que inflou nossa divergência em uma ordem de
grandeza até eu separar as duas contagens.

**MAFFT** — o alinhador usado. Faz alinhamento **global**: tenta alinhar as
sequências inteiras de ponta a ponta.

**Alinhamento semi-global** (`needle` do EMBOSS, com `-endweight N`) — não pune
sobra nas pontas. É o correto quando uma sequência curta (uma referência de ITS)
tem de ser comparada dentro de outra longa (nosso contig). Com MAFFT global o
mesmo par deu **30,01%** onde o valor real é **99,45%**, porque ele fragmentou a
referência curta em vez de encaixá-la.

**ClipKIT / trimagem** — remove colunas pouco informativas do alinhamento
(muito gap, por exemplo). O modo `smart-gap` escolhe o limiar a partir da
distribuição do próprio alinhamento, em vez de um corte fixo que seria arbitrário
entre marcadores de conservação muito diferente.

**Saturação** — quando duas sequências divergiram tanto que cada posição já mudou
várias vezes, e as mudanças antigas foram apagadas pelas novas. Sequência
saturada parece aleatória e **perde** informação filogenética, mesmo tendo muita
diferença.

---

## 4. Marcadores taxonômicos

**Material-tipo** — a cepa de referência que define oficialmente uma espécie
quando ela foi descrita. Comparar contra material-tipo é o único jeito de dizer
"é a espécie X" com rigor. No GenBank: filtro `sequence_from_type[filter]`.

**rDNA** — a região do genoma que codifica os RNAs do ribossomo, organizada em
arranjo repetido: `18S — ITS1 — 5.8S — ITS2 — 28S`.

**SSU / 18S** — subunidade pequena do rRNA. Muito conservada: no nosso painel,
**195 espécies-tipo** ficaram acima de 95% de identidade com SF104. **Não serve
para distinguir espécie.**

**LSU / 28S** — subunidade grande. A região **D1/D2** (os ~600 nt iniciais) é o
padrão em taxonomia de leveduras. Mais resolutiva que a SSU, ainda insuficiente:
22 e 35 espécies de *Ogataea* ficaram dentro de 98%.

**ITS** (*internal transcribed spacer*) — os espaçadores entre 18S e 28S.
Evoluem rápido, e por isso são o marcador que **de fato** discrimina espécie de
levedura. Limiar usual de conspecificidade: ~98,4%.

**TEF1** — fator de alongamento da tradução 1-α. Gene **codificante** (de
proteína), não rDNA. Costuma resolver melhor que o rDNA, e foi o marcador que
apontou *Metahyphopichia* para SF104.

**barrnap** — programa que localiza genes de rRNA num genoma por modelos de
covariância. Devolve as coordenadas. Atenção: a versão 1.10.6 tem modelos fúngicos
só para `5S`, `SSU_rRNA_eukarya` e `LSU_rRNA_eukarya` — **não existe modelo de
5.8S**, então a ausência dessa predição não significa nada.

---

## 5. Árvores — o vocabulário básico

**Clado** — um ramo da árvore: um ancestral e todos os seus descendentes.

**Monofilético** — um grupo que é um clado de verdade (contém o ancestral e
*todos* os descendentes). É o que um gênero *deveria* ser.

**Parafilético** — grupo que exclui parte da descendência. Acontece quando uma
espécie nova cai "dentro" de um gênero descrito: o gênero, como estava definido,
deixa de ser válido.

**Grupo-irmão** — o ramo vizinho imediato na árvore. "SF104 é grupo-irmão de
*Isabelozyma*" significa: fica **ao lado** do gênero, não dentro.

**Grupo externo / outgroup** — táxon sabidamente **fora** do grupo de interesse,
incluído para dar a raiz. Uma árvore estimada não tem raiz sozinha: sabe-se quem
é parente de quem, não quem veio antes.

**Enraizamento** — definir onde está a base da árvore, usando o outgroup. Usamos
**dois** outgroups em vez de um, porque um único outgroup distante atrai
artificialmente o ramo mais divergente do grupo de interesse.

**Newick** — o formato de texto das árvores: parênteses aninhados, com o rótulo
de suporte após cada `)` e o comprimento após `:`. Dá para ler a olho, mas é mais
rápido colar no [iTOL](https://itol.embl.de/upload.cgi).

**Comprimento de ramo** — medido em **substituições por sítio**: quanta mudança
molecular acumulou. **Não é tempo** — linhagem rápida tem ramo longo sem ser
antiga.

**Distância raiz-até-ponta** — soma dos comprimentos da raiz até uma folha. É a
medida **válida** para comparar taxa de evolução entre táxons.

> **O erro que cometi aqui.** Comparei o ramo de SF104 (0,2484, que parte de um nó
> profundo) com o raminho terminal de *Isabelozyma heimii* (0,0302, que parte da
> coroa do gênero) e concluí que SF104 era "8,5× mais divergente". São trechos de
> **profundidades diferentes** — não se comparam. Pela distância raiz-até-ponta,
> SF104 mede 0,7781, o **menor** da vizinhança. Era o oposto.

**Atração de ramo longo** — artefato em que dois ramos muito longos são agrupados
pelo método só por serem longos, e não por parentesco. É a razão de se preocupar
com ramo longo; aqui a preocupação caiu junto com o erro acima.

---

## 6. Como se mede confiança numa árvore

**Bootstrap / UFBoot** — reamostra as colunas do alinhamento milhares de vezes e
pergunta: em que fração das reamostragens este ramo reaparece?

**SH-aLRT** — teste estatístico diferente, que compara o ramo contra o seu
colapso (contra ele ter comprimento zero).

> **A armadilha central do projeto.** Os dois respondem *"os dados que usei bastam
> para estimar este ramo com precisão?"* — e **nenhum** responde *"os genes
> concordam entre si?"*. Numa matriz de 1,38 milhão de colunas o bootstrap
> **satura em 100 sempre**, inclusive sobre sinal conflitante. Tivemos nós com
> **100/100 de bootstrap e gCF de 23,9%**.

**Árvore de gene × árvore de espécies** — a árvore de espécies é a história real
dos organismos, e é uma só. A árvore de gene é a história de **um** gene. Elas
não precisam coincidir.

**ILS** (*incomplete lineage sorting*) — a razão mais comum de não coincidirem:
numa população ancestral circulam várias versões de cada gene, e qual versão cada
espécie leva na divergência é em parte sorteio. **Não é erro** — é fenômeno real
e previsto. Quanto mais curto o intervalo entre duas divergências, mais ILS.

**gCF** (*gene concordance factor*) — a porcentagem das árvores de gene que
recuperam aquele ramo, entre as que têm informação para opinar. `gCF = 94,7%`:
quase todos os genes enxergam. `gCF = 20,6%`: um em cada cinco.

**gDF1 / gDF2** — a porcentagem de genes que apoia cada uma das **duas**
topologias alternativas. Sob ILS puro as duas devem ser **iguais**; assimetria
sugere algo além de ILS (introgressão, erro de estimativa, violação de modelo).

**gDFP** — a porcentagem de genes em que os táxons do ramo **nem sequer formam**
um dos três arranjos possíveis. Quando o gDFP é de 60–65%, a maioria dos genes
está fora da disputa, e qualquer teste entre as três alternativas decide só o
terço restante. **É o número que mais informa sobre por que um nó não resolve.**

**sCF** (*site concordance factor*) — mesma ideia contando **colunas** do
alinhamento em vez de árvores inteiras. O piso é **~33%**, não 0: com três
topologias possíveis, o acaso já entrega um terço. Por isso `sCF = 37%` é
praticamente ruído e `sCF = 87%` é sinal forte.

**Politomia** — nó de onde saem **três ou mais** ramos em vez de dois.
- **dura**: a divisão em três realmente foi simultânea (improvável)
- **branda**: houve uma ordem, mas **não conseguimos determiná-la**

**Treeness** — soma dos ramos **internos** dividida pela soma de **todos** os
ramos de uma árvore de gene. Ramo interno carrega informação sobre agrupamento;
ramo terminal, não. Treeness alto = a divergência do gene está onde ela informa
topologia. Usei para ranquear genes.

---

## 7. Métodos de construir a árvore

**Supermatriz / concatenação** — cola os alinhamentos de todos os genes lado a
lado, formando uma matriz gigante, e estima **uma** árvore. Poderoso, mas assume
que todos os genes compartilham a mesma história — premissa falsa quando há muito
ILS. E soma o **viés sistemático** junto com o sinal.

**Partição** — tratar cada gene como um bloco com taxa de evolução própria. Mais
rigoroso e **muito** mais caro: com 2.295 partições estourou 24 GB e foi morto
pelo OOM killer, depois de já ter concluído a busca. Por isso rodamos sem
particionar.

**Coalescência / ASTRAL** — estima uma árvore **por gene** e depois busca a
árvore de espécies mais compatível com aquele conjunto. Construída **sobre** o
modelo de ILS, então trata a discordância como dado, não como ruído.

> **Por que rodar os dois:** eles têm premissas diferentes. Quando concordam, a
> conclusão é muito mais sólida. Quando discordam, a divergência aponta onde o
> sinal é fraco.

**Modelo de substituição** — o modelo estatístico de como aminoácidos trocam.
Notação:

| peça | significa |
|---|---|
| `LG` | matriz de taxas de troca entre aminoácidos |
| `+F` | frequências de aminoácido estimadas dos próprios dados |
| `+G` / `+G4` | taxa variável entre sítios, em 4 categorias |
| `+C20` / `+C60` | **mistura** de 20 ou 60 perfis de composição por sítio |

**Heterogeneidade entre sítios** — o fato de que posições diferentes de uma
proteína preferem aminoácidos diferentes. `LG+F+G4` **ignora** isso (usa uma só
composição para tudo); `+C20`/`+C60` modelam. Importa em divergência profunda, e
ignorar causa justamente atração de ramo longo.

**PMSF** — forma viável de rodar `+C20`/`+C60`: calcula as frequências por sítio
a partir de uma árvore-guia e depois usa essa aproximação, em vez da mistura
completa. Mesmo assim, sobre 1,38 M de colunas o IQ-TREE exigiu **85 GB** numa
máquina de 91 GB — por isso rodamos sobre um subconjunto de genes.

---

## 8. Testar hipóteses de topologia

**Teste AU** (*approximately unbiased*) — compara topologias **dadas** e devolve,
para cada uma, a probabilidade de ela ser a melhor. Responde *"quais posições eu
consigo **rejeitar**?"* — publicável mesmo quando o nó não está resolvido.

**p-AU** — o valor-p de cada topologia. Abaixo de 0,05 = **excluída**. As que
ficam acima formam o **conjunto de confiança de 95%**.

**deltaL** — diferença de log-verossimilhança em relação à melhor topologia.
Quanto maior, pior a hipótese.

**Conjunto de confiança** — as topologias que os dados **não** conseguem excluir.
Se só uma ficar dentro, a posição está resolvida.

---

## 9. Identidade e delimitação

**Identidade** — porcentagem de posições iguais entre duas sequências alinhadas.

**pid sem gap × pid com gap** — a primeira ignora colunas com lacuna; a segunda
as conta como diferença. Reportamos a primeira, pelo motivo da seção 3.

**Cobertura relativa** — que fração do **máximo possível** da referência foi
coberta. Um limiar absoluto de cobertura rotulou errado 28 de 35 comparações de
TEF1, porque referências de comprimentos diferentes não podem ser julgadas pelo
mesmo número absoluto.

**AAI / identidade de proteomas** — identidade média de aminoácidos entre dois
proteomas. Serve para delimitação acima do nível de espécie.

> **Por que não importamos um limiar da literatura:** os valores publicados são
> calculados sobre proteoma inteiro por melhor-acerto-recíproco, e nós usamos
> ortólogos BUSCO (conservados por construção, identidade sistematicamente mais
> alta). Em vez disso **calibramos por dentro**: medimos a identidade dentro de
> gêneros que já têm várias espécies no painel, e comparamos SF104 com essa régua.
> Resultado: a régua **não separa** — *Hyphopichia* abriga internamente mais
> divergência (72,55%) do que separa *Debaryomyces* de *Schwanniomyces* (72,70%).

**ANI** — o equivalente em nucleotídeo (*average nucleotide identity*). Usado
antes no projeto, para o *Ogataea*.

---

## 10. Infraestrutura

**Snakemake** — o orquestrador da pipeline. Decide o que precisa rodar olhando
quais arquivos existem e quais estão mais velhos que suas entradas.

**Regra** — uma etapa da pipeline, com entradas, saídas e comando.

**`--rerun-triggers mtime`** — manda o Snakemake decidir o que refazer **só** por
data de modificação, ignorando mudanças de código e parâmetro.

**`ancient()`** — marca uma entrada para que sua data **não** force o refazimento.
> **Armadilha medida neste projeto:** no Snakemake 9.24.0, marcar o portão de
> validação como `ancient()` fez o BUSCO **que faltava não ser construído** — o
> dry-run dava a corrida por completa. Trocaria 2 h de recálculo por um painel
> silenciosamente incompleto. Revertido.

**Container / Apptainer** — ambiente isolado com a ferramenta e suas dependências,
para a análise ser reproduzível. `docker://quay.io/biocontainers/...`
> **Armadilha:** o bloco `shell:` de uma regra roda **dentro** do container, e os
> containers do blast, emboss e iqtree **não têm Python**. Chamada a script
> precisa de uma regra **sem** `container:`.

**`APPTAINER_UNSQUASH`** — obrigatório para ferramenta em Java (BUSCO trava lendo
o JDK via squashfuse), e tem de ficar **desligado** quando há muitas chamadas
pequenas, senão cada uma re-extrai a imagem inteira.

**Kraken2** — classificador taxonômico por k-mero, usado na descontaminação.
> **Armadilha:** classificar contig pela fração de **todos** os k-meros não
> funciona (94% ficam sem classificação) — tem de ser pela fração dos
> **classificados**, e excluindo os nós ancestrais (`root`, `cellular organisms`,
> `Eukaryota`), senão um contig de *E. coli* escapa.

---

## 11. Onde cada termo aparece

| Se você está lendo… | precisa das seções |
|---|---|
| `DIAGNOSTICO_IDENTIDADE_AMOSTRAS.md` | 1, 4, 9 |
| `ANALISE_OGATAEA_R0003.md` | 4, 9 |
| `identificacao_SF104_SF118/MARCADORES_SSU_TEF1.md` | 3, 4, 9 |
| `filogenomica/SF118_TAIOZYMA.md` | 2, 5, 6 |
| `filogenomica/SF104_POSICAO_24TAXONS.md` | 5, 6, 7 |
| `filogenomica/TESTE_AU_SF104.md` | 6, 8 |
| `filogenomica/MODELO_E_SUBCONJUNTO.md` | 6, 7, 8 |
| `filogenomica/IDENTIDADE_PROTEOMAS.md` | 9 |
| `HIPOTESE_HIBRIDO_SF072.md` | 1, 2, 9 |
| `RELATORIO_REPRODUTIBILIDADE.md` | 10 |
