# Sequenciamento e montagem de quatro leveduras selvagens — relatório de andamento

**Projeto:** caracterização genômica de quatro isolados de levedura de espécies
presumivelmente inéditas
**Laboratório:** Biologia Computacional e Molecular (LBCM) — UFRGS
**Data deste relatório:** 30 de novembro de 2026 (atualizado)

---

## 1. Objetivo

Montar e caracterizar os genomas de quatro leveduras selvagens isoladas pelo
laboratório, com vista à descrição formal das espécies. Os quatro isolados não
possuem genoma de referência publicado, e não há dados de RNA-seq — apenas
sequenciamento de DNA em plataforma Illumina (leituras curtas, pareadas).

Essa combinação define as escolhas metodológicas: a montagem é necessariamente
*de novo*, e não existem valores esperados de tamanho de genoma para servir de
parâmetro de qualidade. Boa parte do trabalho consistiu justamente em construir
formas de julgar a montagem sem ter uma referência com que compará-la.

## 2. Material

Posição taxonômica preliminar dos isolados, baseada apenas na região D1/D2:

| Isolado | Ordem | Família (preliminar) |
|---|---|---|
| SF104 | Saccharomycetales | Metschnikowiaceae |
| SF118 | Phaffomycetales | Wickerhamomycetaceae |
| SF072 | Tremellales | *cf. Papiliotrema* |
| SF109 | Kriegeriales | *cf. Colacogloea* |

Dois isolados são ascomicetos (SF104, SF118) e dois são basidiomicetos
(SF072, SF109), em linhagens bastante distantes entre si. Os dois últimos têm
atribuição ainda provisória, indicada pelo "cf.".

## 2b. Achado crítico: dois dos quatro isolados não correspondem ao material pretendido

Esta é a informação mais importante deste relatório.

A análise verificou se cada montagem contém a sequência D1/D2 que o laboratório
havia obtido por Sanger para aquele isolado — o marcador sobre o qual toda a
atribuição taxonômica do projeto foi feita. Resultado:

| Isolado | Atribuição por Sanger | Organismo sequenciado | Situação |
|---|---|---|---|
| **SF104** | Metschnikowiaceae | **o mesmo** (100% idêntico) | **válido** |
| **SF118** | Wickerhamomycetaceae | **o mesmo** (100% idêntico) | **válido** |
| SF072 | cf. *Papiliotrema* | o mesmo organismo do SF118 | inválido |
| SF109 | cf. *Colacogloea* | *Ogataea* sp., espécie já descrita | inválido |

**Os dois basidiomicetos pretendidos estão ausentes dos dados.** Ambos foram
substituídos por leveduras ascomicetas.

### Causa mais provável

Sobrecrescimento por contaminante de crescimento rápido, e não troca de tubos.
*Papiliotrema* e *Colacogloea* são leveduras basidiomicetas de crescimento
notoriamente lento; os dois substitutos são ascomicetos de crescimento rápido,
um deles uma *Ogataea* metilotrófica, perfil clássico de contaminante de
laboratório. Numa cultura não inteiramente pura, o ascomiceto domina a biomassa
até a extração de DNA. A hipótese explica os dois casos simultaneamente.

### Por que isso foi detectado, e não passou

A verificação de identidade de amostra foi incorporada à análise justamente
porque uma troca ou sobrecrescimento **não produz erro algum**: as montagens dos
dois isolados problemáticos saíram de alta qualidade — 99% de completude gênica
quando avaliadas contra o grupo taxonômico correto. Sem essa checagem, duas
espécies erradas teriam seguido para descrição formal.

Três linhas independentes de evidência convergem: a sequência marcadora não
corresponde; a completude gênica é catastrófica contra o grupo esperado e
excelente contra o oposto; e a comparação genoma-inteiro mostra que SF072 e
SF118 são o mesmo organismo.

### Consequência

O material disponível para descrição de espécie reduz-se de quatro para **dois**
genomas. A recuperação de SF072 e SF109 depende de trabalho de bancada —
re-estriar as culturas originais e caracterizar colônias individuais — e não de
reprocessamento dos dados, que não pode recuperar um organismo que não foi
sequenciado.

O registro técnico completo acompanha o código.

## 3. Qualidade dos dados recebidos

O sequenciamento foi entregue e **verificado**. Todos os oito arquivos conferem
com os checksums fornecidos pelo laboratório de sequenciamento, o que descarta
corrupção no transporte dos dados.

| Isolado | Leituras | Qualidade (Q30) | Cobertura estimada |
|---|---|---|---|
| SF072 | 18,9 milhões | 94,5% | ~200× |
| SF104 | 16,6 milhões | 94,3% | ~180× |
| SF109 | 20,0 milhões | 94,8% | ~210× |
| SF118 | 17,0 milhões | 94,6% | ~180× |

A qualidade é boa e a profundidade é alta — bem acima do necessário para
montagem com leituras curtas, que costuma saturar entre 100× e 150×. As
coberturas acima são provisórias, pois assumem um genoma de 14 Mb; o valor real
está sendo medido (ver seção 5).

## 4. O que foi construído

A análise roda sobre uma pipeline automatizada, desenvolvida no laboratório, que
executa a sequência completa de processamento sem intervenção manual: limpeza
das leituras, remoção de eventual contaminação humana, montagem, polimento,
triagem de contaminação, e três formas independentes de avaliar o resultado.

Duas características merecem destaque para fins de publicação:

**Reprodutibilidade.** Cada ferramenta roda numa versão fixada e isolada do
sistema operacional, de modo que a análise produz o mesmo resultado em outra
máquina e em outro momento. Cada execução arquiva automaticamente os parâmetros
usados, e há um relatório de proveniência gerado a partir do estado real da
análise — não redigido à mão — cobrindo ambiente, versões, parâmetros e
checksums dos dados de entrada.

**Avaliação sem referência.** Como não há genoma de comparação, a pipeline
estima o tamanho do genoma, o grau de heterozigose e a ploidia diretamente das
leituras, por análise de k-meros, de forma independente da montagem. Isso
fornece o parâmetro que normalmente viria de uma referência, e permite dizer se
a montagem tem o tamanho esperado, se está incompleta, ou se duplicou
haplótipos.

## 5. Situação atual

### Caracterização dos genomas — concluída

A etapa de estimativa do genoma por análise de k-meros foi concluída para os
quatro isolados. Como não há genoma de referência para comparar, essa medida é o
que fornece o parâmetro de qualidade que normalmente viria de uma referência.

| Isolado | Tamanho do genoma | Heterozigose | Confiabilidade do modelo |
|---|---|---|---|
| SF104 | 14,4 Mb | 0,007% | 98,7% |
| SF118 | 13,7 Mb | 0,011% | 98,0% |
| SF072 | 13,0 Mb | 0,015% | 98,3% |
| SF109 | 15,6 Mb | 0,056% | 94,3% |

Os quatro modelos são confiáveis — a qualidade de ajuste ficou entre 94% e 99%,
e a taxa de erro estimada entre 0,19% e 0,32%, valores típicos de Illumina de
boa qualidade. Os tamanhos são compatíveis com leveduras.

**O achado de maior consequência prática: a heterozigose é praticamente nula.**
Os quatro isolados são haploides ou homozigotos completos. Isso elimina um risco
que havia sido previsto: não haverá duplicação de haplótipos na montagem, de
modo que uma etapa corretiva adicional se tornou desnecessária.

Vale uma ressalva técnica: a estimativa por k-meros tende a **subestimar** o
tamanho real, porque exclui a fração repetitiva que o modelo não consegue
descrever. Os valores acima devem ser lidos como limite inferior, e a comparação
com o tamanho da montagem servirá para verificar isso.

### Montagem — concluída

As quatro montagens foram realizadas. Com o tamanho do genoma medido por
k-meros, a profundidade de sequenciamento foi reduzida de 173–217× para cerca
de 100×, patamar padrão para leituras curtas — o que praticamente dividiu pela
metade o tempo de processamento sem perda de qualidade.

Resultados dos **dois isolados válidos**:

| | SF104 | SF118 |
|---|---|---|
| Tamanho da montagem | 13,2 Mb | 12,2 Mb |
| Fragmentos (contigs) | **33** | 419 |
| N50 | **1,33 Mb** | 286 kb |
| Completude gênica (BUSCO) | **99,3%** | **98,9%** |
| Acurácia por base (QV) | 55,8 | 44,6 |
| Contaminação bacteriana | 0,01% | 10,2% |

O **SF104 é um resultado notável**: 33 fragmentos com N50 de 1,33 Mb a partir de
leituras curtas aproxima-se de escala cromossômica, e a montagem está
essencialmente livre de contaminação. O SF118 tem qualidade gênica equivalente,
porém mais fragmentado e com contaminação bacteriana que precisa ser removida
antes da submissão a bancos públicos.

Ambos foram confirmados como homozigotos, conforme previsto pela análise de
k-meros, o que dispensou uma etapa corretiva.

## 6. Achados relevantes até aqui

**Correção de atribuição taxonômica na configuração.** Dois dos quatro isolados
estavam configurados para avaliação de completude gênica contra o grupo
taxonômico errado — SF072 e SF118 estavam invertidos entre ascomicetos e
basidiomicetos. Isso produziria uma medida de completude artificialmente baixa
em metade das amostras, que seria interpretada como montagem de má qualidade.
Corrigido antes de qualquer montagem.

**Ganho de resolução na avaliação de completude.** A atualização para a versão
mais recente dos conjuntos de genes de referência (OrthoDB 12) permitiu avaliar
SF109 contra Microbotryomycetes — o grupo a que pertence — em vez do grupo muito
mais amplo dos basidiomicetos. São 3077 genes de referência contra 1764,
aproximadamente o dobro de resolução. Cabe registrar que essas medidas não são
diretamente comparáveis com valores publicados sob a versão anterior.

**Cadeia de integridade dos dados fechada.** Os checksums do fornecedor não
tinham sido conferidos. Foram verificados — os dezesseis arquivos conferem — e
os oito arquivos efetivamente consumidos pela análise foram cruzados contra os
do fornecedor. Isso confirmou de forma independente a correspondência entre os
códigos internos do laboratório de sequenciamento e os identificadores dos
isolados. A verificação é importante porque um download corrompido gera um
arquivo que *parece* válido e monta em resultado inválido, levando a dias de
investigação equivocada.

**Isolados homozigotos.** Conforme a seção anterior, a heterozigose
essencialmente nula simplifica a montagem e dispensa uma etapa prevista.

## 7. Anotação gênica — metodologia definida

A anotação é a etapa substancial que falta. A metodologia foi definida e vale
registrar o raciocínio, porque há uma particularidade do nosso conjunto de
amostras que condiciona tudo.

**Os quatro genomas não formam um grupo homogêneo para esta finalidade.** Os dois
ascomicetos (SF104, SF118) pertencem a um grupo com pouquíssimos íntrons — em
*Saccharomyces cerevisiae*, cerca de 5% dos genes têm íntron, em geral um só. Já
os dois basidiomicetos (SF072, SF109) pertencem a grupos com genes ricos em
íntrons, tipicamente cinco ou seis por gene. Predizer genes no segundo caso é
substancialmente mais difícil, e programas ajustados ao primeiro grupo erram no
segundo. Em consequência, **não se pode usar um único conjunto de parâmetros nas
quatro amostras**, e o risco de anotação deficiente concentra-se nos
basidiomicetos.

**Ferramenta escolhida: funannotate**, por ser específica para fungos, por
ajustar os modelos de predição ao genoma de cada isolado — o que endereça
diretamente a diferença acima — e por integrar numa só ferramenta a atribuição
de função aos genes (vias metabólicas, domínios conservados, enzimas de
degradação de carboidratos, metabólitos secundários).

A alternativa mais citada na literatura recente, BRAKER3, foi descartada por
motivo técnico e não de preferência: ela **exige** dados de RNA-seq, que não
temos. As comparações que a mostram superior ao funannotate referem-se ao
cenário com RNA-seq.

Uma dependência opcional (o preditor GeneMark) exige licença acadêmica com
renovação periódica e cadastro manual. A decisão foi **começar sem ela**, de modo
que a análise permaneça integralmente automática e reprodutível, e reconsiderar
apenas se a qualidade nos basidiomicetos exigir.

## 8. Limitações e riscos

**Ausência de RNA-seq limita a anotação de forma intrínseca.** Sem evidência de
transcrição, não é possível recuperar as regiões regulatórias dos genes (UTRs)
nem splicing alternativo, e os limites de íntron nos dois basidiomicetos terão
erro real. Para a **descrição das espécies** isso é aceitável — o que se exige é
o genoma e os marcadores taxonômicos. Mas afirmações sobre famílias gênicas
específicas dependem da precisão dos modelos de gene, e nesse caso a curadoria
manual dos loci relevantes é prática padrão. A literatura é consistente em que a
maior melhoria disponível seria gerar alguma quantidade de RNA-seq, ainda que
modesta.

**Recurso computacional é a principal restrição de prazo.** A análise opera sob
alocação restrita no servidor do laboratório. A verificação do histórico de uso
mostrou que há, de fato, outro processamento ocupando entre 8 e 18 dos 24
núcleos durante a maior parte do dia, de modo que a restrição é justificada. A
análise foi configurada para rodar em prioridade mínima e com teto rígido de
processamento e memória, cedendo recurso automaticamente quando o outro uso
aumenta — e garantindo que, em caso de esgotamento de memória, o processo
interrompido seja o nosso.

**Atribuição taxonômica de dois isolados é provisória.** SF072 e SF109 estão
identificados com "cf.", o que indica semelhança sem confirmação. A análise já
contempla a extração dos marcadores padrão (ITS e D1/D2) e a reconstrução
filogenética a partir de genes compartilhados, que é o que permitirá confirmar
ou corrigir essas atribuições.

**Montagem com leituras curtas tem limite intrínseco.** Regiões repetitivas —
notadamente o agrupamento de genes ribossomais — tendem a colapsar ou
fragmentar. Isso é esperado e não compromete a descrição das espécies, mas
limita a contiguidade final e pode impedir a extração de um dos marcadores
taxonômicos, caso o agrupamento se fragmente.

**Requisito de armazenamento.** O levantamento dos bancos de dados necessários à
anotação indica necessidade total da ordem de 200 GB para o projeto completo,
contra 1,4 TB disponíveis no servidor — folga confortável.

---

*Relatório gerado no âmbito do desenvolvimento da pipeline GenomasLBCM.
Documentação técnica completa e registro de reprodutibilidade acompanham o
código.*
