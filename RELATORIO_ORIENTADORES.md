# Sequenciamento e montagem de quatro leveduras selvagens — relatório de andamento

**Projeto:** caracterização genômica de quatro isolados de levedura de espécies
presumivelmente inéditas
**Laboratório:** Biologia Computacional e Molecular (LBCM) — UFRGS
**Data deste relatório:** 30 de novembro de 2026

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

A etapa de **caracterização por k-meros está em execução** para os quatro
isolados. Ela responde o tamanho do genoma e o nível de heterozigose, e é o que
permite definir, com base em medida e não em estimativa, quanta profundidade de
sequenciamento usar na montagem.

As montagens ainda **não foram realizadas**. A estratégia definida é:

1. Medir o genoma por k-meros *(em andamento)*
2. Ajustar a profundidade de sequenciamento conforme o tamanho medido
3. Montar **um** isolado integralmente e inspecionar o resultado
4. Montar os três restantes com os parâmetros validados

O passo 3 é deliberado: permite detectar um parâmetro inadequado após uma
montagem, e não após quatro.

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

**Verificação de integridade dos dados brutos.** Os checksums do fornecedor não
tinham sido conferidos. Foram verificados e registrados, junto com os checksums
dos arquivos efetivamente consumidos pela análise.

## 7. Limitações e riscos

**Anotação gênica ainda não implementada.** É a etapa mais substancial que
falta. A ausência de RNA-seq torna a predição de genes mais difícil, pois não há
evidência de transcrição para apoiar a delimitação dos genes; o caminho previsto
é usar evidência de proteínas de organismos relacionados. Vale notar que as
ferramentas de anotação funcional (atribuição de função aos genes) só podem
rodar depois dessa etapa.

**Recurso computacional é a principal restrição de prazo.** A análise está
limitada a 2 núcleos de processamento no servidor do laboratório, o que torna as
montagens lentas — da ordem de horas por isolado. O servidor possui 24 núcleos,
dos quais aproximadamente 22 estavam ociosos no momento desta verificação.
Ampliar essa alocação reduziria o tempo de forma significativa.

**Atribuição taxonômica de dois isolados é provisória.** SF072 e SF109 estão
identificados com "cf.", o que indica semelhança sem confirmação. A pipeline já
contempla a extração dos marcadores padrão (ITS e D1/D2) a partir das montagens
e a reconstrução filogenética a partir de genes compartilhados, que é o que
permitirá confirmar ou corrigir essas atribuições.

**Montagem com leituras curtas tem limite intrínseco.** Regiões repetitivas —
notadamente o agrupamento de genes ribossomais — tendem a colapsar ou
fragmentar. Isso é esperado e não compromete a descrição das espécies, mas
limita a contiguidade final.

---

*Relatório gerado no âmbito do desenvolvimento da pipeline GenomasLBCM.
Documentação técnica completa e registro de reprodutibilidade acompanham o
código.*
