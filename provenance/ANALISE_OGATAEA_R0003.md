# Análise taxonômica — *Ogataea* sp. R0003 (tubo submetido como SF109)

**Atualizado:** 01/12/2026 (análise multi-lócus; substitui a versão de 01/12 manhã)
**Identificador proposto:** ***Ogataea* sp. R0003** — `R0003` é o código do
fornecedor (CT185-013R0003) para o tubo submetido como SF109. É rastreável ao
dado bruto e não propaga o rótulo de isolado, que está errado.

---

## 1. Conclusão

**O organismo não é nenhuma das 58 espécies descritas de *Ogataea*.** É uma
linhagem distinta, grupo-irmão — com suporte máximo — de um clado de cinco
espécies que inclui *O. cecidiorum*, a espécie a que a D1/D2 havia sido
atribuída.

A afirmação é mais forte que a da versão anterior deste documento por dois
motivos: o painel agora cobre **todas** as espécies descritas do gênero (o ANI
só podia testar as 12 com genoma), e a conclusão vem de cinco marcadores
independentes mais uma filogenia concatenada, não de uma métrica só.

### Identidade contra material-tipo, por marcador

| Marcador | Espécie mais próxima | %id | *O. cecidiorum* | espécies ≥99% | espécies ≥98% |
|---|---|---|---|---|---|
| **LSU** (D1/D2) | *O. cecidiorum* | **99,67%** | 99,67% | **7** | **22** |
| **SSU** 18S | *O. salicorniae* | **99,83%** | 99,76% | **14** | **35** |
| **SSU mitocondrial** | *O. salicorniae* | **97,70%** | sem tipo | 0 | 0 |
| **TEF1** (EF-1α) | *O. degrootiae* | **93,16%** | 92,93% | 0 | 0 |
| **ITS** | *O. arabinofermentans* | **92,62%** | 90,23% | 0 | 0 |

Identidade de alinhamento par-a-par semi-global, desconsiderando gaps. Dados
completos: `provenance/ogataea_R0003/identidade_*.tsv`.

### Como ler essa tabela

As duas primeiras linhas e as três últimas dizem coisas opostas, e isso **é** o
resultado:

- **LSU e SSU não discriminam neste gênero.** Sete espécies ficam a ≥99% na
  LSU e vinte e duas a ≥98%; no SSU, quatorze e trinta e cinco. Um marcador em
  que 22 espécies são indistinguíveis não pode nomear espécie — e a D1/D2, que
  é um pedaço da LSU, foi exatamente o que nomeou os isolados do laboratório.
- **Os três marcadores variáveis decidem, e todos dizem não.** Nenhuma espécie
  descrita alcança 98% no ITS, no TEF1 ou no SSU mitocondrial. O melhor hit de
  ITS é 92,62% — divergência de nível de gênero, não de espécie. Em levedura,
  conspecificidade no ITS exige >99%.

---

## 2. Filogenia

Supermatriz particionada de **9.115 colunas** (LSU 3.138, TEF1 2.022, SSU
1.796, ITS 1.537, mtSSU 622), **54 táxons** — seis espécies ficaram de fora por
terem só um marcador — e modelo escolhido por partição (IQ-TREE 3, ModelFinder,
1.000 bootstrap ultrarrápidos + SH-aLRT).

Táxon ausente num marcador entra como **gap**, não é removido: exigir presença
em todos reduziria o painel a 22 espécies em vez de 54. Em troca, o relatório
imprime a tabela de ocupação por táxon, porque suporte alto num ramo sustentado
por um marcador só não vale o mesmo que suporte vindo de quatro
(`provenance/ogataea_R0003/supermatriz.relatorio.txt`).

| Árvore | Suporte do nó de R0003 | Grupo irmão |
|---|---|---|
| **Concatenada** | **100 / 100** | *cecidiorum, degrootiae, methanolica, salicorniae, trehalophila* |
| LSU | 100 | os mesmos 5 |
| SSU | 99 | *cecidiorum, methanolica, salicorniae, trehalophila* |
| TEF1 | 98 | *cecidiorum, salicorniae, trehalophila* |
| ITS | 93 | *degrootiae, methanolica* |
| SSU mitocondrial | 38 | *salicorniae* |

Suporte = SH-aLRT% / UFboot% na concatenada, UFboot% nas individuais.

**Quatro dos cinco marcadores independentes colocam R0003 FORA do clado, com
93 a 100% de suporte.** A concatenada dá suporte máximo. O SSU mitocondrial
sozinho não resolve (38%), o que é esperado de 622 colunas.

O ramo terminal de R0003 é consistentemente mais longo que a mediana: 0,0198
contra 0,0143 na concatenada, e **0,0638 contra 0,0180 no ITS** — 3,5× a
mediana. Linhagem distinta, não ponta aninhada dentro de uma espécie.

Arquivos: `provenance/ogataea_R0003/arvore_*.treefile` e `.iqtree`.

---

## 3. Mitogenoma

Montado das reads com GetOrganelle 1.7.7.1 (semente `fungus_mt`):

| | |
|---|---|
| Tamanho | **44.967 bp** |
| Topologia | **circular** — grafo resolvido, não fragmento |
| GC | 17,7% |
| Cobertura | 888× (k-mer 211,6) |

É unidade publicável por si, e foi de onde saiu o SSU mitocondrial — o quarto
marcador do padrão multigene da literatura, que nenhum preditor da pipeline
entrega (o barrnap 1.10.6 só tem os reinos `bac|arc|fun`; confirmado no
container).

Sequência: `entregas/ogataea_R0003/mitogenoma_R0003.fa`

---

## 4. Painel de referência

Coletado do GenBank com `scripts/fetch_type_markers.py`, priorizando
sequências marcadas pelo NCBI como derivadas de material-tipo.

| Marcador | Espécies | De material-tipo |
|---|---|---|
| LSU | 56 | 56 |
| ITS | 59 | 55 |
| SSU | 42 | 38 |
| TEF1 | 34 | 33 |
| SSU mitocondrial | 22 | 21 |

**O gênero tem 58 binômios válidos no NCBI Taxonomy, e todos os 58 estão no
painel.** É cobertura completa das espécies descritas — o que sustenta a
afirmação "não é nenhuma das descritas". Compare com o ANI, que só podia
testar 12 espécies, as que têm genoma publicado.

Painel versionado em `data/marcadores_tipo/`. Versioná-lo é o que torna a
identificação auditável: se o painel muda, a conclusão muda.

### Teste contra as cepas ainda sem nome

O painel exclui por construção entradas `Ogataea sp.`, `cf.` e `aff.` — elas
não ancoram nome de espécie. Mas elas respondem a outra pergunta, que importa:
**esta linhagem já foi isolada por outros e está no GenBank sem nome?**

Das 11 cepas não descritas do gênero com ITS depositado, a mais próxima é
`PQ149072.1` a **92,25%** — não mais próxima que as descritas (92,62%).

**Não é linhagem conhecida-mas-sem-nome.** Vale lembrar que os melhores hits da
D1/D2 contra o `core_nt` eram justamente *Pichia* sp. não descritas a 100% — o
que, somado a isto, mostra de novo que a D1/D2 estava sinalizando um grupo, não
um organismo.

Dados: `provenance/ogataea_R0003/identidade_ITS_cepas_nao_descritas.tsv`

### Três armadilhas do GenBank que custaram resultado errado

Documentadas porque qualquer repetição desta análise vai encontrá-las.

1. **Sinonímia anamorfo/teleomorfo.** O NCBI mantém taxids separados para
   `Ogataea X` e `[Candida] X` — o colchete marca binômio reconhecidamente mal
   posicionado em *Candida*. Sob "um fungo, um nome" são o mesmo organismo.
   Sem fundir, a espécie entra duas vezes e a árvore ganha um ramo falso de
   divergência zero. 77 entradas brutas → 58 espécies.

2. **Registro de rDNA cita vários marcadores no título.**
   `KY104392.1` é "*small subunit ribosomal RNA gene, partial sequence;
   internal transcribed spacer 1 and 5.8S..., complete sequence; and internal
   transcribed spacer 2, partial sequence*". A busca por título o colocava nos
   painéis de ITS **e** de SSU. Eram **17 das 58 entradas de LSU e 15 das 53 de
   SSU** — com identidade de 77–82% contra 97–99,7% das verdadeiras. O efeito
   visível: *O. cecidiorum* com comprimento de ramo **0,555** quando todos os
   demais ficavam entre 0,003 e 0,07.

3. **"Small subunit" no título também casa proteína.**
   `XM_014081673.1` é "*Mitochondrial ribosomal component of the small subunit
   (HPODL_02062), partial mRNA*" — proteína mitorribossomal codificada no
   núcleo, não o rRNA. Entrou como SSU mitocondrial de *O. parapolymorpha* e
   deu a ela ramo de **0,94** contra mediana de 0,014.

As correções: fundir sinonímia, excluir `"internal transcribed spacer"[Title]`
das buscas de LSU e SSU, e excluir `biomol_mrna[PROP]` em todas — filtro por
tipo de molécula, que é propriedade do registro e não palavra no título. Mais
um guarda de conteúdo (`span_suspeito`) que detecta referência que não alinha
como bloco contíguo, caso o filtro textual falhe.

---

## 5. O que mudou em relação à versão anterior deste documento

| Afirmação anterior | Situação |
|---|---|
| "ITS vs tipo = 90,26%" | **Confirmado** por método independente: 90,23% com alinhamento semi-global. |
| "D1/D2 vs tipo = 99,64%" | **Confirmado**: LSU completa dá 99,67% sobre 905 nt. |
| "restam ~39 espécies sem genoma não testadas por ANI" | **Superado.** O painel multi-lócus testa todas as 58. |
| "espécie não descrita é compatível, não demonstrada" | **Agora sustentada** por cinco marcadores e filogenia 100/100. |
| ANI máx. 82,15% (*O. salicorniae*) | Mantido, com a ressalva de cobertura de fragmentos já registrada. |

---

## 6. Limitações que precisam acompanhar qualquer conclusão

- **A análise vale para UM isolado.** Os 17 isolados do laboratório rotulados
  *O. cecidiorum* são independentes entre si; D1/D2 idêntica significa
  "indistinguíveis por D1/D2", não "mesma espécie". **Este genoma não
  reclassifica os outros 16** — serve de referência para testá-los depois, e a
  tabela da seção 1 mostra justamente por que a D1/D2 não basta para isso.
- **Não se sabe qual isolado gerou este genoma.** Suspeitos por contexto de
  placa: SF107, SF108, SF110 (mesma corrida, 2025-10-22). Sem designação de
  cepa não há cruzamento com morfologia e fenótipo, e **não há publicação
  formal possível** — este segue sendo o gargalo.
- **O TEF1 está truncado pela montagem.** Cai na borda do contig NODE_19
  (começa na posição 1) e perde ~340 nt. As referências de 453–467 nt são
  cobertas integralmente; as de 933 nt ficam a ~63%. Por isso só 7 das 34
  comparações de TEF1 passam o critério de cobertura. Os 593 nt recuperados
  são suficientes para a comparação, mas o marcador não está completo.
- **Duas espécies do painel não têm material-tipo** em nenhum marcador
  (*O. mangiferae*, *O. uvarum*); entraram com registro de cultura.
- **Espécie nova é a hipótese, não um nome.** Descrever formalmente exige cepa
  designada, depósito em coleção, e caracterização fenotípica. O dado molecular
  sustenta "linhagem distinta de todas as descritas"; não substitui a descrição.

---

## 7. Próximos passos

1. **Primers diagnósticos no ITS** para identificar de qual isolado veio este
   genoma. É o que destrava tudo o mais, e o ITS é o alvo certo porque é o
   marcador que discrimina (92,6% do mais próximo dá margem ampla para
   primers específicos). A D1/D2 não serviria.
2. **Filogenômica** contra os 12 genomas de *Ogataea* — centenas de genes em
   vez de cinco marcadores. Não substitui os marcadores para descrição formal,
   mas resolve a posição no gênero e testaria se a linhagem cai em um dos
   gêneros não descritos que a literatura reconhece dentro de *Ogataea*.
3. **Anotar o mitogenoma** (conteúdo gênico, ordem dos genes) — publicável e
   acrescenta caracteres filogenéticos independentes.
4. **Fechar o TEF1** estendendo a montagem na borda do NODE_19, se se quiser o
   marcador completo para submissão.

---

## 8. Referências do gênero

- Phylogenetics, Biogeography, and Ecology of Methylotrophic Yeasts of the
  Heterogeneous Genus *Ogataea* — https://link.springer.com/article/10.1134/S002626171804015X
- Systematics of methanol assimilating yeasts from multigene sequence analysis
  — https://academic.oup.com/femsyr/article/10/3/353/576679
- *Ogataea cecidiorum* sp. nov. — https://www.academia.edu/118327060/
- Methylotrophic yeasts near *Ogataea polymorpha* — https://academic.oup.com/femsyr/article/10/5/631/602394

Os marcadores usados aqui (LSU, SSU, TEF1, SSU mitocondrial) são os do padrão
multigene dessas referências. O ITS foi acrescentado porque é o que discrimina
neste caso — e os dados da seção 1 mostram por quê.
