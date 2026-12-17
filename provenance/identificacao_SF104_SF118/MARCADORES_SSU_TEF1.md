# SSU e TEF1 de SF104 e SF118 contra material-tipo

**Data:** 16/12/2026
**Motivo:** a triagem do passo 3 so baixou ITS e LSU. Os paineis de clado tinham
`SSU.painel.fa` e `TEF1.painel.fa` com **zero bytes**, entao as duas amostras
tinham 2 dos 5 marcadores que o R0003 tem. Isto fecha a lacuna.

---

## 1. Resultado em uma tabela

Identidade contra **material-tipo**, alinhamento semi-global (`needle`),
cobertura relativa ao maximo possivel.

| | SF104 | SF118 |
|---|---|---|
| **ITS** | 93,33% *Hyphopichia pseudoburtonii* | 93,98% *W. rabaulensis* / 93,31% *T. bovis* |
| **LSU** | 96,55% *Isabelozyma heimii* | 97,99% *Taiozyma bovis* |
| **SSU** | 98,92% *Soucietia sequanensis* | 98,92% *Taiozyma rabaulensis* |
| **TEF1** | **94,00% *Metahyphopichia silvanorum*** | **99,04% *Taiozyma bovis*** |
| especies-tipo >=95% (ITS) | **0** | **0** |
| especies-tipo >=95% (TEF1) | **0** | 3 |

**As duas sao especies nao descritas.** Nenhum ITS acima de 95%, e no SF104
nenhum TEF1 acima de 95% tampouco.

## 2. A SSU nao serve para nada aqui, e da' para mostrar por que

SF104 tem **195 especies-tipo acima de 95%** de SSU, e o primeiro colocado
(*Soucietia sequanensis*, 98,92%) esta **0,03 ponto** a frente do segundo
(*Isabelozyma heimii*, 98,89%). Isso nao e' um ranking: e' ruido. Qualquer
conclusao de genero tirada da SSU aqui seria inventada.

SF118 tem 54 acima de 95%, com os dois primeiros empatados em 98,92%.

Conclusao: **a SSU entra no registro por completude, nao como evidencia.** Vale
o mesmo diagnostico que ja havia sido feito para LSU/SSU em *Ogataea* (22 e 35
especies dentro de >=98%).

### Ressalva da SSU de SF118

A SSU de SF118 saiu com **1.283 nt** em vez dos ~1.800 do 18S completo, porque
esta em `NODE_109_length_2163` ocupando as posicoes **881-2163** — ou seja,
vai ate a ultima base do contig e **foi truncada pela borda**. E' a mesma
fragmentacao do arranjo de rDNA ja descrita para esta amostra. Por isso a
`cob_rel` da SSU de SF118 fica em ~93% e nao em ~99,5% como a de SF104.

## 3. O TEF1 e' o marcador que informa — e levanta duas coisas

### 3a. SF104: o parente mais proximo e' um genero que **nao estava na arvore**

| Especie-tipo | pid | pares | difere | gaps |
|---|---|---|---|---|
| ***Metahyphopichia silvanorum*** | **94,00%** | 1100 | 66 | 0 |
| *Isabelozyma gotoi* | 93,01% | 1102 | 77 | 4 |
| *Yamadazyma triangularis* | 92,60% | 906 | 67 | 0 |
| *Isabelozyma heimii* | 92,39% | 1090 | 83 | 2 |

*Metahyphopichia* foi **segregado de *Hyphopichia***, e a pergunta aberta de
SF104 e' exatamente de genero. O painel filogenomico de 22 taxons **nao contem
*Metahyphopichia*** — logo nao pode responder "e' *Metahyphopichia*?".
*Isabelozyma gotoi* (2o lugar) tambem faltava.

Auditoria feita antes de decidir refazer: entre os 30 melhores acertos de ITS e
de LSU, *Metahyphopichia* era a **unica** lacuna de genero no topo. Os dois
genomas foram baixados (`GCA_030574095.1`, `GCA_003708205.2`), conferidos por
md5 contra o painel existente — **zero duplicatas** — e ficam prontos para
entrar como 23o e 24o taxons.

> **Criterio para parar de aumentar o painel.** Nao se adiciona taxon por
> aparecer na SSU (ver secao 2) nem por estar a 2 pontos do topo em TEF1 — abaixo
> de ~93% o campo vira uma multidao indistinguivel. Se a arvore de 24 taxons
> colocar SF104 **dentro** de *Metahyphopichia*/*Hyphopichia*/*Isabelozyma*, a
> pergunta esta respondida. Se colocar **fora de todos**, ai sim um painel mais
> largo se justifica — e so entao.

### 3b. SF118: 99,04% contra *T. bovis* precisa de explicacao explicita

| SF118 TEF1 vs | pares | difere | gaps | pid |
|---|---|---|---|---|
| *Taiozyma bovis* | 830 | **8** | 0 | **99,04%** |
| *T. odintsovae* | 866 | 35 | 2 | 95,96% |
| *T. onychis* | 867 | 35 | 0 | 95,96% |
| *T. rabaulensis* | 867 | 45 | 0 | 94,81% |

**Nao e' artefato.** As referencias tem comprimento comparavel (830 vs 867 nt) e
cobertura de 100% — nao e' um fragmento curto e conservado inflando o numero.
Sao 8 diferencas reais em 830 posicoes, contra 35 na proxima: um salto de 4x.

O problema: **99,04% de TEF1 e' territorio de fronteira.** O criterio usual
(Kurtzman & Robnett) trata cepas conspecificas como diferindo em 0-0,5% de TEF1,
e especies distintas acima de ~1%. 0,96% cai em cima da linha. Um revisor vai
perguntar.

O que resolve o conflito, e precisa estar escrito junto do numero:

1. **O ITS da' 93,31% contra o tipo de *T. bovis*** — ~6,7% de divergencia, que
   nao e' conspecificidade sob nenhum criterio.
2. **A filogenomica de 2.306 genes** poe SF118 e *T. bovis* como irmas com ramos
   privados de 0,0144 e 0,0145 a partir de um tronco comum de 0,0545. Cada uma
   acumulou divergencia propria substancial em escala genomica.
3. TEF1 e' um gene de manutencao muito conservado; 1% nele e' compativel com
   especies-irmas proximas, e nao e' a mesma coisa que 1% num marcador rapido.

Ou seja: TEF1 a 99,04% **e' consistente com especie-irma muito proxima**, nao com
a mesma especie — mas a afirmacao se sustenta no conjunto, nao no TEF1 sozinho.
Declarar isso e' obrigatorio, porque o TEF1 isolado nao fecha a questao.

## 4. Comandos (a triagem original nao os registrou)

```bash
# 1. painel: SSU e TEF1 de material-tipo, por clado
python3 scripts/fetch_type_markers.py --genero "CUG-Ser1 clade" \
    --marcadores SSU,TEF1 --out data/marcadores_tipo/triagem_cugser1_ssutef
python3 scripts/fetch_type_markers.py --genero "Phaffomycetales" \
    --marcadores SSU,TEF1 --out data/marcadores_tipo/triagem_phaffo_ssutef

# 2. normalizacao da sinonimia (--genero omitido: preserva o binomio do registro,
#    necessario em painel de nivel de familia/clado)
python3 scripts/markers/normalize_panel.py \
    --painel data/marcadores_tipo/triagem_<TAG>_ssutef \
    --out    data/marcadores_tipo/painel_<TAG>_ssutef

# 3. extracao do TEF1 por homologia (a SSU ja vinha do barrnap no passo 3)
python3 scripts/markers/extract_by_homology.py \
    --painel data/marcadores_tipo/painel_<TAG>/TEF1.painel.fa \
    --genoma results/02_assembly/<AMOSTRA>/final_assembly.fasta \
    --marcador TEF1 --amostra <AMOSTRA> \
    --out results/06_marcadores/<AMOSTRA>/<AMOSTRA>_TEF1.fa \
    --report results/06_marcadores/<AMOSTRA>/<AMOSTRA>_TEF1.report.txt --threads 2

# 4. identidade par-a-par
python3 scripts/markers/identity_vs_panel.py \
    --query  results/06_marcadores/<AMOSTRA>/<AMOSTRA>_<MK>.fa \
    --painel data/marcadores_tipo/painel_<TAG>/<MK>.painel.fa \
    --marcador <MK> --aligner needle \
    --out results/06_marcadores/<AMOSTRA>/identidade_<MK>.tsv
```

Mapeamento: SF104 -> `cugser1` (CUG-Ser1 clade), SF118 -> `phaffo` (Phaffomycetales).
Montagem usada: a **bruta** do SPAdes, a mesma do ITS/LSU do passo 3 — trocar para
a descontaminada aqui tornaria os cinco marcadores nao comparaveis entre si.

`APPTAINER_UNSQUASH` **desligado**: sao ~350 chamadas pequenas de `needle`, e com
ele ligado cada uma re-extrairia o SIF inteiro.
