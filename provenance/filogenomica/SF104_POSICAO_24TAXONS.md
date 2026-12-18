# SF104 com 24 taxons: o no' continua irresolvido, e a hipotese do taxon faltante caiu

**Data:** corrida de 17/12/2026, 10:42 -> 16:47 (SUCESSO, 34/34 etapas)
**Clado:** Debaryomycetaceae, **24 taxons**, **2.300 genes**
**Substitui:** `SF104_POSICAO.md` (22 taxons) como resultado corrente

---

## 1. A previsao que eu escrevi, e o que aconteceu

Antes de rodar ficou registrado o que cada desfecho significaria:

> "O gCF dos nos de SF104. Se subir dos atuais 23,9-29,2% para algo acima de
> ~60%, o taxon que faltava era mesmo a causa da instabilidade. Se continuar na
> casa dos 20-30%, o no' e' duro por natureza e nenhum painel resolve."

**Nao subiu. Caiu.**

| No' | 22 taxons | **24 taxons** |
|---|---|---|
| SF104 + vizinhos | gCF 29,2% | **gCF 20,6%** |
| par de generos ao lado | gCF 23,9% | **gCF 20,5%** |
| grupo acima | gCF 67,8% | gCF 65,7% |

A hipotese de que *Metahyphopichia* ausente causava a instabilidade esta
**refutada**. Acrescentar os dois taxons nao resolveu o no' — e o sCF confirma:
38,0 / 35,2 / 32,2, todos colados no piso de ~33% que tres topologias dao por
acaso.

**O no' e' duro por natureza. Mais referencias nao vao resolve-lo.**

## 2. Mas as duas arvores passaram a concordar — e isso NAO e' sinal

Com 22 taxons, concatenada e ASTRAL divergiam na posicao de SF104. Com 24,
**as duas topologias sao identicas nesta regiao**:

```
            +-- Danielozyma ontarioensis
  gCF 20,5% +
            +-- Metahyphopichia silvanorum
  gCF 25,0% +
            |            +-- Isabelozyma gotoi
            |  gCF 97,4% +         +-- I. heimii
            |            +gCF 96,5%+
            |                      +-- I. rhagii
  gCF 20,6% +
            +--------------- SF104          (ramo 0,2484)
  gCF 65,7% +
            +--------------- Hyphopichia (3 sp.)
```

E' tentador ler a concordancia como confirmacao. **Nao e'.** Dois metodos podem
convergir para a mesma resposta errada quando ambos quebram o mesmo empate do
mesmo jeito. O gCF de 20,6% diz que 4 em cada 5 genes enxergam outra coisa — a
concordancia entre metodos nao muda esse fato. Quem valida um ramo aqui e' o
gCF, nao o acordo entre concatenada e ASTRAL.

## 3. O que de fato ficou estabelecido

### 3a. *Isabelozyma* e' um genero de verdade, e SF104 esta' FORA dele

Com *I. gotoi* no painel, os tres *Isabelozyma* formam clado com **gCF 97,4%**
(sCF 79,6) — e internamente *heimii*+*rhagii* com **gCF 96,5%**. E' um genero
real, bem sustentado.

**SF104 esta' fora desse clado de 97,4%.** Isso e' muito mais forte do que a
arvore de 22 taxons podia dizer, porque agora o genero esta' representado por
tres especies e mesmo assim nao absorve SF104.

### 3b. *Metahyphopichia* NAO e' o parente mais proximo de SF104

O TEF1 apontava *M. silvanorum* como 1o acerto (94,00%). Na arvore de 2.300
genes ele **nao** se junta a SF104 — fica com *Danielozyma ontarioensis*.

Licao: **um gene nao e' uma arvore.** O TEF1 ordenou os candidatos de um jeito
que 2.300 genes nao confirmam. Valeu ter testado — a unica forma de saber era
pondo *Metahyphopichia* no pareo, e agora ele esta' descartado como irmao.

(Ressalva: o proprio par *Danielozyma*+*Metahyphopichia* tem gCF de 20,5%, ou
seja, tambem nao esta' resolvido. O que se afirma com seguranca e' a negativa:
*Metahyphopichia* nao aparece como irmao de SF104.)

### 3c. SF104 nao esta' dentro de nenhum genero descrito do painel

Testada contra **quatro** generos do seu entorno imediato — *Isabelozyma* (3 sp.),
*Hyphopichia* (3 sp.), *Danielozyma*, *Metahyphopichia* — SF104 fica fora de todos.

> ### CORRECAO (18/12/2026): o "ramo longo" nao existe
>
> Versoes anteriores deste documento diziam que o ramo de SF104 (0,2484) era
> "cerca de 8,5x o de *Isabelozyma heimii* (0,0302)", e usavam isso como
> argumento para genero novo. **A comparacao estava errada.** O 0,2484 parte de
> um no' PROFUNDO; o 0,0302 e' o raminho terminal de *heimii*, que parte da
> coroa de *Isabelozyma*. Sao trechos de profundidades diferentes — comparar os
> dois nao mede nada.
>
> A medida valida para comparar taxa de evolucao e' **raiz ate a ponta**:
>
> | Taxon | raiz -> ponta |
> |---|---|
> | **SAMPLE_SF104** | **0,7781** |
> | REF_Hyphopichia_burtonii | 0,8204 |
> | REF_Isabelozyma_gotoi | 0,8454 |
> | REF_Isabelozyma_heimii | 0,8820 |
> | REF_Metahyphopichia_silvanorum | 0,8871 |
> | REF_Danielozyma_ontarioensis | 0,9525 |
>
> Painel inteiro sem outgroups: minimo 0,7740, mediana 0,9741, maximo 1,3082.
>
> **SF104 e' a linhagem que MENOS mudou de toda a vizinhanca**, e praticamente o
> minimo do painel. O oposto de ramo longo.
>
> Tres consequencias:
>
> 1. O argumento "ramo longo sustenta genero novo" **cai**. O que sustenta a
>    hipotese e' SF104 subtender uma divisao profunda e ficar fora de todos os
>    generos — nao divergencia acumulada.
> 2. A preocupacao com **atracao de ramo longo** como causa do no' irresolvido
>    **tambem cai**: SF104 e' o ramo mais curto ali, nao o mais longo.
> 3. O ramo de 0,2484 e' "longo" apenas no sentido de subtender uma divisao sem
>    parente proximo amostrado — exatamente o esperado de uma linhagem que
>    divergiu cedo e nao tem congenere descrito.

O que torna o ramo visualmente longo na figura e' a **ausencia de parente
proximo**, nao a velocidade de evolucao.

### 3d. Nenhum genoma do painel e' lixo

| Taxon | BUSCO |
|---|---|
| SAMPLE_SF104 | `C:99,3% [S:99,2%, D:0,1%], F:0,1%, M:0,6%` |
| REF_Metahyphopichia_silvanorum | `C:98,7% [S:98,7%, D:0,1%], F:0,2%, M:1,1%` |
| REF_Isabelozyma_gotoi | `C:93,6% [S:93,5%, D:0,1%], F:0,0%, M:6,4%` |

Duplicacao de 0,1% nos tres — sem contaminacao, sem alodiploidia. (Esta
verificacao foi feita para descartar que o "ramo longo" fosse lixo de montagem.
Com a correcao da secao 3c, o ramo nem e' longo; a checagem segue valida como
controle de qualidade do painel, mas ja' nao responde a essa pergunta.)

*I. gotoi* tem completude mais baixa (93,6%, com 6,4% ausentes). Nao invalida
nada — ele cai dentro do clado de *Isabelozyma* a 97,4% de gCF — mas fica
anotado, porque menos genes por taxon enfraquece os nos de que ele participa.

## 4. Conclusao, no limite do que os dados dizem

**O que se afirma:** SF104 nao pertence a nenhum genero descrito testado.
Negativa solida, agora contra quatro generos e com *Isabelozyma* representado
por tres especies.

**O que NAO se afirma:** qual e' o grupo-irmao de SF104. O arranjo entre SF104,
*Isabelozyma*, *Danielozyma* e *Metahyphopichia* e' uma **politomia branda**, e
2.300 genes em 24 taxons nao a resolveram. Qualquer figura publicada deve
**colapsar esse no'** ou trazer o gCF ao lado do bootstrap.

**Implicacao pratica:** a hipotese de genero novo segue de pe', sustentada pela
negativa (fora de todos os generos testados) e por SF104 subtender uma divisao
profunda — **nao** pelo ramo longo, que nao existe (secao 3c). Uma
descricao de genero novo pode ser feita assim, mas o texto tem de dizer que a
relacao com os generos vizinhos ficou irresolvida, em vez de exibir a topologia
bifurcante que o programa desenhou.

**O que NAO adianta fazer:** acrescentar mais referencias. Ja foi testado: de 22
para 24 taxons o gCF caiu de 29,2% para 20,6%. O limite nao e' de amostragem de
taxons.

## 5. O que poderia ajudar, se a questao precisar fechar

- **Dados de outro tipo** (sintenia, presenca/ausencia de genes, estrutura
  cromossomica) em vez de mais sequencia dos mesmos genes.
- **Teste explicito de politomia** (`iqtree --polytomy`), que avalia se colapsar
  o no' piora significativamente o ajuste. Fecharia a afirmacao com estatistica
  em vez de so com gCF baixo.
- Aceitar a politomia e **descrever assim**. Em levedura e' comum, e um no'
  irresolvido relatado com honestidade vale mais que uma bifurcacao inventada.

## 6. Arquivos

```
provenance/filogenomica/figuras/debaryomycetaceae24_concordancia.svg   figura
provenance/filogenomica/figuras/debaryo24_concord.cf.tree              arvore com gCF/sCF
provenance/filogenomica/figuras/debaryo24_concord.cf.stat              numeros crus
provenance/filogenomica/figuras/debaryo24_astral.treefile              coalescencia
provenance/filogenomica/debaryomycetaceae_summary.txt                  resumo da corrida
```
