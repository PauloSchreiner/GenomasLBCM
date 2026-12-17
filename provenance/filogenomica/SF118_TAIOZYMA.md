# SF118: especie nova no genero *Taiozyma*

**Status:** concluido em 16/12/2026
**Clado analisado:** Phaffomycetales (16 taxons, 2.306 genes)

---

## 1. A pergunta

O passo 3 (painel de material-tipo) ja havia estabelecido que **SF118 nao e'
nenhuma especie descrita**: ITS de no maximo 93,98% contra tipo, zero especies
acima de 95%. O que ficava em aberto era o **genero** — e os dois marcadores
discordavam sobre qual:

| Marcador | Melhor acerto (material-tipo) | Identidade | Cobertura |
|---|---|---|---|
| ITS | *Wickerhamomyces rabaulensis* KY105914.1 | **93,98%** | 90,4% |
| ITS | *Taiozyma rabaulensis* AY790541.1 | 93,60% | 92,7% |
| ITS | *Wickerhamomyces bovis* KY105898.1 | 93,31% | 96,9% |
| LSU | *Taiozyma bovis* NG_057162.1 | **97,99%** | 99,6% |
| LSU | *Taiozyma rabaulensis* NG_057165.1 | 97,27% | 99,9% |

> **Atencao a uma armadilha de leitura.** As duas primeiras linhas do ITS sao a
> **mesma especie sob dois nomes de genero**: *Wickerhamomyces rabaulensis* e
> *Taiozyma rabaulensis* sao sinonimos, e o GenBank mantem registros de tipo sob
> ambos. A diferenca de 0,38 ponto entre eles nao e' sinal biologico — sao dois
> registros de ITS diferentes (comprimentos e cobertura distintos) da mesma
> especie. O mesmo vale para *Wickerhamomyces bovis* = *Taiozyma bovis*.
> Quem ler a tabela como um ranking de especies conta a mesma especie duas vezes.

Ou seja: ITS e LSU apontavam o mesmo **grupo**, mas o melhor acerto de cada um
era uma especie diferente (*rabaulensis* vs *bovis*). Com ~94% de ITS, nenhum
dos dois e' proximo o bastante para nomear nada — so a filogenomica resolve.

## 2. O resultado

**SF118 e' grupo-irmao de *Taiozyma bovis*, com suporte maximo, dentro de um
genero *Taiozyma* monofiletico.**

```
                    +-- REF_Taiozyma_bovis        (0,0145)
            100/100 +
                    +-- SAMPLE_SF118              (0,0144)
        100/100 +
                +------ REF_Taiozyma_rabaulensis  (0,0334)
    100/100 +
            +---------- REF_Taiozyma_odintsovae   (0,0504)
100/100 +
        +-------------- REF_Taiozyma_peoriensis   (0,2617)
```

Os quatro nos que definem a posicao tem **100/100** (SH-aLRT / UFBoot), e a
**ASTRAL e' topologicamente identica** a concatenada no clado inteiro — nao ha
conflito entre coalescencia e concatenacao para resolver.

### O que os comprimentos de ramo dizem

SF118 (0,0144) e *T. bovis* (0,0145) tem ramos **praticamente iguais**, saindo de
um tronco comum de 0,0545. Isso e' o padrao de duas especies-irmas de divergencia
equilibrada — nenhuma das duas e' um ramo longo artificial, que seria o sinal de
contaminacao ou de montagem ruim. Para comparar, *T. rabaulensis* esta a 0,0334 e
*T. peoriensis* a 0,2617.

## 3. Conclusao, e o que ela fecha

- **Genero resolvido: *Taiozyma*.** Nao e' genero novo. Isso **separa SF118 de
  SF104**, cuja LSU a 96,55% deixou a hipotese de genero novo em aberto.
- **Especie nova**, irma de *T. bovis*. O ITS a 93,3% contra o tipo de *bovis*
  esta muito abaixo de qualquer limiar de conspecificidade (~98,4%).
- A discordancia ITS-vs-LSU do passo 2 **nao era erro**: ambos apontavam
  *Taiozyma*, e a filogenomica escolheu entre as duas candidatas da mesma
  secao do genero.

### Ressalva de nomenclatura que precisa constar na publicacao

O painel traz nomes de genero antigos porque e' assim que o NCBI os devolve:

| Nome no painel/arvore | Nome aceito |
|---|---|
| *Hansenula anomala* | *Wickerhamomyces anomalus* |
| *Petasospora fabianii* | *Cyberlindnera fabianii* |
| *Williopsis jadinii* | *Cyberlindnera jadinii* |
| *Wickerhamomyces* bovis/rabaulensis | *Taiozyma* bovis/rabaulensis |

Sao **sinonimos, nao duplicatas** — nenhuma montagem entrou duas vezes na arvore
(verificado por md5 antes de rodar, zero duplicatas nos dois paineis). Mas a
figura exibe o nome antigo, e sem esta nota isso parece erro.

## 3b. Concordancia de genes: 94,7%

Medida depois, com `iqtree3 --gcf/--scf` sobre as 2.306 arvores de gene:

| No' | SH-aLRT/UFBoot | **gCF** | sCF |
|---|---|---|---|
| **(SF118, *T. bovis*)** | 100/100 | **94,7%** | 87,0 |
| (+ *T. rabaulensis*) | 100/100 | 38,9% | 38,7 |
| (+ *T. odintsovae*) | 100/100 | 97,6% | 86,8 |

**94,7% das 2.306 arvores de gene recuperam (SF118, *T. bovis*) como clado.** E' o
suporte mais forte possivel para a relacao — nao e' so bootstrap saturado.

A ordem de *rabaulensis* vs *odintsovae* fica irresolvida (gCF 38,9%), mas isso
nao afeta a posicao de SF118.

## 4. O que ainda falta para SF118

- ~~SSU e TEF1 contra material-tipo~~ — **feito** em 16/12. Ver
  `provenance/identificacao_SF104_SF118/MARCADORES_SSU_TEF1.md`. O TEF1 da'
  99,04% contra *T. bovis*, que cai na fronteira do criterio de conspecificidade
  e por isso vai com ressalva explicita.
- Confirmar se *Taiozyma* vs *Wickerhamomyces* e' o nome a usar no texto: a
  delimitacao dos dois esta em disputa na literatura, e isso e' decisao de
  orientador, nao de arvore.
