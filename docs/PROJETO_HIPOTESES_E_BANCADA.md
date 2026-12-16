# Projeto: o que está demonstrado, que hipóteses testar, e o que custa

**Escrito em:** 16/12/2026 · **Para:** conversa com o orientador e planejamento de bancada

---

## 1. Resumo para o orientador

### O que temos

Quatro genomas sequenciados; **dois são o organismo pretendido, dois não**.

| | Organismo | Montagem | Anotação | Novidade taxonômica |
|---|---|---|---|---|
| **SF104** | o pretendido ✓ | 33 contigs, N50 1,33 Mb, BUSCO 99,3% | 5.348 genes, 97,5% | **sugerida** — só por D1/D2 (4% de divergência) |
| **SF118** | o pretendido ✓ | 166 contigs, BUSCO 98,9% | 5.322 genes, 96,9% | **sugerida** — só por D1/D2 |
| **R0003** (era SF109) | ***Ogataea* sp.** — não é o pretendido | 142 contigs + **mitogenoma circular de 45 kb** | 5.426 genes, 96,6% | **demonstrada** |
| SF072 | mistura: dominante do grupo de SF118; o pretendido a ~1% | montagem do dominante válida | — | o pretendido é irrecuperável |

### A assimetria que precisa de decisão

**A espécie com a melhor evidência é a única impublicável.**

- **R0003** foi testada contra **as 58 espécies descritas do gênero** em cinco marcadores, mais filogenômica de 2.295 genes (suporte 100/100, gCF de 97,6% no ramo que a contém) e ANI. A novidade está demonstrada por três vias independentes. **Mas não sabemos de qual isolado o tubo veio** — logo não há cepa a designar, e sem designação de cepa nada se publica.
- **SF104 e SF118** nunca passaram por esse crivo. A novidade delas se apoia em **um único marcador** — o mesmo que, no caso do R0003, se mostrou incapaz de distinguir 22 espécies dentro de ≥98%.

### Três decisões para a reunião

| # | Decisão | Custo | Por que agora |
|---|---|---|---|
| **1** | Autorizar primers diagnósticos no ITS para rastrear de qual isolado veio o R0003 | 1 par de primers + PCR/Sanger em ~17 isolados | destrava o melhor resultado do projeto |
| **2** | Rodar a identificação completa (painel de material-tipo + filogenômica) em SF104 e SF118 | ~1 dia de máquina, zero reagente — os scripts já existem | converte "provavelmente nova" em "demonstradamente nova" |
| **3** | Testar se SF090, SF118 e SF119 são de fato isolados independentes | ITS por PCR+Sanger em 3 isolados | ver seção 2 — pode invalidar a premissa de réplicas |

A **decisão 2 não custa reagente nenhum** e é o alicerce de qualquer projeto descritivo. A **decisão 3 é a mais barata e a mais urgente**, pelo motivo abaixo.

---

## 2. O que mudou com a informação sobre o isolamento

Duas informações do histórico de coleta alteram a leitura dos dados.

### 2.1 A xilose foi enriquecimento, não seleção limpa

As amostras foram coletadas e armazenadas em **meio sintético com xilose como única fonte de carbono** — mas com matéria orgânica junto (madeira, cogumelo, terra).

**O que isso sustenta:** há apoio prévio real para assimilação de xilose. O enriquecimento favorece quem usa xilose, e o substrato de origem é lignocelulósico — logo rico em xilana, cuja hidrólise libera xilose. Ecologia e enriquecimento apontam na mesma direção.

**O que isso não sustenta:** a matéria orgânica carregada fornece carbono próprio (celulose, hemicelulose, quitina de cogumelo). Quem cresceu pode ter usado o substrato, não a xilose. **A capacidade está sugerida, não demonstrada** — e demonstrá-la é barato (§4, H1).

**Correção de rumo:** a premissa "foram selecionadas só por novidade de D1/D2" é dura demais. Houve enriquecimento funcional. Isso melhora o enquadramento do projeto — bioprospecção dirigida, não novidade aleatória.

### 2.2 Os "isolados independentes" podem ser a mesma colônia

Os isolados foram plaqueados e escolhidos **a olho, ~3 por placa**, por parecerem morfologicamente distintos.

Isso explica, de forma mais simples que qualquer alternativa, uma observação que ficou pendente: **a divergência de substituição entre o genoma de SF118 e o do dominante de SF072 é de 0,00255% — abaixo do piso de erro das próprias montagens** (0,00653%, pelos QV). Os dois são indistinguíveis.

Duas explicações possíveis:

1. **linhagem clonal na natureza** — possível, mas exige explicação
2. **a mesma colônia escolhida mais de uma vez na mesma placa** — e o histórico de isolamento torna isso o cenário esperado, não a exceção

Somado ao fato de que a D1/D2 de SF118 é **idêntica** à de SF090 e 99,65% à de SF119, o cenário 2 é o mais parcimonioso.

> **Consequência prática:** se SF090, SF118 e SF119 forem a mesma coisa, o projeto não tem três isolados de uma espécie — tem **um**, amostrado três vezes. Isso muda o que se pode afirmar, e precisa ser resolvido **antes** de qualquer análise que trate os três como réplicas.
>
> **O teste é barato e decisivo:** sequenciar o **ITS** dos três por PCR+Sanger. O ITS discrimina onde a D1/D2 não discrimina — neste projeto a razão foi de 92,6% contra 99,67%. Se os três ITS forem idênticos, são a mesma coisa.
>
> **Morfologia a olho não resolve.** Foi ela que gerou o problema.

---

## 3. Por que "descritivo" não é o problema

A preocupação legítima é: selecionar por novidade não seleciona por função, logo pode não haver nada excepcional.

O que converte descrição em pergunta é o genoma **gerar hipótese** e a bancada **testar**. Isso já ocorreu uma vez aqui: a filogenômica previu que o R0003 deveria ser metilotrófico, a anotação confirmou a via completa com **três parálogos de AOX**, e resta um teste de bancada de custo quase nulo que decide.

Esse é o formato de todas as hipóteses abaixo: **nenhuma vai para a bancada sem passar antes no genoma.** O in silico filtra; a bancada confirma. Hipótese que não passa no in silico economiza o reagente.

---

## 4. Hipóteses: in silico primeiro, bancada depois

Ordenadas por **razão entre valor e custo**. A coluna "prior" é a minha estimativa honesta de que a hipótese se confirme.

| # | Hipótese | Prior | In silico | Bancada |
|---|---|---|---|---|
| **H1** | Assimilam/fermentam xilose | **alto** | mineração da via | YNB + xilose |
| **H2** | R0003 é metilotrófico | **alto** | ✓ **já feito** | YNB + metanol |
| **H3** | SF090/SF118/SF119 são o mesmo isolado | **alto** | ✓ **já feito** | ITS por Sanger |
| **H4** | Degradam hemicelulose (xilanases) | médio | dbCAN / CAZy | placa de xilana |
| **H5** | R0003 é termotolerante | médio | comparativo, fraco | gradiente de temperatura |
| **H6** | Tolerância osmótica/salina | baixo-médio | fraco | glicose 50–60%, NaCl |
| **H7** | Enzimas secretadas de interesse | baixo | MEROPS + secretoma | placas de halo |
| **H8** | Metabólitos secundários | **baixo** | antiSMASH | — |

---

### H1 — Assimilação e fermentação de xilose
**Por que:** o enriquecimento e o substrato lignocelulósico apontam para lá. É a hipótese com melhor apoio prévio e maior relevância aplicada.

**In silico.** Buscar nos três proteomas, por homologia dirigida (o mesmo método usado para a via do metanol):

| Gene | Função | Referência |
|---|---|---|
| `XYL1` | xilose redutase (xilose → xilitol) | *Scheffersomyces stipitis* |
| `XYL2` | xilitol desidrogenase (xilitol → xilulose) | *S. stipitis* |
| `XYL3` / `XKS1` | xiluloquinase | *S. stipitis* |
| `TKL1`, `TAL1` | transcetolase, transaldolase (via das pentoses) | *S. cerevisiae* |
| transportadores | família Sut/Hxt de alta afinidade por xilose | *S. stipitis*, *Spathaspora passalidarum* |

**Controles obrigatórios:** *S. stipitis* e *Spathaspora passalidarum* como **positivos** (fermentam xilose); *S. cerevisiae* como **negativo** (assimila mal, não fermenta). Sem controle negativo, "gene presente" não tem escala — a via das pentoses existe em toda levedura.

**Critério para ir à bancada:** `XYL1` + `XYL2` + `XYL3` presentes e íntegros (início em metionina, sem stop interno).

**Bancada.** YNB sem aminoácidos + xilose 2% como única fonte de carbono.
- *assimilação*: crescimento aeróbico, 28 °C, leitura de DO a 48 h e 7 dias
- *fermentação*: tubo de Durham ou frasco selado, aeração limitada
- *produtos*: xilitol e etanol por HPLC, **se houver acesso** — se não houver, o crescimento sozinho já responde à assimilação

**Custo:** YNB, xilose, tubos. Baixo. O HPLC é o único item que pode não estar disponível, e **não é obrigatório** para a primeira resposta.

---

### H2 — Metilotrofia do R0003
**Por que:** é a predição que a filogenômica gerou e a anotação confirmou. Está pronta para a bancada.

**In silico — já feito.** Via completa, com controles negativos:

| Enzima | R0003 | SF104 | SF118 |
|---|---|---|---|
| **AOX — álcool oxidase** (assinatura) | **94,7%**, três parálogos | **ausente** | **ausente** |
| FLD1 formaldeído DH | 90,0% | 79,9% | 74,5% |
| FDH1 formato DH | 83,2% | 59,0% | 68,7% |
| CTA1 catalase | 80,0% | 66,5% | 60,2% |
| DAS, DAK, PEX5 | presentes | presentes | presentes |

Os outros seis genes aparecem nos três porque têm função geral. **O que discrimina é a AOX, e ela só existe em R0003** — com três parálogos, o melhor deles gene íntegro de 663 aa.

**Bancada.** YNB + metanol 0,5–1% como única fonte de carbono, 28 °C.
- **Cuidado operacional:** metanol é volátil e tóxico. Usar placas em saco selado ou cultura líquida em frasco tampado, em capela. Repor metanol a cada 48 h em cultura longa.
- **Controles:** *O. polymorpha* ou *Komagataella phaffii* como positivo (se o laboratório tiver); SF104 ou SF118 como negativo — e estes já estão demonstrados negativos no genoma, o que os torna controles internos excelentes.
- Comparar com crescimento em glicose para descartar inviabilidade geral.

**Custo:** metanol P.A., YNB. Muito baixo. Capela é requisito.

> **Um resultado negativo seria mais interessante que o positivo.** Via completa e íntegra sem crescimento significaria perda de função com genes preservados — e seria a **segunda** perda independente no mesmo clado, já que *O. salicorniae*, parente imediato, também não assimila metanol. Isso é material de publicação por si.

---

### H3 — SF090, SF118 e SF119 são o mesmo isolado
**Por que:** ver §2.2. É a hipótese mais barata de testar e a que pode invalidar a premissa de réplicas.

**In silico — já feito.** Divergência de substituição de 0,00255% entre SF118 e o dominante de SF072, abaixo do piso de erro das montagens. D1/D2 idêntica entre SF118 e SF090.

**Bancada.** PCR do ITS (primers ITS1/ITS4) nos três isolados + Sanger.
- Se os três ITS forem idênticos → mesma coisa, e o histórico de isolamento explica
- Se divergirem → são distintos, e a quase-identidade genômica precisa de outra explicação

**Custo:** 3 extrações de DNA, 3 PCRs, 3 sequenciamentos Sanger. **O item mais barato da lista inteira**, e o de maior consequência para o desenho do projeto.

---

### H4 — Degradação de hemicelulose
**Por que:** o substrato é lignocelulósico. Se o organismo veio de madeira, enzimas de xilana são plausíveis.

**In silico.** dbCAN/CAZy nos três proteomas, procurando enriquecimento em famílias ativas em xilana: **GH10** e **GH11** (endoxilanases), **GH43** (arabinofuranosidase/xilosidase), **GH3** (β-xilosidase), **CE1/CE16** (esterases).
- A anotação básica já contou **123 CAZymes em R0003** — falta classificar por família
- **Comparar com leveduras do mesmo clado**, não em absoluto: contagem de CAZyme só significa algo em contraste

**Critério:** presença de GH10 ou GH11 com peptídeo sinal (secretada).

**Bancada.** Placa de xilana (oat spelt ou beechwood) 0,5% em YNB, revelada com vermelho Congo — halo claro indica atividade. Alternativa: xilana-RBB, que dispensa revelação.

**Custo:** xilana é o reagente mais caro desta lista, mas uma grama basta para dezenas de placas. Baixo.

---

### H5 — Termotolerância do R0003
**Por que:** *O. polymorpha* é hospedeiro industrial **justamente por ser termotolerante** (cresce até ~48 °C). E *O. salicorniae*, parente imediato do nosso, **não cresce a partir de 35 °C**. Metilotrofia **mais** termotolerância é a combinação que dá valor aplicado.

**In silico.** Fraco — não há preditor confiável de termotolerância a partir de sequência. O que se pode fazer é comparativo e exploratório (chaperonas, composição de aminoácidos), e eu **não recomendaria** gastar tempo nisso.

**Bancada direto.** É tão barato que não compensa filtrar: gradiente de 25, 30, 35, 37, 40, 42, 45 °C em YPD.

**Custo:** só estufa. Esse teste **faz parte da bateria de descrição de espécie de qualquer forma** (§5), então sai de graça.

---

### H6 — Tolerância osmótica e salina
**Por que:** *O. salicorniae* veio de água salobra de fonte salina. Vale ver se o traço é do clado.

**In silico.** Fraco — a via HOG é universal. Pouco a ganhar.

**Bancada.** Também já está na bateria de descrição: glicose 50% e 60%, NaCl 10% + glicose 5%.

**Custo:** nulo além da bateria.

---

### H7 — Enzimas secretadas
**Por que:** triagem genérica. Prior baixo, mas custo quase nulo e resultado visual.

**In silico.** MEROPS (177 proteases em R0003) + predição de secretoma. **O secretoma está planejado e não executado** (`docs/PLANO_SECRETOMA.md`) e depende de uma decisão sua sobre preditor de transmembrana.

**Bancada.** Placas de halo: leite desnatado (protease), tributirina (lipase), amido + iodo (amilase), CMC + vermelho Congo (celulase).

**Custo:** baixo. Fazer **junto** com a bateria de descrição, na mesma leva de placas.

---

### H8 — Metabólitos secundários
**Honestamente: não recomendo priorizar.** Leveduras raramente têm clusters biossintéticos relevantes, ao contrário de fungos filamentosos. O antiSMASH roda rápido e o banco já está baixado (7 GB), então vale rodar **junto com a anotação funcional** por completude — mas não vale desenhar bancada em cima sem um resultado positivo forte.

---

## 5. Passo a passo: descrição formal de espécie

É o alicerce e você precisa da caracterização de qualquer forma. A bateria abaixo é a padrão (protocolo de *The Yeasts: A Taxonomic Study*, Kurtzman, Fell & Boekhout).

### 5.1 Pré-requisitos antes de começar

| Requisito | Situação |
|---|---|
| Identidade da cepa confirmada | **R0003: bloqueado.** SF104 e SF118: ok |
| Novidade demonstrada contra material-tipo | **R0003: feito.** SF104 e SF118: **pendente** (decisão 2) |
| Cultura pura, re-estriada e checada | conferir — SF072 provou que isso não é garantido |
| Depósito em duas coleções públicas | a providenciar |

> **Sobre o depósito:** periódicos de taxonomia exigem a cepa-tipo depositada em **duas coleções públicas, idealmente em países diferentes**. No Brasil, CBMAI (Campinas) e URM (Recife); no exterior, CBS/Westerdijk é a referência da área. Há taxa de depósito — levantar valores atuais com o orientador, porque variam e costumam ser o item administrativo mais lento.

### 5.2 A bateria

| Bloco | O que se faz | Equipamento | Tempo |
|---|---|---|---|
| **Morfologia** | forma e tamanho da célula, brotamento, pseudo-hifas/hifas em placa de Dalmau (fubá + Tween 80) | microscópio óptico | 3–7 dias |
| **Ascósporos** | esporulação em meios diferentes (YM, acetato, V8, Gorodkowa, McClary). **Diagnóstico para *Ogataea*: esporo em forma de chapéu** | microscópio, de preferência contraste de fase | 1–4 semanas, e pode falhar |
| **Fermentação** | tubos de Durham: glicose, galactose, sacarose, maltose, lactose, rafinose, trealose | estufa | 7–28 dias |
| **Assimilação de carbono** | ~35–45 compostos. Inclui **xilose** (H1) e **metanol** (H2) | estufa; leitora de microplaca ajuda | 7–21 dias |
| **Assimilação de nitrogênio** | **nitrato** (diagnóstico de *Ogataea*), nitrito, etilamina, lisina, cadaverina | estufa | 7–14 dias |
| **Temperatura** | 25, 30, 35, 37, 40, 42, 45 °C (= H5) | estufas em várias temperaturas | 3–7 dias |
| **Osmotolerância** | glicose 50% e 60%; NaCl 10% + glicose 5% (= H6) | estufa | 7–21 dias |
| **Cicloheximida** | 0,01% e 0,1% | estufa | 7–14 dias |
| **Testes auxiliares** | urease, DBB (ascomiceto × basidiomiceto), produção de ácido, composto tipo-amido | — | dias |
| **Coenzima Q** | sistema de ubiquinona | **HPLC** | opcional |

### 5.3 Decisão de custo que vale fazer cedo

A **assimilação de carbono é o item mais caro e mais trabalhoso**. Duas vias:

| Via | Prós | Contras |
|---|---|---|
| **Kit comercial** (API 20C AUX, ID 32C) | rápido, padronizado, reprodutível | caro por cepa; cobre só ~19–32 substratos; **pode não incluir metanol nem todos os pentoses** |
| **Manual** (YNB + fonte individual, auxanografia ou microplaca) | barato por substrato, cobre o que você quiser, inclui metanol e xilose | trabalhoso, exige preparo e padronização |

**Minha recomendação:** manual em microplaca de 96 poços. Permite incluir **xilose e metanol**, que são as hipóteses do projeto e que os kits podem não cobrir, e o custo por substrato é muito menor. A leitora de microplaca, se houver, transforma a leitura em minutos.

### 5.4 Tempo total realista

**6 a 10 semanas** de bancada por cepa, dominadas pela esporulação (que pode falhar e exigir repetição em outros meios) e pelas leituras longas de assimilação. **Não é trabalho intensivo** — é muita espera com leituras pontuais, o que combina bem com IC.

---

## 6. Ordem recomendada

```
SEMANA 1      H3: ITS dos três isolados por Sanger        <- mais barato, mais decisivo
              Decisão 2: identificação in silico de SF104 e SF118 (só máquina)

SEMANAS 1-2   H1 e H2 in silico: vias de xilose e confirmação da de metanol
              H4 in silico: dbCAN nos três proteomas

SEMANAS 2-4   H2 bancada: metanol (R0003)                 <- barato, decisivo, publicável
              H1 bancada: xilose (os três)
              H5 e H6: entram na bateria de descrição

SEMANAS 3-10  Bateria de descrição completa
              H4 e H7: placas de halo, na mesma leva

EM PARALELO   Primers diagnósticos (decisão 1) -> destrava a publicação do R0003
```

**O que fazer primeiro, se for para escolher uma coisa:** o **ITS dos três isolados**. Custa três PCRs e pode mudar o desenho inteiro do projeto. Fazer qualquer outra coisa antes disso é arriscar construir sobre uma premissa que talvez não se sustente.

---

## 7. O que eu não faria

Honestidade sobre onde não gastar esforço:

- **Preditor in silico de termotolerância ou osmotolerância** — não existe confiável. A bancada é mais barata que a análise.
- **antiSMASH como eixo de projeto** — leveduras raramente têm clusters relevantes. Rodar por completude, não por expectativa.
- **InterProScan antes de medir o ganho marginal** — são dezenas de horas, e boa parte do que ele dá o Pfam e o eggNOG já cobrem. Rodar por último, comparando.
- **Tratar SF090/SF118/SF119 como réplicas biológicas** antes do teste H3.
- **Qualquer submissão a banco público** antes de confirmar os nomes de espécie no `config.yaml` — pus valores conservadores de propósito (`Saccharomycetales sp.` para SF104, porque a família **não** está firmada pelos nossos dados).

---

## 8. Um ponto para a reunião que não é técnico

O projeto já tem um resultado que **não depende** de nenhuma dessas hipóteses dar certo: a verificação de identidade de amostra pegou **uma troca de tubo e uma mistura** em quatro amostras. E quantificou por que isso passa despercebido — em *Ogataea*, **22 espécies ficam dentro de 98% na D1/D2**, o marcador usado para nomear isolados, enquanto o ITS separa a 92,6%.

Isso é útil à comunidade, a maioria dos laboratórios não faz essa checagem, e já está em dados. Como capítulo de TCC é forte. Vale apresentar como resultado, não como contratempo.
