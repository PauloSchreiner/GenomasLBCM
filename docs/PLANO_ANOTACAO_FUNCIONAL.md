# Plano: anotação funcional pesada

**Escrito em:** 19/12/2026
**Pré-requisito:** anotação estrutural das três amostras — **concluída**
**Glossário:** termos novos deste documento estão em `docs/GLOSSARIO.md`, seção 2 e 12

---

## 1. O número que esta etapa existe para reduzir

Medido antes de começar, nas três amostras:

| Amostra | proteínas | **"hypothetical protein"** | % |
|---|---|---|---|
| SF104 | 5.544 | 4.250 | **76,7%** |
| SF118 | 5.501 | 4.356 | **79,2%** |
| SF109 (R0003) | 5.574 | 4.606 | **82,6%** |

Oito em cada dez genes não têm função atribuída. **Essa é a métrica de sucesso**,
e vai ser medida de novo depois de cada etapa — não por estética, mas porque é a
única forma de saber se a etapa mais cara valeu o custo.

### O que já está anotado, e o que está zerado

| Coluna da tabela | SF104 | SF118 | SF109 | de onde vem |
|---|---|---|---|---|
| `Product` | 5.544 | 5.501 | 5.574 | ✓ (mas 77–83% é "hypothetical") |
| `PFAM` | 4.668 | 4.544 | 4.597 | ✓ já rodou |
| `BUSCO` | 1.709 | 1.620 | 1.646 | ✓ já rodou |
| `Name` | 1.098 | 966 | 820 | ✓ parcial |
| `Protease` (MEROPS) | 196 | 180 | 177 | ✓ já rodou |
| `CAZyme` (dbCAN 14.0) | 146 | 119 | 123 | ✓ já rodou |
| **`EggNog`** | **0** | **0** | **0** | eggNOG-mapper |
| **`COG`** | **0** | **0** | **0** | eggNOG-mapper |
| **`GO Terms`** | **0** | **0** | **0** | eggNOG-mapper + InterProScan |
| **`InterPro`** | **0** | **0** | **0** | InterProScan |
| **`EC_number`** | **0** | **0** | **0** | eggNOG-mapper + InterProScan |
| **`Secreted`** | **0** | **0** | **0** | secretoma — ver §6 |
| **`Membrane`** | **0** | **0** | **0** | secretoma — ver §6 |

> **Correção de um registro anterior.** Em notas de dezembro eu escrevi que "o
> dbCAN não foi baixado". **Estava errado**: ele veio dentro do banco do
> funannotate (`data/dbs/funannotate/dbCAN.hmm`, 130 MB) e a busca de CAZymes
> **já rodou** em 09/12, com dbCAN versão 14.0. Os 146/119/123 CAZymes da tabela
> acima são reais. O que falta de CAZyme é só o **cruzamento com o secretoma**.

---

## 2. As quatro etapas, e por que nesta ordem

A ordem não é arbitrária: é **do maior ganho por hora para o menor**, e deixa a
ferramenta mais cara por último justamente para poder medir o que ela acrescenta
**além** do que já se obteve de graça.

### Etapa 0 — `hmmpress` do InterProScan *(pré-requisito, descoberto na auditoria)*

A distribuição do InterProScan (35 GB, versão 5.78-109.0) tem **4.333 arquivos
`.hmm` e apenas 2 `.h3f`** — ou seja, os modelos **não estão comprimidos**. Sem
rodar `setup.py` uma vez, o InterProScan falha ou roda absurdamente devagar.

```bash
python3 setup.py -f interproscan.properties
```

*Custo: ~30–60 min, uma vez só. Nenhum resultado científico — é encanamento.*

### Etapa 1 — eggNOG-mapper *(maior ganho esperado)*

Atribui função por **ortologia**: encontra o grupo de ortólogos a que a proteína
pertence e herda dele nome, COG, termos GO e número EC. É o que mais reduz
"hypothetical", porque não exige que a proteína tenha um domínio reconhecível —
basta ter parente anotado.

```
eggnog-mapper 2.1.15  ·  banco de 48 GB já baixado  ·  DIAMOND
```

**Por que a 2.1.15 e não a 3.0.0b6:** o banco baixado (`eggnog.db`,
`eggnog_proteins.dmnd`, `eggnog.taxa.db`) é o layout da série 2.x. A 3.0.0b6 é
beta e pode esperar outro formato. Fixar versão estável que casa com o dado.

*Custo estimado: ~1 h para as três (DIAMOND é rápido).*

### Etapa 2 — antiSMASH *(pergunta diferente, não é redução de "hypothetical")*

Procura **agrupamentos gênicos de metabólito secundário** — conjuntos de genes
fisicamente vizinhos que, juntos, produzem um composto (policetídeo, peptídeo
não-ribossomal, terpeno). Não anota proteína isolada; anota **região**.

É a única etapa que pode render um achado biotecnológico direto, e é barata.

> **Risco de versão a resolver na primeira execução:** o banco em
> `data/dbs/antismash` tem um diretório `mite`, que é **adição da versão 8**, mas
> o `pfam` dele é **35.0**, que é o da versão 7. Sinais conflitantes. O antiSMASH
> confere a versão do banco na inicialização e falha com mensagem clara — então a
> estratégia é tentar **8.0.4** e cair para **7.1.0** se ele reclamar, registrando
> qual funcionou. Não vale adivinhar.

*Custo estimado: ~30 min para as três.*

### Etapa 3 — InterProScan *(a mais cara; medir o ganho marginal)*

Agrega **treze** bancos de assinatura de domínio (Pfam, PANTHER, Gene3D, CDD,
SUPERFAMILY, HAMAP, NCBIfam, FunFam, AntiFam…) e devolve InterPro accessions e
termos GO.

**Sobreposição com o que já temos:** o Pfam dela é o mesmo Pfam que já rodou, e
os GO se sobrepõem aos do eggNOG. Por isso ela vai **por último** — o número que
interessa é quanto ela reduz "hypothetical" *além* da Etapa 1. Se o ganho
marginal for pequeno, fica registrado que não compensa repetir em trabalhos
futuros.

**Roda no host, não em container.** O biocontainers só tem a versão **5.59-91.0**,
que não casa com os dados 5.78-109.0 baixados. A distribuição extraída traz
`interproscan.sh`, `lib/` e `data/` próprios, e o host tem **Java 21** — que é a
forma de execução suportada pelo projeto InterProScan.

*Custo estimado: 4–10 h para as três. PANTHER e Gene3D dominam o tempo.*

### Etapa 4 — reconsolidar com `funannotate annotate`

O funannotate **consome** as saídas das etapas anteriores e reescreve a tabela de
anotação e o `.gbk` de submissão:

```
funannotate annotate --eggnog <emapper.annotations> \
                     --iprscan <iprscan.xml> \
                     --antismash <regions.gbk> ...
```

Sem esta etapa as análises ficam como arquivos soltos e **não entram** na
anotação oficial do genoma.

> **Armadilha já documentada e que vai morder de novo:** o funannotate 1.8.9
> **ignora o `-o`** e deriva o diretório de saída da localização do GFF, enquanto
> imprime "completed successfully". A regra já existente trata isso realocando
> `annotate_results`; a nova tem de fazer o mesmo.

---

## 3. A medição do ganho marginal

Depois de cada etapa, a mesma conta da §1, para as três amostras:

| ponto de medida | o que responde |
|---|---|
| base (hoje) | 76,7 / 79,2 / 82,6% hipotéticas |
| após eggNOG | quanto a ortologia sozinha resolve |
| após eggNOG + InterProScan | **quanto a ferramenta cara acrescenta** |

Também medido por amostra: quantas proteínas ganharam `COG`, `GO`, `EC`,
`InterPro`, e **quantas receberam função por mais de uma via** (concordância
entre eggNOG e InterProScan é evidência mais forte que qualquer uma sozinha).

Script: `scripts/anotacao/mede_cobertura.py` (a escrever), gravando um TSV por
ponto de medida para a comparação ser reproduzível e não uma leitura de olho.

---

## 4. Custo total e sequência de execução

| Etapa | Tempo | Pode rodar em paralelo? |
|---|---|---|
| 0 · `hmmpress` | 30–60 min | — (pré-requisito da 3) |
| 1 · eggNOG | ~1 h | sim, com a 0 |
| 2 · antiSMASH | ~30 min | sim |
| 3 · InterProScan | 4–10 h | depois da 0 |
| 4 · reconsolidação | ~1 h | depois de 1, 2 e 3 |

**Total: 7–13 h**, a maior parte em InterProScan. Disco: 1,4 TB livres, nenhum
banco novo a baixar. Núcleos: 22 (o vizinho ainda não voltou).

---

## 5. O que NÃO está neste plano, e por quê

**Comparação com os genomas do painel.** Saber que SF104 tem 146 CAZymes só
significa alguma coisa contra um número de referência. A comparação
(SF104/SF118/SF109 contra as referências dos painéis filogenômicos) é a análise
que transforma contagem em afirmação — mas depende de anotar os genomas de
referência com o **mesmo** método, e isso é um projeto à parte. Fica registrado
como o passo seguinte natural.

**Qualquer afirmação biotecnológica.** Esta etapa produz **inventário**, não
conclusão. "Tem a enzima X" não é "degrada o substrato Y". A ponte entre as duas
é bancada, e está em `docs/PROJETO_HIPOTESES_E_BANCADA.md`.

---

## 6. O secretoma continua fora, e a razão mudou

As colunas `Secreted` e `Membrane` ficam **zeradas** mesmo depois destas quatro
etapas. O plano do secretoma (`docs/PLANO_SECRETOMA.md`) tem as duas decisões
resolvidas — DeepTMHMM2 sem cadastro, âncora GPI fora do número principal — mas
falta **construir o container com o commit fixado**.

O cruzamento **secretoma ∩ CAZymes** é provavelmente o achado funcional mais
interessante possível nestes genomas, e os 146/119/123 CAZymes já estão prontos
esperando por ele. Fica como a tarefa seguinte, depois destas quatro etapas.

---

## 7. Ressalva que precisa constar em qualquer texto que use estes números

A anotação funcional é **predita a partir de genes preditos**, e não há RNA-seq.
Os limites dos modelos de gene têm erro residual, e função atribuída por
ortologia herda qualquer erro de anotação do parente. Portanto:

- comparações **entre as nossas três amostras** são mais confiáveis que
  comparações com números publicados, porque o viés de método é o mesmo
- qualquer achado pontual que vá para o texto merece **curadoria manual** do
  modelo de gene antes
- "hypothetical protein" em 77–83% não é defeito nosso: é o normal para levedura
  ambiental sem transcriptoma, e precisa ser dito em vez de escondido
