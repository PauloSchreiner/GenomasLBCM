# SF072 é um híbrido? — análise e teste da hipótese

**Atualizado:** 02/12/2026 (testes executados; substitui a versão de 01/12)

**Resposta curta:** não. Mas o teste expôs um **erro de método que invalida
outra conclusão do projeto** — a de que SF118 havia sido descartado como fonte
do organismo dominante de SF072.

---

## 1. As três leituras da hipótese

"Híbrido" e "mistura" produzem a **mesma** aparência numa montagem: dois
conjuntos de sequência divergente no mesmo FASTA. Nenhuma métrica de montagem
os separa. O que separa é a **razão de cobertura** e a **estrutura dos alelos
nas reads** — num híbrido os dois subgenomas estão no mesmo núcleo, em cópia
igual; numa mistura estão em células diferentes, em abundâncias arbitrárias.

| Hipótese | Veredito | Fundamento |
|---|---|---|
| **H1** híbrido basidiomiceto × *Wickerhamomyces* | **rejeitada** | cobertura 13:1; DNA humano na mesma fração; ~500 Ma de divergência; tamanho do genoma; rDNA fragmentado |
| **H2** o dominante é alodiploide | **rejeitada** | BUSCO D = 0,1%; genoma de 1n; heterozigosidade estimada ~0,01% |
| **H3** F1 ou mosaico entre linhagens próximas | **rejeitada pelo teste** | heterozigose medida de 0,0053%, 20–200× abaixo de diploide heterozigoto, e agrupada em repetição colapsada |

H1 e H2 estão detalhadas na seção 6. H3 era a que sobrevivia e exigia teste.

---

## 2. O teste de H3 — espectro de frequência alélica

Reads mapeadas de volta na **própria** montagem (descontaminada). A posição do
pico do histograma de VAF separa as hipóteses: 0,5 = híbrido ou diploide
heterozigoto; razão de abundância = mistura; sem pico = haploide/homozigoto.

| | |
|---|---|
| Reads mapeadas | 97,87% (91,59% em par próprio) |
| Cobertura típica | **210×** nos contigs ≥50 kb |
| SNPs bialélicos úteis | 1.266 (janela 84–420×) |
| **Moda do histograma** | **0,45–0,50** |
| Sítios em 0,40–0,60 | 482 (38,1%) |
| Sítios em 0,03–0,15 (assinatura de mistura) | 17 (1,3%) |
| **Densidade de heterozigotos** | **80,6 sítios/Mb = 0,0081%** |

A moda **está** em 0,5. Mas o pico não é o número que decide: **a densidade é.**

### Por que isso não é híbrido

**0,0081% é 20–200× abaixo** do que um diploide heterozigoto de levedura
apresenta (0,1–1%, isto é 1.000–10.000 sítios/Mb). E os sítios estão
**agrupados**, não dispersos:

- 50 de 1.123 janelas de 10 kb concentram **90,2%** dos sítios
- **22%** dos sítios caem em contigs com cobertura acima de 1,5× a típica —
  repetição colapsada. O caso extremo é `NODE_79`, 6,3 kb a **1.258× = 6× a
  típica**, ou seja ~6 cópias colapsadas num contig, com 34 sítios "heterozigotos"
- densidade nos 29 contigs **grandes** (≥100 kb, 10,03 Mb): **52,9/Mb**;
  nos contigs <10 kb: **208,7/Mb** — 4× maior, porque contig pequeno é repetição

Heterozigose real é **dispersa pelo genoma**. Agrupada em repetição e em contig
de cobertura múltipla, é **colapso de parálogo**: cópias divergentes do mesmo
locus empilhadas num consenso único produzem VAF de 0,5 sem heterozigose nenhuma.

O fecho: as janelas divergentes contra SF118 contêm **14,5% dos sítios
heterozigotos em 0,9% do genoma** — enriquecimento de 16×. Os mesmos poucos
locos são simultaneamente "heterozigotos" e "divergentes". Essa é a assinatura
de paralogia colapsada, não de hibridação.

---

## 3. O que o teste expôs — e isto é mais importante

### 3.1 Os "4.895 diferenças" não são divergência

O relatório de entrega usa este argumento para descartar SF118 como fonte do
dominante de SF072:

> 11.760.885 bases alinhadas · identidade 99,9758% · **4.895 diferenças
> (0,0416%)**. Os QV das duas montagens prediriam ~0,007% se fosse o mesmo DNA.
> O observado é seis vezes maior — divergência de linhagem. **SF118 descartado.**

O número reproduz exatamente (203 alinhamentos, 11.760.885 nt, 4.895, 0,0416%).
Mas ele é o **NM do minimap2, que é distância de edição** — um indel de 100 bp
conta 100. Decompondo os alinhamentos sintênicos longos:

| componente | valor |
|---|---|
| **substituições** | **287** → **0,00255%** |
| indels | 41 eventos, 2.513 bp |
| …dos quais corridas de `n` | **536 bp (21%)** — gap de scaffold |
| alinhamentos curtos (<20 kb) | 137 aln, 342 kb, 952 dif (0,2784%) — repetição |

**Gap de scaffold alinhado contra sequência real produz indel longo que é
artefato de montagem, não divergência biológica.** Os maiores indels são quase
inteiramente corridas de `n` (100, 99, 97 n's).

### 3.2 A divergência real fica abaixo do piso de erro das montagens

| | |
|---|---|
| Substituições SF072 × SF118 | **0,00255%** |
| Piso de erro: SF118 QV 44,56 | 0,00350% |
| Piso de erro: SF072 QV 45,19 | 0,00303% |
| **Soma esperada só por erro de consenso** | **0,00653%** |

**O observado é 2,6× ABAIXO do piso de erro.** E é concentrado:

| | substituições | divergência |
|---|---|---|
| global | 287 | 0,00255% |
| excluindo as 2 piores janelas | 87 | 0,00078% |
| excluindo as 5 piores janelas | 35 | 0,00031% |

**1.100 de 1.123 janelas de 10 kb têm ZERO substituições.**

### 3.3 Consequência

**O argumento que descartou SF118 não se sustenta.** A divergência de
substituição entre o dominante de SF072 e SF118 está abaixo da resolução das
próprias montagens — o genoma **não consegue distinguir os dois**.

E como "SF090 é o candidato restante" foi derivado de "SF118 descartado", essa
inferência cai com ele.

**O que o dado sustenta hoje:** o dominante de SF072 pertence ao grupo não
descrito que inclui SF090, SF118 e SF119, e **o genoma não identifica qual**.
Coerente com o que já estava registrado — a D1/D2 de SF118 é idêntica à de
SF090 e 99,65% à de SF119.

**O que o dado NÃO sustenta:** afirmar que são a mesma cepa. Duas ressalvas:

1. Resta divergência **localizada**. O `NODE_19` de SF118 (221 kb) alinha ao
   `NODE_3` de SF072 com NM de 1.101 em 221.875 nt (~0,50%), e duas janelas de
   10 kb carregam 100 substituições cada. Isso precisa ser checado — pode ser
   parálogo mal alinhado, região hipervariável, ou divergência real num trecho.
2. Se SF090 e SF118 forem cepas quase idênticas entre si, nenhum genoma
   distinguiria qualquer um dos dois como fonte.

**Para a bancada:** não assumir que a contaminação de SF072 veio de SF090. A
origem pode ser SF118, SF090 ou SF119, e a análise de genoma não decide.

---

## 4. Erros meus neste ciclo

Registrados porque cada um produziu um resultado de aparência normal.

1. **Teto de profundidade fixo em 200×.** A cobertura real é 210× — os "43×"
   dos nomes de contig são cobertura de **k-mero do SPAdes sobre o conjunto
   downsampled**, não cobertura de base das reads limpas. O teto descartou
   1.749 de 3.575 variantes e deixou só a fração de **baixa** cobertura:
   repetição, contaminante e minoria. O histograma resultante tinha moda em
   0,20–0,25 e não descrevia o genoma. A janela agora sai da mediana dos
   contigs ≥50 kb; o `-d` do mpileup subiu de 300 para 2000.

2. **Indel contado por base.** Herdei a métrica do NM sem decompor, e isso é
   o que inflou a divergência por mais de uma ordem de grandeza — ver 3.1.

3. **Veredito que não olhava o pico.** O script declarou "sem pico
   intermediário" num histograma cujo pico estava em 0,20–0,25, porque a regra
   testava frações em janelas fixas. Passa a reportar a moda. E dispersão de
   74 foi rotulada "moderada" porque o teste de excesso de janelas vazias não
   dispara com média baixa — sob Poisson com média 0,26 já se esperam 77% de
   janelas vazias.

4. **Cruzei coordenadas de montagens diferentes.** Comparei janelas em
   coordenadas de SF118 (alvo do minimap2) com sítios em coordenadas de SF072,
   e os nomes `NODE_n` colidem entre montagens. Deu "0% de sobreposição", que
   eu quase reportei como achado. Refeito com SF072 como alvo nos dois: a
   sobreposição real é de 14,5%, enriquecimento de 16×.

---

## 5. Comandos

```bash
bash scripts/hibridacao/run_teste_hibrido.sh SF072 SF118
```

Vale rodar em **SF118** também (sem o segundo argumento): é genoma válido da
entrega, e a mesma pergunta de ploidia se aplica a ele.

Saídas: `results/07_hibridacao/SF072/` — `espectro_alelico.txt`,
`espectro_alelico_sitios.tsv`, `blocos_coords_SF072.txt`, `cobertura_por_contig.tsv`.

---

## 6. H1 e H2 — detalhamento

### H1: híbrido entre o basidiomiceto pretendido e o dominante

Quatro evidências independentes, cada uma suficiente.

- **Cobertura 13:1** (dominante ~43× de k-mero contra 3,3× da região do
  basidiomiceto). Num híbrido os dois subgenomas estão no mesmo núcleo em cópia
  única cada, e a cobertura é igual. Nem aneuploidia salva: perderia
  **cromossomos inteiros**, visíveis a 0× ou 1:1, não um genoma inteiro
  uniformemente a 7% com seu próprio rDNA.
- **A fração de baixa cobertura contém DNA humano** — 7 contigs humanos, 6 de
  *Debaryomyces*, 2 bacterianos, 2 basidiomicetos. DNA humano não é parceiro de
  híbrido. Aquela camada é contaminação.
- **~500–600 Ma** entre Ascomycota e Basidiomycota. Os híbridos fúngicos
  documentados ficam dentro do gênero ou entre gêneros irmãos.
- **Tamanho**: 13,00 Mb estimados por k-meros. *Wickerhamomyces* (~13 Mb) +
  *Papiliotrema* (~20 Mb) daria ~33 Mb.
- **rDNA fragmentado**, não duplicado: fragmentos de 18S a 1,7–3,3× e nenhuma
  LSU montável. Híbrido teria dois arrays íntegros em cobertura alta.

### H2: o dominante é alodiploide

- **BUSCO `Duplicated` = 0,1%** em SF118 (mesma espécie). Alodiploide retém
  duas cópias divergentes de quase todo ortólogo de cópia única e vai a 50–90%.
- **Genoma de 1n**: 13,69 Mb estimados em SF118, 13,00 em SF072. Alodiploide de
  duas leveduras de ~13 Mb daria ~26 Mb, porque a estimativa conta k-meros
  **distintos**.
- **Heterozigosidade estimada ~0,01%** — ordens de grandeza abaixo.

> Ressalva sobre o terceiro item: valores de 0,007–0,015% são baixos até para
> diploide homozigoto e sugerem genoma **haploide**, caso em que o parâmetro do
> GenomeScope (rodado com `p=2`) absorve erro e k-mero de contaminante. Não
> sustento conclusão nele. Os dois primeiros itens não dependem dele, e a
> medição direta da seção 2 confirma: 0,0053% nos contigs grandes.
