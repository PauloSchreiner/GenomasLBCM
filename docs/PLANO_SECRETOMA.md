# Plano: predição do secretoma

**Status:** planejado, não implementado
**Pré-requisito:** anotação estrutural concluída (proteoma predito)

---

## 1. Por que vale a pena neste projeto

O secretoma — o conjunto de proteínas que a levedura exporta para fora da
célula — é, para levedura selvagem de origem ambiental, provavelmente o achado
funcional mais interessante. São as enzimas com que o organismo ataca o
substrato onde foi isolado, e é o que diferencia funcionalmente uma espécie
nova de suas congêneres.

O cruzamento que mais interessa é **secretoma ∩ CAZymes**: enzimas secretadas
de degradação de carboidratos. É uma afirmação biológica concreta, e não apenas
uma lista de domínios.

## 2. Definição operacional

Secretoma não é "tem peptídeo sinal". A definição usada na literatura exige
três filtros em sequência:

1. **Peptídeo sinal presente** — a proteína entra na via secretora
2. **Sem domínio transmembrana fora da região do peptídeo sinal** — proteína com
   TM depois do sinal fica ancorada na membrana, não é secretada livremente
3. **Sem retenção no retículo** — motivos KDEL/HDEL na extremidade C indicam
   retenção no RE

Opcionalmente, um quarto filtro: **âncora GPI**, que prende a proteína à parede
celular. Dependendo da pergunta, proteínas de parede podem interessar ou não —
decidir explicitamente, não por omissão.

Pular o filtro 2 é o erro mais comum, e infla o secretoma com proteínas de
membrana.

## 3. A barreira técnica, e como contorná-la

As ferramentas canônicas têm licença acadêmica que **proíbe redistribuição**,
por isso não existem como container público:

| Ferramenta | Container? | Licença |
|---|---|---|
| SignalP 6.0 | não | acadêmica, exige cadastro |
| Phobius | não | acadêmica |
| TMHMM 2.0 | não | acadêmica |
| DeepTMHMM | não | acadêmica, via BioLib |
| **DeepSig 1.2.5** | **sim** | **aberta** |

Verificado em quay.io/biocontainers: `deepsig` existe (1.2.5), e `signalp`,
`phobius`, `tmhmm`, `tmbed`, `topcons`, `hmmtop` não têm container.

### Caminho recomendado

**Filtro 1 (peptídeo sinal): DeepSig 1.2.5, via container.**
Resolve a parte principal sem nenhuma barreira — é código aberto e já está
disponível. Mantém a pipeline inteiramente reprodutível.

**Filtro 2 (transmembrana): é o gargalo real.** Três opções, em ordem de
preferência:

- **(a) DeepTMHMM em container construído localmente.** Melhor acurácia atual.
  A licença acadêmica permite uso, só não permite redistribuir — construir uma
  imagem local (não publicada) é legítimo. Exige cadastro seu e uma definição
  de container no repositório, com o binário baixado em `setup.sh`.
- **(b) `tmhmm.py`** — reimplementação aberta do modelo TMHMM publicado,
  instalável por pip. Sem cadastro, container fácil de construir. Acurácia um
  pouco abaixo do DeepTMHMM, suficiente para o filtro.
- **(c) Heurística de hidrofobicidade** (janela de Kyte-Doolittle). Último
  recurso; documentar como aproximação e não como predição.

**Filtros 3 e 4:** KDEL/HDEL é busca de motivo em string — trivial, sem
dependência. Âncora GPI exige PredGPI ou NetGPI, ambos licenciados; tratar como
opcional.

## 4. Implementação prevista

```
proteoma predito (anotação)
        |
        v
  deepsig  ──> proteínas com peptídeo sinal
        |
        v
  predição TM ──> remove as com TM após o sinal
        |
        v
  filtro KDEL/HDEL ──> remove retidas no RE
        |
        v
  SECRETOMA  ──┬─> cruza com dbCAN  => CAZymes secretadas
               ├─> cruza com MEROPS => proteases secretadas
               └─> relatório
```

Regras novas em `workflow/rules/annotation.smk`:

- `deepsig_signalp` — peptídeo sinal sobre o proteoma
- `predict_tm` — domínios transmembrana
- `secretome_filter` — aplica os filtros em sequência e grava o FASTA
- `secretome_report` — contagens, cruzamento com dbCAN/MEROPS, e a fração do
  proteoma que é secretada (comparável entre as amostras)

Parâmetros em `config.yaml` sob `secretome:`, com o método de TM selecionável
para que a troca entre as opções (a)/(b)/(c) não exija editar regras.

## 5. Decisões — RESOLVIDAS em 16/12/2026

**1. Preditor de transmembrana: opção (a), DeepTMHMM — e sem cadastro.**

A barreira que justificava a opção (b) **deixou de existir**. O DeepTMHMM2 saiu em
outubro de 2026 e não exige cadastro nem chave:

```bash
pip install git+https://github.com/fteufel/DeepTMHMM2.git
```

Instala o CLI `dtm2`, baixa os pesos do GitHub na primeira execução (cache em
`~/.cache/deeptmhmm2/`) e aceita `--model-dir` para uso offline. Livre para uso
acadêmico; só uso comercial precisa de licença.

> **Ressalva de reprodutibilidade:** instalar por pip dentro do env conda quebra o
> padrão de "tudo em container" do projeto. A implementação deve construir um
> container pequeno com o **commit fixado** e os pesos embutidos, senão a análise
> deixa de ser reproduzível quando o repositório upstream mudar.

**2. Âncora GPI: fora do secretoma principal.**

Proteínas de parede celular **não** entram no número principal, que fica comparável
com a literatura. Se o preditor estiver disponível, reportar à parte como anexo.
Motivo: os trabalhos divergem sobre incluir ou não, e um número principal
comparável vale mais que um número mais completo e incomparável.

## 5b. O que ainda precisa de você

1. **Decidir a opção de TM.** Se aceitar fazer o cadastro acadêmico do
   DeepTMHMM, vamos pela (a) e a acurácia é a melhor disponível. Se preferir
   zero cadastro, a (b) resolve com perda pequena.
2. **Decidir sobre âncora GPI** — proteínas de parede celular entram no
   secretoma ou não? Afeta a comparação com números publicados.

## 6. Ressalva que precisa constar na publicação

O secretoma é **predito a partir de genes preditos**, e sem RNA-seq os modelos
de gene têm erro residual nos limites. Um peptídeo sinal depende da extremidade
N estar correta — justamente a parte mais sensível à predição do códon de
início. Portanto:

- o **tamanho** do secretoma é uma estimativa, não uma medida
- comparações entre as nossas amostras são mais confiáveis que comparações com
  números publicados, porque o viés de método é o mesmo
- achados pontuais relevantes (uma CAZyme secretada específica) merecem
  curadoria manual do modelo de gene antes de irem para o texto
