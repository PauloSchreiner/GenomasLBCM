# Análise taxonômica — *Ogataea* sp. R0003 (tubo submetido como SF109)

**Data:** 01/12/2026
**Identificador proposto:** ***Ogataea* sp. R0003** — `R0003` é o código do
fornecedor (CT185-013R0003) para o tubo submetido como SF109. É rastreável ao
dado bruto e não propaga o rótulo de isolado, que está errado.

---

## 1. Conclusão

O organismo **não é *Ogataea cecidiorum***, apesar de a D1/D2 bater com o
material-tipo. **Três evidências independentes** convergem para espécie
distinta, provavelmente não descrita.

| Evidência | Valor | Limiar de conspecificidade | Veredito |
|---|---|---|---|
| D1/D2 vs tipo CBS 11522 | **99,64%** (563 aln, 2 mm) | ~99–100% | compatível — **mas não discrimina** |
| **ITS vs tipo CBS 11522** | **90,26%** (657 aln, 64 mm, 86 gaps) | >99% | **NÃO é a mesma espécie** |
| **ANI vs 12 genomas de *Ogataea*** | **máx. 82,15%** | 95% | **nenhuma espécie sequenciada** |

O padrão é diagnóstico: **a D1/D2 casa com o tipo e o ITS não.** O marcador que
foi usado para nomear os isolados é justamente o que não resolve.

---

## 2. Por que a D1/D2 não serve neste caso

Os hits da D1/D2 do genoma contra o `core_nt`:

```
Pichia sp. BZ159                     100%   (não descrita)
Pichia sp. HA1559                    100%   (não descrita)
Pichia / Ogataea trehalophila         99%   -> 1 genoma
Ogataea cecidiorum                    99%   -> 0 genomas
Ogataea salicorniae                   99%   -> 1 genoma
Ogataea methanolica                   99%   -> 2 genomas
Pichia methanolica                    99%
```

**Cinco espécies nomeadas dentro de 1%**, e os melhores hits são espécies **não
descritas**. Complexo críptico para esse marcador.

O ITS, em contraste, deu 89–91% aos melhores hits (*O. methanolica*,
*O. degrootiae*) — divergência que discrimina.

---

## 3. ANI contra o painel de *Ogataea*

Painel de **um representante por espécie** (12 espécies). Critério deliberado:
com 146 montagens no gênero concentradas em poucas espécies — *haglerorum*
sozinha tem 24 — selecionar "N melhores por N50" encheria o painel com uma
espécie e não discriminaria nada.

```
Ogataea salicorniae        82,15%   3471/4600 fragmentos
Ogataea trehalophila       81,11%   3266/4600
Ogataea methanolica        80,57%   3156/4600
Ogataea arabinofermentans  77,44%   1168/4600
Ogataea sonorensis         77,43%   1015/4600
```

*O. cecidiorum* **não entrou no painel: tem 0 genomas publicados.** Logo o ANI
diz "não é nenhuma das sequenciadas" — não testa *cecidiorum* diretamente.
Quem testa *cecidiorum* é o ITS do material-tipo (seção 1).

**Ressalva de método:** a cobertura de fragmentos cai junto com o ANI
(3471/4600 na melhor, 1015/4600 na pior). O FastANI perde confiabilidade abaixo
de ~80%, e três dos cinco resultados estão perto desse piso. Os valores
sustentam "não é a mesma espécie" com segurança, mas **não** servem para ordenar
com precisão quem é o parente mais próximo. Para isso, filogenômica.

Arquivos: `provenance/ani_ogataea_R0003.txt`,
`provenance/painel_referencias_ogataea.tsv`

---

## 4. O que a literatura diz sobre o gênero

Dois pontos que sustentam o problema encontrado:

- *Ogataea* é reconhecidamente **heterogêneo e contém pelo menos cinco gêneros
  não descritos**; análise abrangente exige multi-locos de todas as espécies
  conhecidas.
- Das 25 espécies levantadas naquele trabalho, **a maioria foi descrita com UM
  só marcador (D1/D2)**, e raramente dois. O problema não é local — é
  estrutural no gênero.

**Marcadores dos trabalhos multigene de *Ogataea*:** LSU rRNA, SSU rRNA,
**EF-1α (TEF1)** e **SSU rRNA mitocondrial**. Não são os ACT1/RPB1/RPB2 típicos
de outros grupos.

Referências:
- Phylogenetics, Biogeography, and Ecology of Methylotrophic Yeasts of the
  Heterogeneous Genus *Ogataea* — https://link.springer.com/article/10.1134/S002626171804015X
- Systematics of methanol assimilating yeasts from multigene sequence analysis
  — https://academic.oup.com/femsyr/article/10/3/353/576679
- *Ogataea cecidiorum* sp. nov. — https://www.academia.edu/118327060/
- Methylotrophic yeasts near *Ogataea polymorpha* — https://academic.oup.com/femsyr/article/10/5/631/602394

---

## 5. Material-tipo disponível no GenBank

*O. cecidiorum* (CBS 11522) — 10 sequências:

| Acesso | Marcador | Nota |
|---|---|---|
| `NR_155585.1` | ITS, 717 nt | **from TYPE material** |
| `NG_058358.1` | LSU 28S, 906 nt | RefSeq de tipo |
| `MH463236.1` | **TEF1**, 467 nt | elongation factor 1-α |
| `KY108670.1` / `KY104392.1` | LSU / SSU | cultura CBS:11522 |

Contagem de sequências por espécie candidata: *methanolica* 13.979,
*salicorniae* 30, *trehalophila* 26, *degrootiae* 12, **cecidiorum 10**.

**Limite prático para o multi-locos:** D1/D2 e ITS têm boa cobertura entre as
espécies descritas; TEF1 é esparso; SSU mitocondrial pior. A análise será
desbalanceada — muitas espécies com dois locos, poucas com quatro. Não
invalida, mas o desenho precisa declarar quais espécies entram em qual partição.

Sequências salvas em `entregas/ogataea_R0003/`.

---

## 6. Onde o genoma é vantagem assimétrica

Duas coisas que a abordagem multi-locos clássica não permite:

1. **Extrair qualquer marcador retroativamente**, sem nova PCR. Se o campo
   adotar outro loco, está no genoma.
2. **Filogenômica contra os 12 genomas de *Ogataea*** — centenas de genes em
   vez de quatro, com suporte estatístico.

A filogenômica **não substitui** os marcadores: para descrição formal são
necessários locos comparáveis às espécies-tipo, que em geral só têm D1/D2 e
ITS. Mas resolve a posição no gênero com rigor, e sustentaria a afirmação de
espécie nova ou de pertencer a um dos gêneros não descritos.

---

## 7. Próximos passos, por retorno

1. **Filogenômica contra os 12 genomas de *Ogataea*** — painel já baixado,
   módulo escrito
2. **Extrair TEF1 do genoma** e comparar com os ortólogos-tipo — terceiro
   marcador independente; viável por homologia, sem anotar o genoma inteiro
3. **Mitogenoma** — dá o SSU mitocondrial, o quarto marcador do padrão da
   literatura, e é publicável por si; regra escrita
4. **Primers para identificar o isolado** — segue sendo o que destrava a
   publicação, porque sem designação de cepa nada disso é publicável

## 8. Ressalvas que precisam acompanhar qualquer conclusão

- A análise vale para **um** isolado. Os 17 isolados do laboratório rotulados
  *O. cecidiorum* são independentes entre si; D1/D2 idêntica significa
  "indistinguíveis por D1/D2", não "mesma espécie". **Este genoma não
  reclassifica os outros 16** — serve de referência para testá-los depois.
- Não se sabe **qual** isolado gerou este genoma. Suspeitos por contexto de
  placa: SF107, SF108, SF110 (mesma corrida, 2025-10-22).
- Sem designação de cepa, não há cruzamento possível com morfologia e fenótipo.
- "Espécie não descrita" é a hipótese compatível, **não demonstrada**: restam
  ~39 espécies de *Ogataea* sem genoma que não foram testadas por ANI, e o
  teste direto contra *cecidiorum* foi só por ITS e D1/D2.
