# Medicoes recalculadas

Gerado por `scripts/medicoes/recalcula_medicoes.py`. Cada numero dos
relatorios tem aqui o seu calculo e o seu arquivo de dado.

## bipart — Congruencia topologica concatenada x ASTRAL

| metrica | valor |
|---|---|
| taxons_identicos | True |
| biparticoes_concatenada | 14 |
| biparticoes_astral | 14 |
| compartilhadas | 14 |
| so_na_concatenada | 0 |
| so_no_astral | 0 |

## gCF — Concordancia de genes por ramo (gCF/sCF)

| metrica | valor |
|---|---|
| ramos | 14 |
| gCF_min | 34.5 |
| gCF_mediana | 71.9 |
| gCF_max | 97.6 |
| gCF_do_menor_clado_com_R0003 | 97.6 |

## tRNA — Codigo genetico: escore Leu x Ser do tRNA de anticodon CAG

| metrica | valor |
|---|---|
| tRNAs_com_anticodon_CAG | 3 |
| SF104 | Leu 77.1 / Ser 86.9 -> Ser (CUG-Ser1) -> tabela 12 |
| SF109 | Leu 74.9 / Ser 61.0 -> Leu (codigo padrao) -> tabela 1 |
| SF118 | Leu 60.2 / Ser 33.4 -> Leu (codigo padrao) -> tabela 1 |

## traducao — Exposicao do SF104 entre as tabelas 1 e 12

| metrica | valor |
|---|---|
| proteinas | 5348 |
| proteinas_que_diferem | 3199 |
| pct_proteinas | 59.8 |
| residuos | 2905736 |
| residuos_que_diferem | 9086 |
| pct_residuos | 0.313 |
| CUGs_mediana_por_proteina_afetada | 2 |

## genes_contaminantes — Genes anotados em contig contaminante

| metrica | valor |
|---|---|
| SF104 | 0/5544 genes (0.0%) em 0 contigs contaminantes |
| SF118 | 0/5501 genes (0.0%) em 0 contigs contaminantes |
| SF109 | 0/5574 genes (0.0%) em 0 contigs contaminantes |

## via_metanol — Via de utilizacao de metanol por amostra

| metrica | valor |
|---|---|
| SF109 | 7/7 enzimas; AOX presente 94.7% |
| SF104 | 6/7 enzimas; AOX AUSENTE |
| SF118 | 6/7 enzimas; AOX AUSENTE |

## estratos_cobertura — Estratos de cobertura de SF072

| metrica | valor |
|---|---|
| 0-1.5x | 1575 contigs, 984,403 nt |
| 1.5-6x | 77 contigs, 160,898 nt |
| 6-20x | 4 contigs, 17,789 nt |
| 20-35x | 1 contigs, 4,097 nt |
| 35-60x | 92 contigs, 11,621,567 nt |
| >60x | 54 contigs, 131,230 nt |

## painel — Cobertura do painel de material-tipo

| metrica | valor |
|---|---|
| especies_distintas | 59 |
| ITS | 59 (55 de tipo) |
| LSU | 56 (56 de tipo) |
| SSU | 42 (38 de tipo) |
| TEF1 | 34 (33 de tipo) |
| mtSSU | 22 (21 de tipo) |

## decomposicao_NM — Decomposicao do NM: substituicao x indel x gap de scaffold

| metrica | valor |
|---|---|
| alinhado_nt | 11418987 |
| NM_somado | 3943 |
| substituicoes | 325 |
| pct_substituicao | 0.00285 |
| indels_eventos | 46 |
| indels_bp | 2533 |
| pct_de_indel_que_e_gap_de_scaffold | 21.2 |

---

9 medicoes recalculadas, 0 puladas.

Medicao pulada precisa de saida da pipeline que vive em `results/` e
nao e' versionada - rodar na maquina onde a pipeline rodou.
