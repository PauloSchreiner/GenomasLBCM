# Checksums: o elo entre o dado entregue e o dado analisado

Estes dois arquivos amarram a análise ao dado **como foi recebido do
fornecedor**. São o único registro de que os FASTQ analisados são os FASTQ
entregues, e por isso são versionados apesar de pequenos.

| Arquivo | O que registra |
|---|---|
| `md5_rawdata_fornecedor.txt` | conferência dos checksums que o fornecedor enviou junto com a entrega (`CT185-013R000*`) |
| `md5_entradas_pipeline.txt` | md5 dos arquivos em `data/raw/` que de fato entraram na pipeline, já renomeados para `SF0*` |

**Por que os dois, e não um.** O primeiro confere a entrega contra o que o
fornecedor declarou; o segundo registra o que a pipeline consumiu. Entre um e
outro houve renomeação de `CT185-013R000N` para `SF0NN`, e **foi exatamente
nessa correspondência que estava o problema de identidade** descrito em
`DIAGNOSTICO_IDENTIDADE_AMOSTRAS.md`: o tubo submetido como SF109 era o R0003 e
não continha o organismo rotulado.

Os checksums não detectam troca de rótulo — o arquivo chegou íntegro, só estava
com o nome errado. O que os detecta é a verificação contra a D1/D2 de bancada.
Vale ter os dois registros justamente por medirem coisas diferentes:
**integridade do byte** e **identidade do organismo**.

## Os outros dois arquivos aqui

- `verificacao_entrega_*.txt` — saída de `scripts/verify_delivery.sh` na
  conferência de 30/11.
- `amostragem_cpu.txt` — amostragem do uso de CPU durante o planejamento, com o
  processo do outro usuário identificado por nome. É o registro de que a máquina
  estava compartilhada, e de onde saiu a decisão de limitar a 6 cores com
  `nice 19` e teto de cgroup.
