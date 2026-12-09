# Relatorio de reprodutibilidade — GenomasLBCM

Gerado automaticamente em **2026-12-09 10:43:29** por `scripts/make_provenance_report.py`.
Nao editar a mao: regenere apos cada run.

## 1. Ambiente de execucao

| Item | Valor |
|---|---|
| Host | `fedora` |
| Sistema | Linux-6.19.14-108.fc42.x86_64-x86_64-with-glibc2.41 |
| CPUs visiveis | 24 |
| RAM total | 91 GB |
| Snakemake | 9.24.0 |
| Apptainer | apptainer version 1.5.3 |
| Python | Python 3.14.7 |

## 2. Versao do codigo

| Item | Valor |
|---|---|
| Branch | `refactor/organizacao` |
| Commit | `011652f8597b0173d4fc094130782f5d034332db` |
| Arvore limpa | NAO — ha alteracoes nao commitadas |

> **Atencao para reprodutibilidade:** havia alteracoes nao commitadas
> no momento desta run. O commit acima NAO descreve integralmente o
> codigo executado. Arquivos modificados:

```
?? .wrappers/
?? .wrappers_hib/
?? barrnap.bed
?? genome.fixedproducts
?? provenance/amostragem_cpu.txt
?? provenance/md5_entradas_pipeline.txt
?? provenance/md5_rawdata_fornecedor.txt
?? provenance/verificacao_entrega_2026-11-30_16-20-22.txt
?? run_detached.sh
?? run_detached.sh.bak
?? run_detached_template.sh
?? run_history/master_assembly_log.tsv
?? scratch_barcodes/
?? scratch_diag/
```

## 3. Amostras e parametros por amostra

Manifesto: `samples.tsv`

| sample | decontaminate_human | downsample_to | spades_mode | spades_k | cov_cutoff | filter_len | reference_genome | busco_lineage |
|---|---|---|---|---|---|---|---|---|
| SF104 | no | 4791122 | --isolate | auto | auto | 500 | none | saccharomycetes_odb12 |
| SF118 | no | 4573159 | --isolate | auto | auto | 500 | none | saccharomycetes_odb12 |

## 4. Parametros globais efetivos

Config carregado (em ordem, merge profundo): `config.yaml`, `config.server.yaml`

**fastp**

- `qual_threshold`: `20`
- `min_length`: `50`

**spades**

- `mode`: `--isolate`
- `mem_gb`: `24`

**filtering**

- `min_contig_length`: `500`

**busco**

- `lineage`: `saccharomycetes_odb10`

**kraken2**

- `db`: `data/dbs/kraken2`
- `mem`: ``

**genomescope**

- `kmer`: `21`
- `ploidy`: `2`
- `max_kmer_count`: `10000`
- `kmc_mem_gb`: `16`

### Determinismo

- Subamostragem: `seqtk sample -s 42` — semente fixa, logo o downsampling
  e' reproduzivel bit a bit.
- SPAdes e BUSCO nao sao semeados explicitamente; variacao residual entre
  execucoes e' possivel, ainda que marginal.

## 5. Ferramentas (versoes fixadas por container)

Toda ferramenta roda em container BioContainers com tag fixa — a tag e' o
registro de versao. Nenhuma ferramenta e' lida do ambiente do host.

| Ferramenta | Imagem |
|---|---|
| antismash | `docker://quay.io/biocontainers/antismash:8.0.4--pyhdfd78af_2` |
| aster | `docker://quay.io/biocontainers/aster:1.3--h9f5acd7_1` |
| barrnap | `docker://quay.io/biocontainers/barrnap:1.10.6--pl5321hdfd78af_0` |
| bcftools | `docker://quay.io/biocontainers/bcftools:1.21--h3a4d415_1` |
| blast | `docker://quay.io/biocontainers/blast:2.16.0--h66d330f_4` |
| busco | `docker://quay.io/biocontainers/busco:6.1.0--pyhdfd78af_2` |
| clipkit | `docker://quay.io/biocontainers/clipkit:2.7.0--pyhdfd78af_0` |
| dbcan | `docker://quay.io/biocontainers/dbcan:5.2.9--pyhdfd78af_0` |
| eggnog_mapper | `docker://quay.io/biocontainers/eggnog-mapper:2.1.9--pyhdfd78af_0` |
| emboss | `docker://quay.io/biocontainers/emboss:6.6.0--h0f19ade_14` |
| fastani | `docker://quay.io/biocontainers/fastani:1.34--hb66fcc3_7` |
| fastp | `docker://quay.io/biocontainers/fastp:1.3.6--h43da1c4_0` |
| funannotate | `docker://quay.io/biocontainers/funannotate:1.8.9--pyhdfd78af_3` |
| genomescope2 | `docker://quay.io/biocontainers/genomescope2:2.1.0--py313r44hdfd78af_0` |
| getorganelle | `docker://quay.io/biocontainers/getorganelle:1.7.7.1--pyhdfd78af_0` |
| hostile | `docker://quay.io/biocontainers/hostile:2.0.2--pyhdfd78af_0` |
| iqtree | `docker://quay.io/biocontainers/iqtree:3.1.4--h8471819_0` |
| kmc | `docker://quay.io/biocontainers/kmc:3.2.4--h5814d7d_6` |
| kraken2 | `docker://quay.io/biocontainers/kraken2:2.17.1--pl5321h077b44d_0` |
| mafft | `docker://quay.io/biocontainers/mafft:7.525--h031d066_1` |
| minimap2 | `docker://quay.io/biocontainers/minimap2:2.28--he4a0461_3` |
| multiqc | `docker://quay.io/biocontainers/multiqc:1.35--pyhdfd78af_1` |
| pypolca | `docker://quay.io/biocontainers/pypolca:0.4.0--pyhdfd78af_0` |
| quast | `docker://quay.io/biocontainers/quast:5.3.0--py313pl5321h5ca1c30_2` |
| ragtag | `docker://quay.io/biocontainers/ragtag:2.1.0--pyhdfd78af_2` |
| samtools | `docker://quay.io/biocontainers/samtools:1.21--h50ea8bc_0` |
| seqtk | `docker://quay.io/biocontainers/seqtk:1.5--h577a1d6_1` |
| spades | `docker://quay.io/biocontainers/spades:4.3.0--hde4eca7_1` |
| tidk | `docker://quay.io/biocontainers/tidk:0.3.3--hef77e2b_0` |
| trnascan | `docker://quay.io/biocontainers/trnascan-se:2.0.9--pl5321hec16e2b_3` |

### Digests das imagens efetivamente usadas (sha256, 12 primeiros)

| SIF | sha256 |
|---|---|
| `0562e27b88d7b3af3a365ac13f9c0c67.simg` | `e6c763f1361a` |
| `0c2d59f0c7f7e11866d10a0096020f67.simg` | `9322966fd6f1` |
| `167a3ffdbfa01132e16167a0522cfd28.simg` | `d446dc331a6a` |
| `23887798ff1535d3c99515c70f6d8ac8.simg` | `ba1c5ae40ff6` |
| `2e7b60f633ff2b2d884e5eb534a5b148.simg` | `9b10bde3c97a` |
| `317cf45b920f697c42d216656480cc7b.simg` | `55ae0ac6297d` |
| `5758f8c1b8d42cd2912d6d08468fdc3d.simg` | `7ec72381a1fa` |
| `5c3a434ff292d2c3578cd2517aea78ac.simg` | `fc74d02610d0` |
| `88509e7f4b5e300db69d4a6236950f70.simg` | `a90f9fdf75eb` |
| `922cff1a0a6682aab5afa4b35cd0fb20.simg` | `acac47bba11c` |
| `932000f371a2c13712313ebed5ec5fa0.simg` | `1831489fa1e4` |
| `95eb72966aa89fa48c029a1b54a36a12.simg` | `d89564abbb15` |
| `b009ed2f4281923d24fcb404b1cbfa65.simg` | `8cc25f42bbcc` |
| `b4af5f971b4031187e8e5ff64e024267.simg` | `f8aa3a5da7e3` |
| `b72f2fd129f84b09a5ae57467c6eaccb.simg` | `c563d7ec104b` |
| `bce352947771cd72aa91856178f7a1fc.simg` | `f36d36de67f3` |
| `dfb99f2051af0fd363ae90c8403dd863.simg` | `cd741a025800` |
| `e446044b018f85273818b5c5bb4ba3be.simg` | `e8e14526fde7` |
| `ea9023f5ddc9f6af95463e1b61611e6c.simg` | `32ca272839f9` |

## 6. Integridade dos dados de entrada

**Checksums do fornecedor (`data_md5.txt`)**

```
Unknown_CT185-013R0001_1.fq.gz: OK
Unknown_CT185-013R0001_2.fq.gz: OK
Unknown_CT185-013R0002_1.fq.gz: OK
Unknown_CT185-013R0002_2.fq.gz: OK
Unknown_CT185-013R0003_1.fq.gz: OK
Unknown_CT185-013R0003_2.fq.gz: OK
Unknown_CT185-013R0004_1.fq.gz: OK
Unknown_CT185-013R0004_2.fq.gz: OK
```

**Checksums dos arquivos consumidos pela pipeline**

```
1383feca59a7df39b4f37912b5b82f06  data/raw/SF072_1.fq.gz
78f58cbac7f39c701acc263e55871e33  data/raw/SF072_2.fq.gz
923e05227d5c6f317d20efed0fba8d99  data/raw/SF104_1.fq.gz
8740d25de1585a4ab0aff15f8e918b96  data/raw/SF104_2.fq.gz
2e8b9bd104b7e0dc62101b78151936f4  data/raw/SF109_1.fq.gz
e12ec70c727a37034c60dd6ab321564a  data/raw/SF109_2.fq.gz
7c624b1d01ed3e57c08158790f1ca955  data/raw/SF118_1.fq.gz
d6af6abfcf82c5390b1d2cf3dc4eb70d  data/raw/SF118_2.fq.gz
```

## 7. Metricas por amostra

Extrato do log longitudinal (`run_history/master_assembly_log.tsv`), que
mantem **todas** as runs acumuladas:

| Sample | Run_Timestamp | Total_Length_bp | N50 | BUSCO_C | BUSCO_D | Unclassified_Pct |
|---|---|---|---|---|---|---|
| boidinii | 2026-09-02_14-00-28 | 19104001 | 53764 | 98.0 | 0.2 | 23.19% |
| kudriavzevii | 2026-09-02_14-00-28 | 9979209 | 18279 | 84.4 | 0.2 | 0.26% |
| mrakii | 2026-09-02_14-00-28 | 12380319 | 93449 | 97.9 | 0.2 | 52.72% |
| pseudolambica | 2026-09-02_14-00-28 | 11347385 | 1709 | 47.9 | 3.0 | 86.98% |
| boidinii | 2026-09-02_14-00-28 | 19104001 | 53764 | 98.0 | 0.2 | 23.19% |
| kudriavzevii | 2026-09-02_14-00-28 | 9979209 | 18279 | 84.4 | 0.2 | 0.26% |
| mrakii | 2026-09-02_14-00-28 | 12380319 | 93449 | 97.9 | 0.2 | 52.72% |
| pseudolambica | 2026-09-02_14-00-28 | 11347385 | 1709 | 47.9 | 3.0 | 86.98% |
| blastobotrys_peoriensis | 2026-09-02_16-43-42 | 14101211 | 113706 | 88.1 | 0.3 | 26.11% |
| suhomyces_sequanensis | 2026-09-02_16-43-42 | 15225577 | 223875 | 99.5 | 0.2 | 55.98% |
| boidinii | 2026-09-02_14-00-28 | 19104001 | 53764 | 98.0 | 0.2 | 23.19% |
| kudriavzevii | 2026-09-09_14-35-16 | 9976373 | 18279 | 84.4 | 0.2 | 0.26% |
| mrakii | 2026-09-14_08-51-49 | 12380319 | 93449 | 97.9 | 0.2 | 52.72% |
| pseudolambica | 2026-09-09_14-38-58 | 11767720 | 3507 | 61.1 | 2.5 | 83.64% |
| blastobotrys_peoriensis | 2026-09-09_14-35-54 | 14100913 | 113706 | 88.0 | 0.3 | 26.96% |
| suhomyces_sequanensis | 2026-09-14_09-04-43 | 15225644 | 223875 | 99.5 | 0.2 | 56.42% |

_Log completo: 28 colunas x 16 runs._

## 8. Como reproduzir

```bash
# 1. bancos e containers
./setup.sh

# 2. a pipeline inteira
snakemake -s workflow/snakefile assemble \
  --configfile config.yaml config.server.yaml \
  --cores 24 --use-apptainer

# 3. regenerar este relatorio
python3 scripts/make_provenance_report.py \
  --configfile config.yaml config.server.yaml
```

Cada run tambem arquiva uma capsula em `run_history/capsules/run_<data>/`
com o config e o manifesto de amostras vigentes naquele momento, para o
caso de `results/` ser apagado.

