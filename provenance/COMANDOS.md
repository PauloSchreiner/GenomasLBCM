# Comandos da pipeline

Gerado por `scripts/proveniencia/coleta_comandos.py`.

As invocacoes reais ficam em `results/logs/` e em `.snakemake/`, ambos
fora do git. Este arquivo as traz para dentro, combinando o que a
ferramenta auto-reportou, os blocos de job do Snakemake e o molde
versionado de cada regra.

> **Para frente:** passar `-p` ao Snakemake faz ele imprimir o comando
> resolvido de cada job. Uma flag evita precisar reconstruir.

---

## 1. Comandos que a propria ferramenta gravou

Exatos. Nem toda ferramenta faz isso.

### `results/logs/02_spades_SF072.log`
```
/usr/local/bin/spades.py	-1	/home/paulo/GenomasLBCM/results/01c_downsample/SF072_1.fastq.gz	-2	/home/paulo/GenomasLBCM/results/01c_downsample/SF072_2.fastq.gz	-o	/home/paulo/GenomasLBCM/results/02_assembly/SF072	-t	6	-m	24	--isolate
```

### `results/logs/02_spades_SF104.log`
```
/usr/local/bin/spades.py	-1	/home/paulo/GenomasLBCM/results/01c_downsample/SF104_1.fastq.gz	-2	/home/paulo/GenomasLBCM/results/01c_downsample/SF104_2.fastq.gz	-o	/home/paulo/GenomasLBCM/results/02_assembly/SF104	-t	6	-m	24	--isolate
```

### `results/logs/02_spades_SF109.log`
```
/usr/local/bin/spades.py	-1	/home/paulo/GenomasLBCM/results/01c_downsample/SF109_1.fastq.gz	-2	/home/paulo/GenomasLBCM/results/01c_downsample/SF109_2.fastq.gz	-o	/home/paulo/GenomasLBCM/results/02_assembly/SF109	-t	6	-m	24	--isolate
```

### `results/logs/02_spades_SF118.log`
```
/usr/local/bin/spades.py	-1	/home/paulo/GenomasLBCM/results/01c_downsample/SF118_1.fastq.gz	-2	/home/paulo/GenomasLBCM/results/01c_downsample/SF118_2.fastq.gz	-o	/home/paulo/GenomasLBCM/results/02_assembly/SF118	-t	6	-m	24	--isolate
```

### `results/logs/phylo/iqtree_concat_ogataea.log`
```
iqtree3 -s results/phylogenomics/ogataea/trees/concat.super.fa -m LG+F+G4 -B 1000 --alrt 1000 -o OUTGROUP_Komagataella_phaffii,OUTGROUP_Kuraishia_capsulata -T 6 --prefix results/phylogenomics/ogataea/trees/concat -redo
```

### `results/logs/phylo/iqtree_genetrees_ogataea.log`
```
iqtree3 -S results/phylogenomics/ogataea/trimmed/aln -m LG+F+G4 -T 6 --prefix results/phylogenomics/ogataea/trees/genetrees -redo
```

---

## 2. Jobs executados, segundo o log do Snakemake

198 jobs distintos (regra + saida). Traz as substituicoes;
o comando resolvido se obtem cruzando com o molde da secao 3.

| regra | curingas | saida | threads |
|---|---|---|---|
| `all` | — | `—` | — |
| `annotate` | — | `—` | — |
| `annotation_proteome` | sample=SF104 | `results/03_annotation/SF104/SF104.gff3, results/03_annotation/SF104/SF` | — |
| `annotation_proteome` | sample=SF109 | `results/03_annotation/SF109/SF109.gff3, results/03_annotation/SF109/SF` | — |
| `annotation_proteome` | sample=SF118 | `results/03_annotation/SF118/SF118.gff3, results/03_annotation/SF118/SF` | — |
| `annotation_summary` | sample=SF104 | `results/qc_reports/SF104_annotation_summary.txt` | — |
| `annotation_summary` | sample=SF118 | `results/qc_reports/SF118_annotation_summary.txt` | — |
| `anotacao_funcional` | — | `—` | — |
| `assemble` | — | `—` | — |
| `busco` | sample=SF072, lineage=tremellomycetes_odb12 | `results/qc_reports/busco/SF072/short_summary.specific.tremellomycetes_` | 6 |
| `busco` | sample=SF104, lineage=saccharomycetes_odb12 | `results/qc_reports/busco/SF104/short_summary.specific.saccharomycetes_` | 6 |
| `busco` | sample=SF109, lineage=microbotryomycetes_odb12 | `results/qc_reports/busco/SF109/short_summary.specific.microbotryomycet` | 6 |
| `busco` | sample=SF118, lineage=saccharomycetes_odb12 | `results/qc_reports/busco/SF118/short_summary.specific.saccharomycetes_` | 6 |
| `busco` | sample=blastobotrys_peoriensis, lineage=saccharomycetes_odb10 | `results/qc_reports/busco/blastobotrys_peoriensis/short_summary.specifi` | 8 |
| `busco` | sample=boidinii, lineage=saccharomycetes_odb10 | `results/qc_reports/busco/boidinii/short_summary.specific.saccharomycet` | 4 |
| `busco` | sample=kudriavzevii, lineage=saccharomycetes_odb10 | `results/qc_reports/busco/kudriavzevii/short_summary.specific.saccharom` | 8 |
| `busco` | sample=mrakii, lineage=saccharomycetes_odb10 | `results/qc_reports/busco/mrakii/short_summary.specific.saccharomycetes` | 8 |
| `busco` | sample=pseudolambica, lineage=saccharomycetes_odb10 | `results/qc_reports/busco/pseudolambica/short_summary.specific.saccharo` | 8 |
| `busco` | sample=suhomyces_sequanensis, lineage=saccharomycetes_odb10 | `results/qc_reports/busco/suhomyces_sequanensis/short_summary.specific.` | 8 |
| `busco_proteome` | sample=SF104 | `results/qc_reports/busco_proteoma/SF104/resumo.txt` | 6 |
| `busco_proteome` | sample=SF109 | `results/qc_reports/busco_proteoma/SF109/resumo.txt` | 6 |
| `busco_proteome` | sample=SF118 | `results/qc_reports/busco_proteoma/SF118/resumo.txt` | 6 |
| `clean_spades_intermediates` | sample=blastobotrys_peoriensis | `results/02_assembly/blastobotrys_peoriensis/.cleaned` | — |
| `clean_spades_intermediates` | sample=boidinii | `results/02_assembly/boidinii/.cleaned` | — |
| `clean_spades_intermediates` | sample=kudriavzevii | `results/02_assembly/kudriavzevii/.cleaned` | — |
| `clean_spades_intermediates` | sample=mrakii | `results/02_assembly/mrakii/.cleaned` | — |
| `clean_spades_intermediates` | sample=pseudolambica | `results/02_assembly/pseudolambica/.cleaned` | — |
| `clean_spades_intermediates` | sample=suhomyces_sequanensis | `results/02_assembly/suhomyces_sequanensis/.cleaned` | — |
| `compile_run_history` | — | `run_history/run_latest.stamp` | — |
| `compile_run_history` | — | `run_history/run_latest.stamp, results/full_report.html` | — |
| `custom_report` | sample=SF072 | `results/qc_reports/SF072_assembly_summary.txt, results/qc_reports/SF07` | — |
| `custom_report` | sample=SF104 | `results/qc_reports/SF104_assembly_summary.txt, results/qc_reports/SF10` | — |
| `custom_report` | sample=SF109 | `results/qc_reports/SF109_assembly_summary.txt, results/qc_reports/SF10` | — |
| `custom_report` | sample=SF118 | `results/qc_reports/SF118_assembly_summary.txt, results/qc_reports/SF11` | — |
| `custom_report` | sample=blastobotrys_peoriensis | `results/qc_reports/blastobotrys_peoriensis_assembly_summary.txt, resul` | — |
| `custom_report` | sample=boidinii | `results/qc_reports/boidinii_assembly_summary.txt, results/qc_reports/b` | — |
| `custom_report` | sample=kudriavzevii | `results/qc_reports/kudriavzevii_assembly_summary.txt, results/qc_repor` | — |
| `custom_report` | sample=mrakii | `results/qc_reports/mrakii_assembly_summary.txt, results/qc_reports/mra` | — |
| `custom_report` | sample=pseudolambica | `results/qc_reports/pseudolambica_assembly_summary.txt, results/qc_repo` | — |
| `custom_report` | sample=suhomyces_sequanensis | `results/qc_reports/suhomyces_sequanensis_assembly_summary.txt, results` | — |
| `decontaminate_host` | sample=boidinii | `results/01b_decontam/boidinii_1.fastq.gz, results/01b_decontam/boidini` | — |
| `decontaminate_host` | sample=kudriavzevii | `results/01b_decontam/kudriavzevii_1.fastq.gz, results/01b_decontam/kud` | — |
| `decontaminate_host` | sample=mrakii | `results/01b_decontam/mrakii_1.fastq.gz, results/01b_decontam/mrakii_2.` | — |
| `decontaminate_host` | sample=pseudolambica | `results/01b_decontam/pseudolambica_1.fastq.gz, results/01b_decontam/ps` | — |
| `download_busco_lineage` | lineage=microbotryomycetes_odb12 | `data/dbs/busco/lineages/microbotryomycetes_odb12` | — |
| `download_busco_lineage` | lineage=saccharomycetes_odb10 | `data/dbs/busco/lineages/saccharomycetes_odb10` | — |
| `download_busco_lineage` | lineage=saccharomycetes_odb12 | `data/dbs/busco/lineages/saccharomycetes_odb12` | — |
| `download_busco_lineage` | lineage=tremellomycetes_odb12 | `data/dbs/busco/lineages/tremellomycetes_odb12` | — |
| `downsample_reads` | sample=SF072 | `results/01c_downsample/SF072_1.fastq.gz, results/01c_downsample/SF072_` | 2 |
| `downsample_reads` | sample=SF104 | `results/01c_downsample/SF104_1.fastq.gz, results/01c_downsample/SF104_` | 2 |
| `downsample_reads` | sample=SF109 | `results/01c_downsample/SF109_1.fastq.gz, results/01c_downsample/SF109_` | 2 |
| `downsample_reads` | sample=SF118 | `results/01c_downsample/SF118_1.fastq.gz, results/01c_downsample/SF118_` | 2 |
| `downsample_reads` | sample=blastobotrys_peoriensis | `results/01c_downsample/blastobotrys_peoriensis_1.fastq.gz, results/01c` | 2 |
| `downsample_reads` | sample=boidinii | `results/01c_downsample/boidinii_1.fastq.gz, results/01c_downsample/boi` | 2 |
| `downsample_reads` | sample=kudriavzevii | `results/01c_downsample/kudriavzevii_1.fastq.gz, results/01c_downsample` | 2 |
| `downsample_reads` | sample=mrakii | `results/01c_downsample/mrakii_1.fastq.gz, results/01c_downsample/mraki` | 2 |
| `downsample_reads` | sample=pseudolambica | `results/01c_downsample/pseudolambica_1.fastq.gz, results/01c_downsampl` | 2 |
| `downsample_reads` | sample=suhomyces_sequanensis | `results/01c_downsample/suhomyces_sequanensis_1.fastq.gz, results/01c_d` | 2 |
| `fastani` | sample=SF109 | `results/qc_reports/ani/SF109_ani.txt` | 4 |
| `fastp` | sample=SF072 | `results/01_clean_data/SF072_1.fq.gz, results/01_clean_data/SF072_2.fq.` | 2 |
| `fastp` | sample=SF104 | `results/01_clean_data/SF104_1.fq.gz, results/01_clean_data/SF104_2.fq.` | 2 |
| `fastp` | sample=SF109 | `results/01_clean_data/SF109_1.fq.gz, results/01_clean_data/SF109_2.fq.` | 2 |
| `fastp` | sample=SF118 | `results/01_clean_data/SF118_1.fq.gz, results/01_clean_data/SF118_2.fq.` | 2 |
| `fastp` | sample=blastobotrys_peoriensis | `results/01_clean_data/blastobotrys_peoriensis_1.fastq.gz, results/01_c` | 4 |
| `fastp` | sample=boidinii | `results/01_clean_data/boidinii_1.fastq.gz, results/01_clean_data/boidi` | 4 |
| `fastp` | sample=kudriavzevii | `results/01_clean_data/kudriavzevii_1.fastq.gz, results/01_clean_data/k` | 4 |
| `fastp` | sample=mrakii | `results/01_clean_data/mrakii_1.fastq.gz, results/01_clean_data/mrakii_` | 4 |
| `fastp` | sample=pseudolambica | `results/01_clean_data/pseudolambica_1.fastq.gz, results/01_clean_data/` | 4 |
| `fastp` | sample=suhomyces_sequanensis | `results/01_clean_data/suhomyces_sequanensis_1.fastq.gz, results/01_cle` | 4 |
| `fetch_ani_refs` | sample=SF109 | `data/referencias/SF109/lista.tsv` | — |
| `filter_contigs` | sample=SF072 | `results/02_assembly/SF072/scaffolds_filtered.fasta` | — |
| `filter_contigs` | sample=SF104 | `results/02_assembly/SF104/scaffolds_filtered.fasta` | — |
| `filter_contigs` | sample=SF109 | `results/02_assembly/SF109/scaffolds_filtered.fasta` | — |
| `filter_contigs` | sample=SF118 | `results/02_assembly/SF118/scaffolds_filtered.fasta` | — |
| `filter_contigs` | sample=blastobotrys_peoriensis | `results/02_assembly/blastobotrys_peoriensis/scaffolds_filtered.fasta` | — |
| `filter_contigs` | sample=boidinii | `results/02_assembly/boidinii/scaffolds_filtered.fasta` | — |
| `filter_contigs` | sample=kudriavzevii | `results/02_assembly/kudriavzevii/scaffolds_filtered.fasta` | — |
| `filter_contigs` | sample=mrakii | `results/02_assembly/mrakii/scaffolds_filtered.fasta` | — |
| `filter_contigs` | sample=pseudolambica | `results/02_assembly/pseudolambica/scaffolds_filtered.fasta` | — |
| `filter_contigs` | sample=suhomyces_sequanensis | `results/02_assembly/suhomyces_sequanensis/scaffolds_filtered.fasta` | — |
| `funannotate_annotate` | sample=SF104 | `results/03_annotation/SF104/04_annotate` | 6 |
| `funannotate_annotate` | sample=SF109 | `results/03_annotation/SF109/04_annotate` | 6 |
| `funannotate_annotate` | sample=SF118 | `results/03_annotation/SF118/04_annotate` | 6 |
| `funannotate_mask` | sample=SF104 | `results/03_annotation/SF104/02_masked.fasta` | 6 |
| `funannotate_mask` | sample=SF109 | `results/03_annotation/SF109/02_masked.fasta` | 6 |
| `funannotate_mask` | sample=SF118 | `results/03_annotation/SF118/02_masked.fasta` | 6 |
| `funannotate_predict` | sample=SF104 | `results/03_annotation/SF104/03_predict` | 6 |
| `funannotate_predict` | sample=SF109 | `results/03_annotation/SF109/03_predict` | 6 |
| `funannotate_predict` | sample=SF118 | `results/03_annotation/SF118/03_predict` | 6 |
| `funannotate_sort` | sample=SF104 | `results/03_annotation/SF104/01_sorted.fasta` | — |
| `funannotate_sort` | sample=SF109 | `results/03_annotation/SF109/01_sorted.fasta` | — |
| `funannotate_sort` | sample=SF118 | `results/03_annotation/SF118/01_sorted.fasta` | — |
| `genomescope` | sample=SF072 | `results/qc_reports/genomescope/SF072/summary.txt` | — |
| `genomescope` | sample=SF104 | `results/qc_reports/genomescope/SF104/summary.txt` | — |
| `genomescope` | sample=SF109 | `results/qc_reports/genomescope/SF109/summary.txt` | — |
| `genomescope` | sample=SF118 | `results/qc_reports/genomescope/SF118/summary.txt` | — |
| `getorganelle_setup` | — | `data/dbs/getorganelle/.configurado` | — |
| `hostile_decontam` | sample=SF072 | `results/01b_decontam/SF072_1.clean_1.fastq.gz, results/01b_decontam/SF` | 2 |
| `hostile_decontam` | sample=SF072 | `results/01b_decontam/SF072_1.clean_1.fq.gz, results/01b_decontam/SF072` | 2 |
| `hostile_decontam` | sample=SF104 | `results/01b_decontam/SF104_1.clean_1.fq.gz, results/01b_decontam/SF104` | 2 |
| `hostile_decontam` | sample=SF109 | `results/01b_decontam/SF109_1.clean_1.fastq.gz, results/01b_decontam/SF` | 2 |
| `hostile_decontam` | sample=SF118 | `results/01b_decontam/SF118_1.clean_1.fastq.gz, results/01b_decontam/SF` | 2 |
| `hostile_decontam` | sample=blastobotrys_peoriensis | `results/01b_decontam/blastobotrys_peoriensis_1.clean_1.fastq.gz, resul` | 4 |
| `hostile_decontam` | sample=boidinii | `results/01b_decontam/boidinii_1.clean_1.fastq.gz, results/01b_decontam` | 4 |
| `hostile_decontam` | sample=kudriavzevii | `results/01b_decontam/kudriavzevii_1.clean_1.fastq.gz, results/01b_deco` | 8 |
| `hostile_decontam` | sample=mrakii | `results/01b_decontam/mrakii_1.clean_1.fastq.gz, results/01b_decontam/m` | 8 |
| `hostile_decontam` | sample=pseudolambica | `results/01b_decontam/pseudolambica_1.clean_1.fastq.gz, results/01b_dec` | 4 |
| `hostile_decontam` | sample=suhomyces_sequanensis | `results/01b_decontam/suhomyces_sequanensis_1.clean_1.fastq.gz, results` | 4 |
| `kmc_histogram` | sample=SF072 | `results/qc_reports/genomescope/SF072/SF072.histo` | 2 |
| `kmc_histogram` | sample=SF104 | `results/qc_reports/genomescope/SF104/SF104.histo` | 2 |
| `kmc_histogram` | sample=SF109 | `results/qc_reports/genomescope/SF109/SF109.histo` | 2 |
| `kmc_histogram` | sample=SF118 | `results/qc_reports/genomescope/SF118/SF118.histo` | 2 |
| `kraken2` | sample=SF072 | `results/qc_reports/kraken2/SF072_kraken2_report.txt, results/qc_report` | 4 |
| `kraken2` | sample=SF104 | `results/qc_reports/kraken2/SF104_kraken2_report.txt, results/qc_report` | 4 |
| `kraken2` | sample=SF109 | `results/qc_reports/kraken2/SF109_kraken2_report.txt, results/qc_report` | 4 |
| `kraken2` | sample=SF118 | `results/qc_reports/kraken2/SF118_kraken2_report.txt, results/qc_report` | 4 |
| `kraken2` | sample=blastobotrys_peoriensis | `results/qc_reports/kraken2/blastobotrys_peoriensis_kraken2_report.txt,` | 4 |
| `kraken2` | sample=boidinii | `results/qc_reports/kraken2/boidinii_kraken2_report.txt, results/qc_rep` | 4 |
| `kraken2` | sample=kudriavzevii | `results/qc_reports/kraken2/kudriavzevii_kraken2_report.txt, results/qc` | 4 |
| `kraken2` | sample=mrakii | `results/qc_reports/kraken2/mrakii_kraken2_report.txt, results/qc_repor` | 4 |
| `kraken2` | sample=pseudolambica | `results/qc_reports/kraken2/pseudolambica_kraken2_report.txt, results/q` | 4 |
| `kraken2` | sample=suhomyces_sequanensis | `results/qc_reports/kraken2/suhomyces_sequanensis_kraken2_report.txt, r` | 4 |
| `mitogenome` | sample=SF109 | `results/05_mitogenoma/SF109` | 4 |
| `multiqc` | — | `results/qc_reports/multiqc/multiqc_report.html` | — |
| `phylo_align` | clade=ogataea | `results/phylogenomics/ogataea/alignments` | 6 |
| `phylo_astral` | clade=ogataea | `results/phylogenomics/ogataea/trees/astral.treefile` | 4 |
| `phylo_busco` | clade=ogataea, taxon=OUTGROUP_Komagataella_phaffii | `results/phylogenomics/ogataea/busco/OUTGROUP_Komagataella_phaffii` | 6 |
| `phylo_busco` | clade=ogataea, taxon=OUTGROUP_Kuraishia_capsulata | `results/phylogenomics/ogataea/busco/OUTGROUP_Kuraishia_capsulata` | 6 |
| `phylo_busco` | clade=ogataea, taxon=REF_Ogataea_angusta | `results/phylogenomics/ogataea/busco/REF_Ogataea_angusta` | 6 |
| `phylo_busco` | clade=ogataea, taxon=REF_Ogataea_arabinofermentans | `results/phylogenomics/ogataea/busco/REF_Ogataea_arabinofermentans` | 6 |
| `phylo_busco` | clade=ogataea, taxon=REF_Ogataea_boidinii | `results/phylogenomics/ogataea/busco/REF_Ogataea_boidinii` | 6 |
| `phylo_busco` | clade=ogataea, taxon=REF_Ogataea_haglerorum | `results/phylogenomics/ogataea/busco/REF_Ogataea_haglerorum` | 6 |
| `phylo_busco` | clade=ogataea, taxon=REF_Ogataea_methanolica | `results/phylogenomics/ogataea/busco/REF_Ogataea_methanolica` | 6 |
| `phylo_busco` | clade=ogataea, taxon=REF_Ogataea_minuta | `results/phylogenomics/ogataea/busco/REF_Ogataea_minuta` | 6 |
| `phylo_busco` | clade=ogataea, taxon=REF_Ogataea_parapolymorpha_DL_1 | `results/phylogenomics/ogataea/busco/REF_Ogataea_parapolymorpha_DL_1` | 6 |
| `phylo_busco` | clade=ogataea, taxon=REF_Ogataea_philodendri | `results/phylogenomics/ogataea/busco/REF_Ogataea_philodendri` | 6 |
| `phylo_busco` | clade=ogataea, taxon=REF_Ogataea_polymorpha | `results/phylogenomics/ogataea/busco/REF_Ogataea_polymorpha` | 6 |
| `phylo_busco` | clade=ogataea, taxon=REF_Ogataea_populi_albae | `results/phylogenomics/ogataea/busco/REF_Ogataea_populi_albae` | 6 |
| `phylo_busco` | clade=ogataea, taxon=REF_Ogataea_salicorniae | `results/phylogenomics/ogataea/busco/REF_Ogataea_salicorniae` | 6 |
| `phylo_busco` | clade=ogataea, taxon=REF_Ogataea_saltuana | `results/phylogenomics/ogataea/busco/REF_Ogataea_saltuana` | 6 |
| `phylo_busco` | clade=ogataea, taxon=REF_Ogataea_sonorensis | `results/phylogenomics/ogataea/busco/REF_Ogataea_sonorensis` | 6 |
| `phylo_busco` | clade=ogataea, taxon=REF_Ogataea_trehalophila | `results/phylogenomics/ogataea/busco/REF_Ogataea_trehalophila` | 6 |
| `phylo_busco` | clade=ogataea, taxon=SAMPLE_Ogataea_sp_R0003 | `results/phylogenomics/ogataea/busco/SAMPLE_Ogataea_sp_R0003` | 6 |
| `phylo_extract_orthologs` | clade=ogataea | `results/phylogenomics/ogataea/orthologs, results/phylogenomics/ogataea` | — |
| `phylo_gene_trees` | clade=ogataea | `results/phylogenomics/ogataea/trees/genetrees.treefile` | 6 |
| `phylo_summary` | clade=ogataea | `results/phylogenomics/ogataea/summary.txt` | — |
| `phylo_supermatrix` | clade=ogataea | `results/phylogenomics/ogataea/trees/concat.super.fa, results/phylogeno` | — |
| `phylo_tree_concat` | clade=ogataea | `results/phylogenomics/ogataea/trees/concat.treefile` | 6 |
| `phylo_trim` | clade=ogataea | `results/phylogenomics/ogataea/trimmed` | 6 |
| `phylo_validate_layout` | clade=ogataea | `results/phylogenomics/ogataea/layout.ok` | — |
| `phylogenomics` | — | `—` | — |
| `placeholder_annotation` | sample=boidinii | `results/03_annotation/boidinii/placeholder.txt` | — |
| `placeholder_annotation` | sample=kudriavzevii | `results/03_annotation/kudriavzevii/placeholder.txt` | — |
| `placeholder_annotation` | sample=mrakii | `results/03_annotation/mrakii/placeholder.txt` | — |
| `placeholder_annotation` | sample=pseudolambica | `results/03_annotation/pseudolambica/placeholder.txt` | — |
| `pypolca` | sample=SF072 | `results/02_assembly/SF072/pypolca/SF072_corrected.fasta, results/02_as` | 6 |
| `pypolca` | sample=SF104 | `results/02_assembly/SF104/pypolca/SF104_corrected.fasta, results/02_as` | 6 |
| `pypolca` | sample=SF109 | `results/02_assembly/SF109/pypolca/SF109_corrected.fasta, results/02_as` | 6 |
| `pypolca` | sample=SF118 | `results/02_assembly/SF118/pypolca/SF118_corrected.fasta, results/02_as` | 6 |
| `pypolca` | sample=blastobotrys_peoriensis | `results/02_assembly/blastobotrys_peoriensis/pypolca/blastobotrys_peori` | 8 |
| `pypolca` | sample=boidinii | `results/02_assembly/boidinii/pypolca/boidinii_corrected.fasta, results` | 4 |
| `pypolca` | sample=kudriavzevii | `results/02_assembly/kudriavzevii/pypolca/kudriavzevii_corrected.fasta` | 4 |
| `pypolca` | sample=kudriavzevii | `results/02_assembly/kudriavzevii/pypolca/kudriavzevii_corrected.fasta,` | 8 |
| `pypolca` | sample=mrakii | `results/02_assembly/mrakii/pypolca/mrakii_corrected.fasta, results/02_` | 8 |
| `pypolca` | sample=pseudolambica | `results/02_assembly/pseudolambica/pypolca/pseudolambica_corrected.fast` | 8 |
| `pypolca` | sample=suhomyces_sequanensis | `results/02_assembly/suhomyces_sequanensis/pypolca/suhomyces_sequanensi` | 8 |
| `qc_only` | — | `—` | — |
| `quast` | sample=SF072 | `results/qc_reports/quast/SF072/report.tsv` | 4 |
| `quast` | sample=SF104 | `results/qc_reports/quast/SF104/report.tsv` | 4 |
| `quast` | sample=SF109 | `results/qc_reports/quast/SF109/report.tsv` | 4 |
| `quast` | sample=SF118 | `results/qc_reports/quast/SF118/report.tsv` | 4 |
| `quast` | sample=blastobotrys_peoriensis | `results/qc_reports/quast/blastobotrys_peoriensis/report.tsv` | 4 |
| `quast` | sample=boidinii | `results/qc_reports/quast/boidinii/report.tsv` | 4 |
| `quast` | sample=kudriavzevii | `results/qc_reports/quast/kudriavzevii/report.tsv` | 4 |
| `quast` | sample=mrakii | `results/qc_reports/quast/mrakii/report.tsv` | 4 |
| `quast` | sample=pseudolambica | `results/qc_reports/quast/pseudolambica/report.tsv` | 4 |
| `quast` | sample=suhomyces_sequanensis | `results/qc_reports/quast/suhomyces_sequanensis/report.tsv` | 4 |
| `ragtag_scaffold` | sample=kudriavzevii | `results/02_assembly/kudriavzevii/ragtag_output/ragtag.scaffold.fasta` | 4 |
| `spades` | sample=SF072 | `results/02_assembly/SF072/contigs.fasta, results/02_assembly/SF072/sca` | 6 |
| `spades` | sample=SF104 | `results/02_assembly/SF104/contigs.fasta, results/02_assembly/SF104/sca` | 6 |
| `spades` | sample=SF109 | `results/02_assembly/SF109/contigs.fasta, results/02_assembly/SF109/sca` | 6 |
| `spades` | sample=SF118 | `results/02_assembly/SF118/contigs.fasta, results/02_assembly/SF118/sca` | 6 |
| `spades` | sample=blastobotrys_peoriensis | `results/02_assembly/blastobotrys_peoriensis/contigs.fasta, results/02_` | 8 |
| `spades` | sample=boidinii | `results/02_assembly/boidinii/contigs.fasta, results/02_assembly/boidin` | 4 |
| `spades` | sample=kudriavzevii | `results/02_assembly/kudriavzevii/contigs.fasta, results/02_assembly/ku` | 8 |
| `spades` | sample=mrakii | `results/02_assembly/mrakii/contigs.fasta, results/02_assembly/mrakii/s` | 8 |
| `spades` | sample=pseudolambica | `results/02_assembly/pseudolambica/contigs.fasta, results/02_assembly/p` | 8 |
| `spades` | sample=suhomyces_sequanensis | `results/02_assembly/suhomyces_sequanensis/contigs.fasta, results/02_as` | 8 |
| `unify_assembly` | sample=SF072 | `results/02_assembly/SF072/final_assembly.fasta` | — |
| `unify_assembly` | sample=SF104 | `results/02_assembly/SF104/final_assembly.fasta` | — |
| `unify_assembly` | sample=SF109 | `results/02_assembly/SF109/final_assembly.fasta` | — |
| `unify_assembly` | sample=SF118 | `results/02_assembly/SF118/final_assembly.fasta` | — |
| `unify_assembly` | sample=blastobotrys_peoriensis | `results/02_assembly/blastobotrys_peoriensis/final_assembly.fasta` | — |
| `unify_assembly` | sample=boidinii | `results/02_assembly/boidinii/final_assembly.fasta` | — |
| `unify_assembly` | sample=kudriavzevii | `results/02_assembly/kudriavzevii/final_assembly.fasta` | — |
| `unify_assembly` | sample=mrakii | `results/02_assembly/mrakii/final_assembly.fasta` | — |
| `unify_assembly` | sample=pseudolambica | `results/02_assembly/pseudolambica/final_assembly.fasta` | — |
| `unify_assembly` | sample=suhomyces_sequanensis | `results/02_assembly/suhomyces_sequanensis/final_assembly.fasta` | — |

---

## 3. Moldes das regras, tal como versionados

A fonte de verdade do que cada etapa roda. Os `{...}` sao substituidos
pelos valores da secao 2.

<details><summary><code>annotation_proteome</code> — annotation.smk (shell)</summary>

```
        """
        exec > {log} 2>&1
        set -euo pipefail
        P={input.predict}/predict_results

        # localiza por padrao em vez de nome fixo: o funannotate deriva o nome
        # dos arquivos da especie passada em -s, e variacoes de versao mudariam
        # o nome esperado
        GFF=$(ls $P/*.gff3 | head -1)
        CDS=$(ls $P/*.cds-transcripts.fa 2>/dev/null | head -1 || ls $P/*cds*.fa | head -1)
        cp "$GFF" {output.gff}
        cp "$CDS" {output.cds}
        echo "[INFO] gff: $GFF"
        echo "[INFO] cds: $CDS"

        # traducao com a tabela da amostra (12 para CUG-Ser1, 1 para o resto)
        python3 scripts/translate_cds.py \\
            --cds {output.cds} --out {output.prot} \\
            --table {params.table} --report {output.report}
        echo "[OK] genes: $(grep -c '^>' {output.prot})"
        """


# ------------------------------------------------------------------------------
# 5) ANOTACAO FUNCIONAL basica (funannotate annotate)
#
# Atribui Pfam, CAZy, MEROPS, SwissProt, GO e produto a cada gene, e gera os
# arquivos de submissao (.gbk, .tbl, .sqn).
#
# ATENCAO AO CODIGO GENETICO. O funannotate NAO tem opcao de tabela de
# traducao - nem em `predict`, nem em `annotate` - e trabalha sempre em tabela
# 1. Para amostra de tabela 12 isso tem duas consequencias de peso bem
# diferente:
#
#   a) As BUSCAS funcionais correm sobre a traducao de tabela 1. Medido em
#      SF104: 59,9% das proteinas diferem, mas apenas **0,313% dos residuos**
#      (9.113 de 2.909.745), mediana de 2 CUGs por proteina afetada. Deteccao
#      de dominio por HMM e homologia por diamond toleram essa taxa, logo a
#      anotacao resultante e' substancialmente correta.
#
#   b) O .gbk e o .tbl saem com a traducao ERRADA. Esses sao justamente os
#      arquivos de submissao, e submeter assim publicaria 3.204 proteinas
#      incorretas. O proteoma correto e' {sample}.proteins.fa, gerado pela
#      regra annotation_proteome com a tabela da amostra.
#
# A regra avisa em voz alta quando genetic_code != 1 e grava uma sentinela no
# diretorio de saida, para o aviso nao depender de alguem ter lido o log.
# ------------------------------------------------------------------------------
```

</details>

<details><summary><code>annotation_summary</code> — annotation.smk (run)</summary>

```
        import re
        prot = open(input.prot).read()
        n_genes = prot.count(">")
        # tamanho de cada proteina: descarta a linha de cabecalho de cada bloco
        lens = [len("".join(b.split("\n")[1:])) for b in prot.split(">")[1:]]
        seq = "".join(l.strip() for l in open(input.masked) if not l.startswith(">"))
        mask_pct = 100 * sum(1 for c in seq if c.islower()) / max(1, len(seq))
        busco_line = next((l.strip() for l in open(input.busco) if "C:" in l), "n/d")
        trad = open(input.trad).read()
        difere = next((l for l in trad.splitlines() if "DIFEREM" in l), "")

        with open(output.summary, "w") as f:
            f.write("=" * 54 + "\n")
            f.write(f" ANOTACAO - {wildcards.sample}\n")
            f.write("=" * 54 + "\n\n")
            f.write("[ PARAMETROS ]\n")
            f.write(f"Semente do Augustus       : {params.seed}\n")
            f.write(f"Tabela de traducao        : {params.table}")
            f.write("  (CUG = Ser)\n" if int(params.table) == 12 else "  (padrao)\n")
            f.write(f"Repeticoes mascaradas     : {mask_pct:.2f}%\n\n")
            f.write("[ GENES PREDITOS ]\n")
            f.write(f"Total de genes            : {n_genes}\n")
            if lens:
                f.write(f"Tamanho medio da proteina : {sum(lens)/len(lens):.0f} aa\n")
                f.write(f"Maior proteina            : {max(lens)} aa\n")
            if difere:
                f.write(f"{difere.strip()}\n")
            f.write("\n[ QC DA ANOTACAO (BUSCO modo proteina) ]\n")
            f.write(f"{busco_line}\n\n")
            f.write("NOTA: sem RNA-seq, UTRs e splicing alternativo nao sao\n")
            f.write("recuperaveis, e os limites de intron tem erro residual.\n")
            f.write("=" * 54 + "\n")
```

</details>

<details><summary><code>barcode_extract</code> — phylogenomics.smk (shell)</summary>

```
        """
        exec > {log} 2>&1
        python3 scripts/phylogenomics/extract_barcodes.py \
            --assembly {input.assembly} \
            --gff {input.gff} \
            --sample {wildcards.sample} \
            --out-d1d2 {output.d1d2} \
            --out-its {output.its} \
            --report {output.report} \
            --d1d2-length {params.d1d2_len}
        """


# ==============================================================================
# IDENTIDADE DE AMOSTRA
# Confere que a montagem contem a D1/D2 obtida por Sanger para o isolado.
#
# POR QUE E' IMPORTANTE: a atribuicao taxonomica foi feita sobre o Sanger, nao
# sobre o genoma. Uma troca de tubo entre a PCR do marcador e o envio para
# sequenciamento nao da erro nenhum e invalida tudo o que vem depois. Esta
# regra e' o elo que liga as duas evidencias.
#
# Amostra sem D1/D2 cadastrada passa com aviso de "sem verificacao" - a
# ausencia de Sanger nao e' falha. Divergencia real, sim: a regra falha.
# ==============================================================================
```

</details>

<details><summary><code>barcode_rrna</code> — phylogenomics.smk (shell)</summary>

```
        """
        set -euo pipefail
        mkdir -p $(dirname {output.gff})
        barrnap --kingdom {params.kingdom} \
                --threads {threads} \
                --outseq {output.rrna} \
                {input.assembly} \
                > {output.gff} 2> {log}
        test -s {output.gff}
        """
```

</details>

<details><summary><code>busco</code> — assembly.smk (shell)</summary>

```
        """
        # Force Python unbuffered logging and limit OpenMP threads to prevent deadlocks
        export PYTHONUNBUFFERED=1
        export OMP_NUM_THREADS={threads}

        # --skip_bbtools: evita a EXECUCAO do bbtools (java), cujas estatisticas
        # sao redundantes aqui - o QUAST ja as fornece.
        # ATENCAO: esta flag NAO evita o travamento do java. O BUSCO 6 chama
        # 'stats.sh --version' na inicializacao, antes da flag ter efeito, e o
        # java trava ao ler o JDK de um SIF montado por squashfuse_ll (FUSE
        # single-threaded nao aguenta as leituras concorrentes do java).
        # Quem resolve isso e' APPTAINER_UNSQUASH=1, definido em
        # run_detached.sh. Sem essa variavel, esta regra trava indefinidamente.
        busco -i {input.assembly} \
              -l {input.lineage_db} \
              -o {wildcards.sample} \
              --out_path {params.out_path} \
              --download_path data/dbs/busco \
              --offline \
              --opt-out-run-stats \
              --skip_bbtools \
              -m genome \
              -c {threads} \
              -f \
              > {log} 2>&1

        # --------------------------------------------------------------------
        # LIMPEZA: quase toda a saida do BUSCO e' intermediario descartavel.
        # Medido num genoma de levedura: 977 MB por taxon, dos quais o log
        # 'miniprot_align_*_out.log' sozinho tem 657 MB (despejo bruto do
        # alinhador) e tmp/ tem 175 MB; o que presta sao 18 MB. Preservamos os
        # arquivos pequenos de analise (short_summary 4 KB, full_table 348 KB,
        # missing_busco_list). Com 4 amostras e, depois, dezenas de taxons na
        # filogenomica, isso e' a diferenca entre caber e nao caber no disco.
        # --------------------------------------------------------------------
        OUT="{params.out_path}/{wildcards.sample}"
        rm -f  "$OUT"/logs/miniprot_align_*_out.log
        rm -rf "$OUT"/tmp
        rm -rf "$OUT"/run_*/miniprot_output
        rm -rf "$OUT"/run_*/hmmer_output
        rm -rf "$OUT"/run_*/busco_sequences/multi_copy_busco_sequences
        rm -rf "$OUT"/run_*/busco_sequences/fragmented_busco_sequences
        # este modulo nao consome as sequencias, apenas o short_summary
        rm -rf "$OUT"/run_*/busco_sequences
        echo "[INFO] BUSCO pos-limpeza: $(du -sh "$OUT" 2>/dev/null | cut -f1)"
        """
```

</details>

<details><summary><code>busco_proteome</code> — annotation.smk (shell)</summary>

```
        """
        exec > {log} 2>&1
        set -euo pipefail
        export PYTHONUNBUFFERED=1
        # modo proteina: mede a ANOTACAO. O modo genoma, no modulo de montagem,
        # mede a montagem - sao perguntas diferentes.
        busco -i {input.prot} \\
              -l {input.lineage_db} \\
              -o {wildcards.sample}_prot \\
              --out_path {params.out_path} \\
              --download_path data/dbs/busco \\
              --offline --opt-out-run-stats --skip_bbtools \\
              -m proteins -c {threads} -f
        D={params.out_path}/{wildcards.sample}_prot
        cp $(ls $D/short_summary.specific.*.txt | head -1) {output.summary}
        grep -E "C:" {output.summary}
        # limpeza: a saida do BUSCO e' quase toda intermediario descartavel
        rm -f  "$D"/logs/*_out.log
        rm -rf "$D"/tmp "$D"/run_*/hmmer_output "$D"/run_*/busco_sequences
        """


# ------------------------------------------------------------------------------
# 6) Resumo legivel por amostra
# ------------------------------------------------------------------------------
```

</details>

<details><summary><code>clean_spades_intermediates</code> — assembly.smk (shell)</summary>

```
        """
        exec > {log} 2>&1
        rm -rvf results/02_assembly/{wildcards.sample}/K[0-9]*
        rm -rvf results/02_assembly/{wildcards.sample}/tmp
        """



# Generates both a human-readable text report and a programmatic TSV line for each sample.
# Aggregating metrics across multiple tools (Fastp, Quast, Kraken, BUSCO) into a single 
# step ensures that downstream analysis doesn't require parsing raw tool outputs manually.
```

</details>

<details><summary><code>compile_run_history</code> — assembly.smk (shell)</summary>

```
        """
        exec > {log} 2>&1
        mkdir -p run_history/capsules
        DATE_TAG=$(date +"%Y-%m-%d_%H-%M-%S")
        CAPSULE_DIR="run_history/capsules/run_${{DATE_TAG}}"
        mkdir -p $CAPSULE_DIR

        MASTER_TSV="run_history/master_assembly_log.tsv"
        HEADER="Sample\tRun_Timestamp\tHost_Remove\tHost_Removed_Reads\tDownsample_To\tSpades_Mode\tKmers\tMin_Contig\tReads_Raw\tReads_Clean\tQ30_Pct\tInsert_Size\tPolca_SNPs\tPolca_Indels\tPolca_QV\tGS_Haploid_Length\tGS_Heterozygosity\tGS_Repeat_Length\tGS_Model_Fit\tGS_Ploidy\tGS_Confidence\tAsm_vs_GS_Ratio\tUnclassified_Pct\tTop_Hit_1\tTop_Hit_2\tTotal_Length_bp\tContigs_>1k\tLargest_Contig\tN50\tL50\tGC_Pct\tBUSCO_C\tBUSCO_S\tBUSCO_D\tBUSCO_F\tBUSCO_M\tBUSCO_E"
        if [ ! -f "$MASTER_TSV" ]; then
            echo -e "$HEADER" > $MASTER_TSV
        fi

        # Guarda contra corrupcao silenciosa: se o header existente tem numero
        # de colunas diferente das linhas novas (p.ex. a pipeline passou a
        # registrar metricas novas), rotaciona o log antigo em vez de misturar
        # esquemas incompativeis no mesmo arquivo.
        # awk (nao head): com varias amostras {input.tsvs} e' multiplo e o head
        # imprimiria os separadores "==> arquivo <==" em vez do conteudo.
        NEW_COLS=$(awk -F'\t' 'FNR==1 {{print NF; exit}}' {input.tsvs})
        OLD_COLS=$(head -1 "$MASTER_TSV" | awk -F'\t' '{{print NF; exit}}')
        if [ "$OLD_COLS" != "$NEW_COLS" ]; then
            ROTATED="run_history/master_assembly_log.$(date +%Y-%m-%d_%H-%M-%S).cols${{OLD_COLS}}.tsv"
            echo "[AVISO] esquema do log mudou ($OLD_COLS -> $NEW_COLS colunas)."
            echo "[AVISO] log antigo preservado em $ROTATED"
            mv "$MASTER_TSV" "$ROTATED"
            echo -e "$HEADER" > $MASTER_TSV
        fi

        cat {input.tsvs} >> $MASTER_TSV

        cp {params.samples_file} $CAPSULE_DIR/
        cp config.yaml $CAPSULE_DIR/
        cp {input.txts} $CAPSULE_DIR/
        
        # Gera o Dashboard HTML interativo
        python3 scripts/build_html_report.py $MASTER_TSV {output.dashboard} {input.txts}
        
        # Salva uma cópia do dashboard na cápsula do tempo
        cp {output.dashboard} $CAPSULE_DIR/

        touch {output.stamp}
        """
```

</details>

<details><summary><code>custom_report</code> — assembly.smk (shell)</summary>

```
        """
        python3 scripts/generate_summary.py \
            {input.quast} \
            {input.busco} \
            {input.fastp} \
            {input.kraken} \
            {output.report} \
            {output.tsv_line} \
            {wildcards.sample} \
            {params.mode} \
            "{params.kmers}" \
            {params.filter_len} \
            {params.host} \
            {params.downsample} \
            {input.pypolca} \
            {params.hostile_json} \
            {input.genomescope} \
            2> {log}
        """


# Implements a persistent data-logging architecture. 
# Bioinformatics working directories (like results/) are ephemeral and often deleted 
# to save storage. This rule captures a permanent snapshot of the run's metadata, 
# configurations, and metrics in the project root, enabling longitudinal performance 
# tracking across different pipeline executions without risking data loss.
```

</details>

<details><summary><code>download_busco_lineage</code> — assembly.smk (shell)</summary>

```
        """
        exec > {log} 2>&1
        set -euo pipefail
        mkdir -p data/dbs/busco/lineages

        # 1) manifest de versoes, com fallback entre mirrors
        if [ ! -s "{params.manifest}" ]; then
            for M in {params.mirrors}; do
                echo "[INFO] baixando manifest de $M"
                wget -q -O "{params.manifest}" "$M/file_versions.tsv" && break || true
            done
        fi
        if [ ! -s "{params.manifest}" ]; then
            echo "[ERRO] nao foi possivel obter file_versions.tsv de nenhum mirror" >&2
            exit 1
        fi

        # 2) resolve a data de release desta lineage no manifest
        DATE=$(awk -F'\t' -v l="{wildcards.lineage}" '$1==l {{print $2; exit}}' "{params.manifest}")
        if [ -z "$DATE" ]; then
            echo "[ERRO] lineage '{wildcards.lineage}' nao consta no manifest BUSCO." >&2
            echo "[DICA] lineages disponiveis com prefixo parecido:" >&2
            awk -F'\t' -v p="$(echo {wildcards.lineage} | cut -c1-6)" \
                'index($1,p)==1 {{print "       " $1 "  (" $2 ")"}}' "{params.manifest}" >&2
            echo "[DICA] se a lineage e' nova, apague {params.manifest} para rebaixar o manifest." >&2
            exit 1
        fi
        echo "[INFO] {wildcards.lineage} -> release $DATE"

        # 3) download + extracao, com fallback entre mirrors
        OK=0
        for M in {params.mirrors}; do
            URL="$M/lineages/{wildcards.lineage}.${{DATE}}.tar.gz"
            echo "[INFO] tentando $URL"
            if wget -qO- "$URL" | tar -xz -C data/dbs/busco/lineages/; then
                OK=1
                break
            fi
            echo "[AVISO] falhou em $M"
        done
        [ "$OK" -eq 1 ] || {{ echo "[ERRO] download da lineage falhou em todos os mirrors" >&2; exit 1; }}

        test -s "{output.lineage_dir}/dataset.cfg"
        echo "[OK] {output.lineage_dir} pronto"
        """


# Entrega de sequenciamento usa .fq.gz ou .fastq.gz conforme o fornecedor.
# Em vez de editar a pipeline a cada dataset, a ENTRADA aceita as duas e as
# saidas internas ficam numa convencao canonica (.fastq.gz) - assim nenhum
# passo seguinte precisa saber como o arquivo original se chamava.
RAW_EXTS = (".fq.gz", ".fastq.gz")


def get_raw_read(sample, mate):
    """Localiza data/raw/<sample>_<mate>.{fq,fastq}.gz, exigindo exatamente um."""
    hits = [f"data/raw/{sample}_{mate}{e}" for e in RAW_EXTS
            if os.path.exists(f"data/raw/{sample}_{mate}{e}")]
    if len(hits) > 1:
        raise ValueError(
            f"Amostra '{sample}' mate {mate} existe em mais de uma extensao: "
            f"{hits}\nRemova a duplicata - nao da' para saber qual e' a correta."
        )
    if not hits:
        # devolve o nome canonico para o Snakemake reportar MissingInput normalmente
        return f"data/raw/{sample}_{mate}.fastq.gz"
    return hits[0]


# ==============================================================================
# PROVENIENCIA: registra o md5 das entradas brutas.
# Calcular hash de arquivo NAO depende de formato - le bytes e devolve o
# digest. Isso vale para qualquer sequenciador, hoje e depois.
#
# O que varia entre fornecedores e' o arquivo de checksums DELES (nome,
# ordem das colunas, caminhos). Por isso a conferencia contra o fornecedor
# fica em scripts/verify_delivery.sh, fora do DAG: se o proximo fornecedor
# usar outro layout, a pipeline nao para por causa disso.
#
# Custo: segundos por amostra em NVMe. O valor e' poder provar, depois da
# publicacao, exatamente quais bytes entraram na analise.
# ==============================================================================
```

</details>

<details><summary><code>downsample_reads</code> — assembly.smk (shell)</summary>

```
        """
        if [ "{params.target}" == "none" ]; then
            ln -sf {params.rel_r1} {output.r1}
            ln -sf {params.rel_r2} {output.r2}
        else
            # Sample reads randomly with fixed seed (42) for reproducibility
            seqtk sample -s 42 {input.r1} {params.target} | gzip > {output.r1}
            seqtk sample -s 42 {input.r2} {params.target} | gzip > {output.r2}
        fi
        """

# ==============================================================================
# CARACTERIZACAO DO GENOMA POR K-MEROS (pre-montagem)
# Com especie inedita nao se sabe o tamanho esperado do genoma nem a heterozigose,
# entao nao existe baseline para dizer se a montagem saiu certa. O espectro de
# k-meros das reads responde isso SEM depender da montagem: tamanho haploide,
# heterozigose, fracao repetitiva e cobertura.
#
# Roda sobre as reads limpas COMPLETAS, nao as downsampled: subamostrar desloca
# os picos de cobertura do espectro e invalida o ajuste do modelo.
# ==============================================================================
```

</details>

<details><summary><code>fastani</code> — characterization.smk (shell)</summary>

```
        """
        exec > {log} 2>&1
        set -euo pipefail
        mkdir -p $(dirname {output.report}) results/qc_reports/ani/tmp_{wildcards.sample}
        T=results/qc_reports/ani/tmp_{wildcards.sample}
        # fastANI nao le gzip: descomprime para um temporario
        : > $T/refs.txt
        for g in {params.refdir}/*.fna.gz; do
            [ -e "$g" ] || continue
            b=$(basename "$g" .fna.gz)
            gzip -dc "$g" > "$T/$b.fna"
            echo "$T/$b.fna" >> $T/refs.txt
        done
        N=$(wc -l < $T/refs.txt)
        echo "[INFO] referencias: $N"
        [ "$N" -gt 0 ] || {{ echo "[ERRO] nenhuma referencia baixada" >&2; exit 1; }}

        fastANI -q {input.assembly} --rl $T/refs.txt \\
                -o $T/bruto.tsv -t {threads}

        {{
          echo "ANI - {wildcards.sample}"
          echo "======================================================"
          echo ""
          printf "%-46s %8s %10s\\n" "referencia" "ANI%" "fragmentos"
          sort -k3 -rn $T/bruto.tsv | awk -F'\\t' '{{
            n=split($2,p,"/"); ref=p[n]; sub(/\\.fna$/,"",ref)
            printf "%-46s %8.2f %6d/%d\\n", substr(ref,1,46), $3, $4, $5 }}'
          echo ""
          echo "Referencia de interpretacao: ANI >= 95% e' tipicamente a mesma"
          echo "especie; 80-95% indica mesmo genero ou proximo. Abaixo de ~80%"
          echo "o fastANI perde sentido - use filogenomica."
          echo "======================================================"
        }} > {output.report}
        cat {output.report}
        rm -rf $T
        """
```

</details>

<details><summary><code>fastp</code> — assembly.smk (shell)</summary>

```
        """
        fastp \
            -i {input.r1} -I {input.r2} \
            -o {output.r1_clean} -O {output.r2_clean} \
            -h {output.html_report} -j {output.json_report} \
            -q {params.qual} -l {params.length} \
            --detect_adapter_for_pe \
            -c \
            --thread {threads} \
            2> {log}
        """


# DECONTAMINATION ROUTING
# Evaluates 'decontaminate_human' column in samples.tsv to determine input path.
def get_clean_reads(wildcards):
    """
    Dynamically routes clean FASTQs depending on whether host decontamination
    was requested for the given sample.

    Consumida por downsample_reads e por kmc_histogram: ambas querem "as reads
    limpas, ja depletadas de hospedeiro se a amostra pediu".
    """
    host_status = str(samples_df.loc[wildcards.sample, "decontaminate_human"]).strip().lower()
    
    if host_status in ["human", "yes", "true"]:
        # Hostile appends '.clean_1' and '.clean_2' to the original input basenames
        return {
            "r1": f"results/01b_decontam/{wildcards.sample}_1.clean_1.fastq.gz",
            "r2": f"results/01b_decontam/{wildcards.sample}_2.clean_2.fastq.gz"
        }
    else:
        # Bypass decontamination and consume fastp clean reads directly
        return {
            "r1": f"results/01_clean_data/{wildcards.sample}_1.fastq.gz",
            "r2": f"results/01_clean_data/{wildcards.sample}_2.fastq.gz"
        }


# Retorna o JSON do hostile apenas se a amostra pediu depleção de hospedeiro.
# Usado como input condicional de custom_report: torna a dependencia explicita
# no DAG em vez de o script remontar o caminho na mao.
def get_hostile_json(wildcards):
    host_status = str(samples_df.loc[wildcards.sample, "decontaminate_human"]).strip().lower()
    if host_status in ["human", "yes", "true"]:
        return [f"results/qc_reports/hostile/{wildcards.sample}_hostile.json"]
    return []


# HOSTILE DECONTAMINATION
# Removes human host reads using masked T2T-CHM13v2.0 index and Bowtie2.
```

</details>

<details><summary><code>fetch_ani_refs</code> — characterization.smk (shell)</summary>

```
        """
        exec > {log} 2>&1
        set -uo pipefail
        mkdir -p {params.outdir}
        : > {output.lista}.parcial
        FALHAS=0
        for T in {params.taxa}; do
            echo "=== $T ==="
            # um taxon que falhe nao derruba o painel inteiro
            if python3 scripts/fetch_reference_genomes.py \
                 --taxon "$T" --n {params.n} \
                 --outdir {params.outdir} --lista {params.outdir}/_tmp.tsv; then
                tail -n +2 {params.outdir}/_tmp.tsv >> {output.lista}.parcial
            else
                echo "[AVISO] taxon '$T' falhou; seguindo com os demais"
                FALHAS=$((FALHAS+1))
            fi
        done
        rm -f {params.outdir}/_tmp.tsv
        {{ echo -e "accession\torganismo\tn50_scaffold\tcategoria\tarquivo"; \
           sort -u {output.lista}.parcial; }} > {output.lista}
        rm -f {output.lista}.parcial
        N=$(($(wc -l < {output.lista}) - 1))
        echo "[OK] $N referencias obtidas ($FALHAS taxa falharam)"
        [ "$N" -gt 0 ] || {{ echo "[ERRO] nenhuma referencia obtida" >&2; exit 1; }}
        """
```

</details>

<details><summary><code>filter_contigs</code> — assembly.smk (shell)</summary>

```
        """
        seqtk seq -L {params.min_len} {input.scaffolds} > {output.filtered} 2> {log}
        """


# POLISHING
# Refines the assembly by correcting base errors and small indels using the original short reads.
```

</details>

<details><summary><code>funannotate_annotate</code> — annotation.smk (shell)</summary>

```
        """
        exec > {log} 2>&1
        set -euo pipefail
""" + FUN_ENV + """
        echo "[INFO] especie: {params.especie} | isolado: {params.isolado}"
        echo "[INFO] tabela de traducao da amostra: {params.tabela}"

        # --gff/--fasta em vez de -i: com `-i <pasta do predict>` o funannotate
        # IGNORA o -o e escreve annotate_results/ dentro da propria pasta de
        # entrada, que e' output de OUTRA regra. A execucao termina dizendo
        # "completed successfully" e a regra falha no test do diretorio
        # declarado - o que esconde a causa real.
        GFF=$(ls {input.predict}/predict_results/*.gff3 | head -1)
        FA=$(ls {input.predict}/predict_results/*.scaffolds.fa | head -1)
        echo "[INFO] gff  : $GFF"
        echo "[INFO] fasta: $FA"

        funannotate annotate \
            --gff "$GFF" --fasta "$FA" \
            -o {output.outdir} \
            -s "{params.especie}" \
            --isolate "{params.isolado}" \
            --busco_db {params.busco_db} \
            --cpus {threads}

        # O funannotate DERIVA a pasta de saida da localizacao do GFF e ignora
        # o -o nos dois modos (-i e --gff/--fasta). Entao nao se luta contra
        # isso: localiza-se annotate_results/ onde ele caiu e move-se para o
        # diretorio declarado. Sem isto a regra falha depois de a ferramenta
        # dizer "completed successfully", o que esconde a causa.
        mkdir -p {output.outdir}
        if [ ! -d {output.outdir}/annotate_results ]; then
            ORIG=$(dirname "$GFF")/../annotate_results
            if [ -d "$ORIG" ]; then
                echo "[INFO] movendo $ORIG -> {output.outdir}/"
                mv "$ORIG" {output.outdir}/
                MISC=$(dirname "$GFF")/../annotate_misc
                [ -d "$MISC" ] && mv "$MISC" {output.outdir}/ || true
            fi
        fi
        test -d {output.outdir}/annotate_results || {{
            echo "[ERRO] annotate_results nao encontrado. Procurando:"
            find results/03_annotation/{wildcards.sample} -maxdepth 3 -name annotate_results
            exit 1
        }}

        if [ "{params.tabela}" != "1" ]; then
            AVISO={output.outdir}/LEIA-ME_TRADUCAO.txt
            {{
              echo "AVISO - NAO SUBMETER O .gbk/.tbl DESTE DIRETORIO COMO ESTA"
              echo
              echo "Esta amostra usa a tabela de traducao {params.tabela}, mas o"
              echo "funannotate nao tem opcao de codigo genetico e trabalha sempre"
              echo "em tabela 1. Logo:"
              echo
              echo "  - as BUSCAS funcionais (Pfam, CAZy, MEROPS, SwissProt) correm"
              echo "    sobre a traducao de tabela 1. Em SF104 isso afeta 0,313% dos"
              echo "    residuos, taxa que HMM e diamond toleram - a anotacao"
              echo "    resultante e' substancialmente correta;"
              echo
              echo "  - o .gbk e o .tbl carregam a traducao ERRADA. Submeter assim"
              echo "    publicaria proteinas incorretas."
              echo
              echo "O proteoma CORRETO e':"
              echo "  results/03_annotation/{wildcards.sample}/{wildcards.sample}.proteins.fa"
              echo
              echo "Antes de submeter, substituir as traducoes no .tbl pelas desse"
              echo "arquivo, ou regerar o .sqn com table2asn passando -J/-c e as"
              echo "proteinas corretas."
            }} > "$AVISO"
            echo "[AVISO] tabela {params.tabela}: gravado $AVISO"
            cat "$AVISO"
        fi

        echo "[OK] arquivos gerados:"
        ls -1 {output.outdir}/annotate_results | sed 's/^/    /'
        """


# ------------------------------------------------------------------------------
# 5) QC DA ANOTACAO: BUSCO em modo proteina sobre o proteoma predito
# ------------------------------------------------------------------------------
```

</details>

<details><summary><code>funannotate_mask</code> — annotation.smk (shell)</summary>

```
        """
        exec > {log} 2>&1
        set -euo pipefail
""" + FUN_ENV + """
        funannotate mask -i {input.sorted} -o {output.masked} \\
            --method {params.method} --cpus {threads}
        test -s {output.masked}
        # fracao mascarada = letras minusculas no FASTA
        python3 - <<'PY'
seq = "".join(l.strip() for l in open("{output.masked}") if not l.startswith(">"))
low = sum(1 for c in seq if c.islower())
print(f"[OK] mascarado: {{100*low/len(seq):.2f}}% de {{len(seq)}} nt")
PY
        """


# ------------------------------------------------------------------------------
# 3) Predicao de genes
# ------------------------------------------------------------------------------
```

</details>

<details><summary><code>funannotate_predict</code> — annotation.smk (shell)</summary>

```
        """
        exec > {log} 2>&1
        set -euo pipefail
""" + FUN_ENV + """
        echo "[INFO] semente do Augustus: {params.seed}"
        # sem --rna_bam nem --transcript_evidence: nao ha RNA-seq. A evidencia
        # proteica default do funannotate (uniprot/swissprot do banco) e' usada.
        funannotate predict \\
            -i {input.masked} \\
            -o {output.outdir} \\
            -s {wildcards.sample} \\
            --name {params.locus} \\
            --busco_seed_species {params.seed} \\
            --busco_db {params.busco_db} \\
            --organism fungus \\
            --EVM_HOME "$EVM_HOME" \\
            --cpus {threads}
        test -d {output.outdir}/predict_results
        echo "[OK] arquivos gerados:"
        ls -1 {output.outdir}/predict_results | sed 's/^/    /'
        """


# ------------------------------------------------------------------------------
# 4) Normaliza as saidas e traduz o CDS com a tabela da amostra
# ------------------------------------------------------------------------------
```

</details>

<details><summary><code>funannotate_sort</code> — annotation.smk (shell)</summary>

```
        """
        exec > {log} 2>&1
        set -euo pipefail
""" + FUN_ENV + """
        funannotate sort -i {input.assembly} -o {output.sorted} -b contig
        test -s {output.sorted}
        echo "[OK] contigs ordenados: $(grep -c '^>' {output.sorted})"
        """


# ------------------------------------------------------------------------------
# 2) Mascaramento de repeticoes
# ------------------------------------------------------------------------------
```

</details>

<details><summary><code>genomescope</code> — assembly.smk (shell)</summary>

```
        """
        exec > {log} 2>&1
        set -uo pipefail
        # sem -n: os arquivos saem com nome padrao (summary.txt, plot.png),
        # o diretorio ja identifica a amostra
        if genomescope2 -i {input.histo} -o {params.outdir} \
                        -k {params.k} -p {params.ploidy}; then
            echo "[OK] modelo ajustado (k={params.k}, ploidia={params.ploidy})"
        else
            echo "[AVISO] GenomeScope2 nao convergiu para {wildcards.sample}."
            echo "[AVISO] Causas comuns: cobertura insuficiente, excesso de erro,"
            echo "[AVISO] ou ploidia diferente de {params.ploidy}."
        fi

        # garante o output mesmo sem convergencia, para nao derrubar o relatorio
        if [ ! -s {output.summary} ]; then
            echo "GenomeScope2 did not converge" > {output.summary}
        fi
        """


# assembly
```

</details>

<details><summary><code>getorganelle_setup</code> — characterization.smk (shell)</summary>

```
        """
        exec > {log} 2>&1
        set -euo pipefail
        mkdir -p data/dbs/getorganelle
        export GETORG_PATH="$PWD/data/dbs/getorganelle"
        get_organelle_config.py -a {params.tipo} --config-dir "$GETORG_PATH"
        touch {output.marca}
        """
```

</details>

<details><summary><code>hostile_decontam</code> — assembly.smk (shell)</summary>

```
        """
        # Override default user home cache directory to project workspace
        export HOSTILE_CACHE_DIR="{params.cache_dir}"

        hostile clean \
            --fastq1 {input.r1} \
            --fastq2 {input.r2} \
            --aligner bowtie2 \
            --index {params.index} \
            --output {params.out_dir} \
            --threads {threads} \
            --airplane \
            --force \
            > {output.json_log} 2> {log}
        """


# DOWNSAMPLING
# Normalizes sequencing depth across samples prior to de novo assembly.
```

</details>

<details><summary><code>kmc_histogram</code> — assembly.smk (shell)</summary>

```
        """
        exec > {log} 2>&1
        set -euo pipefail
        mkdir -p {params.tmpdir}

        # KMC le fastq.gz nativamente; recebe a lista de arquivos via @arquivo
        FILELIST={params.tmpdir}/input_files.txt
        printf '%s\n%s\n' {input.r1} {input.r2} > $FILELIST

        # -ci1 mantem k-meros de frequencia 1 (o pico de erro e' necessario para
        #      o GenomeScope separar erro de sinal real)
        # -cs  teto de contagem: sem ele a cauda repetitiva satura
        kmc -k{params.k} -t{threads} -m{params.mem_gb} \
            -ci1 -cs{params.max_count} \
            @$FILELIST {params.prefix} {params.tmpdir}

        kmc_tools transform {params.prefix} histogram {output.histo} -cx{params.max_count}

        rm -rf {params.tmpdir} {params.prefix}.kmc_pre {params.prefix}.kmc_suf
        test -s {output.histo}
        echo "[OK] histograma de {params.k}-meros gerado"
        """


# Ajusta o modelo de GenomeScope2 ao espectro de k-meros.
# NAO e' fatal se o modelo nao convergir: cobertura baixa ou espectro atipico
# fazem o ajuste falhar, e isso nao pode derrubar a run inteira. Nesse caso
# grava um summary marcado como nao-convergido e a pipeline segue.
```

</details>

<details><summary><code>kraken2</code> — assembly.smk (shell)</summary>

```
        """
        kraken2 \
            --db {params.db} \
            --threads {threads} \
            {params.mem} \
            --report {output.report} \
            --output {output.output_txt} \
            {input.assembly} \
            > {log} 2>&1
        """
```

</details>

<details><summary><code>mitogenome</code> — characterization.smk (shell)</summary>

```
        """
        exec > {log} 2>&1
        set -uo pipefail
        export GETORG_PATH="$PWD/data/dbs/getorganelle"
        # -R 10: limite de rodadas de extensao. O mitogenoma fungico e' pequeno
        # (~20-100 kb) e cobertura alta, nao precisa de muitas rodadas.
        get_organelle_from_reads.py \\
            -1 {input.r1} -2 {input.r2} \\
            -o {output.outdir} -F {params.tipo} \\
            -R 10 -t {threads} --overwrite
        RC=$?
        # NAO fatal: montagem de organela falha com frequencia (cobertura
        # insuficiente, semente distante) e isso nao pode derrubar a run.
        if [ $RC -ne 0 ]; then
            echo "[AVISO] GetOrganelle nao completou (exit=$RC)."
            echo "[AVISO] Causas comuns: cobertura mitocondrial baixa ou"
            echo "[AVISO] semente distante demais do organismo."
            mkdir -p {output.outdir}
            echo "GetOrganelle nao completou (exit=$RC)" > {output.outdir}/FALHOU.txt
        fi
        ls -1 {output.outdir} | sed 's/^/    /'
        """


# ------------------------------------------------------------------------------
# ANI genoma-inteiro contra congeneres
# Complementa os marcadores: ITS e D1/D2 resolvem genero, ANI resolve especie.
# ------------------------------------------------------------------------------
def ani_taxa(sample):
    """Taxon(s) de referencia. Aceita string unica ou lista de especies.

    Lista com UM representante por especie e' preferivel a "N melhores por
    N50" quando o objetivo e' resolver complexo criptico: com 24 montagens de
    uma unica especie no genero, o criterio por N50 encheria o painel com ela
    so, e a comparacao nao discriminaria nada.
    """
    v = carac("ani", "por_amostra")[sample]
    return [v] if isinstance(v, str) else list(v)
```

</details>

<details><summary><code>multiqc</code> — assembly.smk (shell)</summary>

```
        """
        multiqc {params.search_dir} \
            -o {params.outdir} \
            -f \
            > {log} 2>&1
        """


# Apaga os arquivos intermediarios gerados pelo spades
# Eles ficam em pastas como K21/ e K33/
```

</details>

<details><summary><code>phylo_align</code> — phylogenomics.smk (shell)</summary>

```
        """
        exec > {log} 2>&1
        set -euo pipefail
        mkdir -p {output.aln_dir}

        N=$(ls {input.genes_dir}/*.faa 2>/dev/null | wc -l)
        echo "[INFO] alinhando $N genes com mafft {params.mode}"
        [ "$N" -gt 0 ] || {{ echo "[ERRO] nenhum .faa em {input.genes_dir}" >&2; exit 1; }}

        ls {input.genes_dir}/*.faa \
          | xargs -P {threads} -I{{}} sh -c \
            'mafft {params.mode} --quiet --thread 1 "$1" > "{output.aln_dir}/$(basename "$1")"' _ {{}}

        M=$(ls {output.aln_dir}/*.faa 2>/dev/null | wc -l)
        echo "[INFO] alinhamentos gerados: $M"
        [ "$M" -eq "$N" ] || {{ echo "[ERRO] esperado $N, saiu $M" >&2; exit 1; }}
        """


# ------------------------------------------------------------------------------
# 5) Trimming (ClipKIT, modo smart-gap)
# ------------------------------------------------------------------------------
```

</details>

<details><summary><code>phylo_astral</code> — phylogenomics.smk (shell)</summary>

```
        """
        exec > {log} 2>&1
        set -euo pipefail
        astral -t {threads} -o {output.tree} {input.genetrees}
        test -s {output.tree}
        """


# ------------------------------------------------------------------------------
# 9) Resumo legivel do clado
# ------------------------------------------------------------------------------
```

</details>

<details><summary><code>phylo_busco</code> — phylogenomics.smk (shell)</summary>

```
        """
        exec > {log} 2>&1
        set -euo pipefail
        export PYTHONUNBUFFERED=1
        export OMP_NUM_THREADS={threads}

        # BUSCO/miniprot nao le fasta comprimido: descomprime num temporario
        TMPFA=$(mktemp --suffix=.fna)
        trap 'rm -f "$TMPFA"' EXIT
        gzip -dc {input.genome} > "$TMPFA"

        # --skip_bbtools: evita a EXECUCAO do bbtools (java), cujas estatisticas
        # sao redundantes aqui - o QUAST ja as fornece.
        # ATENCAO: esta flag NAO evita o travamento do java. O BUSCO 6 chama
        # 'stats.sh --version' na inicializacao, antes da flag ter efeito, e o
        # java trava ao ler o JDK de um SIF montado por squashfuse_ll (FUSE
        # single-threaded nao aguenta as leituras concorrentes do java).
        # Quem resolve isso e' APPTAINER_UNSQUASH=1, definido em
        # run_detached.sh. Sem essa variavel, esta regra trava indefinidamente.
        busco -i "$TMPFA" \
              -l {input.lineage_db} \
              -o {wildcards.taxon} \
              --out_path {params.out_path} \
              --download_path data/dbs/busco \
              --offline --opt-out-run-stats --skip_bbtools \
              -m genome -c {threads} -f

        # --------------------------------------------------------------------
        # LIMPEZA: quase toda a saida do BUSCO e' intermediario descartavel.
        # Medido num genoma de levedura: 977 MB por taxon, dos quais o log
        # 'miniprot_align_*_out.log' sozinho tem 657 MB (despejo bruto do
        # alinhador) e tmp/ tem 175 MB; o que presta sao 18 MB. Preservamos os
        # arquivos pequenos de analise (short_summary 4 KB, full_table 348 KB,
        # missing_busco_list). Com 4 amostras e, depois, dezenas de taxons na
        # filogenomica, isso e' a diferenca entre caber e nao caber no disco.
        # --------------------------------------------------------------------
        OUT="{params.out_path}/{wildcards.taxon}"
        rm -f  "$OUT"/logs/miniprot_align_*_out.log
        rm -rf "$OUT"/tmp
        rm -rf "$OUT"/run_*/miniprot_output
        rm -rf "$OUT"/run_*/hmmer_output
        rm -rf "$OUT"/run_*/busco_sequences/multi_copy_busco_sequences
        rm -rf "$OUT"/run_*/busco_sequences/fragmented_busco_sequences
        # single_copy_busco_sequences e' PRESERVADO: e' a entrada de
        # phylo_extract_orthologs (~18 MB por taxon).
        echo "[INFO] BUSCO pos-limpeza: $(du -sh "$OUT" 2>/dev/null | cut -f1)"

        test -d {output.outdir}
        """


# ------------------------------------------------------------------------------
# 3) Extracao dos ortologos compartilhados
# ------------------------------------------------------------------------------
```

</details>

<details><summary><code>phylo_extract_orthologs</code> — phylogenomics.smk (shell)</summary>

```
        """
        exec > {log} 2>&1
        python3 scripts/phylogenomics/extract_orthologs.py \
            --busco-dir {input.buscos} \
            --out-dir {output.genes_dir} \
            --min-taxa {params.min_taxa} \
            --min-completeness {params.min_comp} \
            --gene-report {output.gene_report} \
            --taxon-report {output.taxon_report}
        """


# ------------------------------------------------------------------------------
# 4) Alinhamento (MAFFT) - um job para todos os genes
# Milhares de alinhamentos minusculos: fazer um job Snakemake por gene custaria
# mais em overhead do que o alinhamento em si. Paraleliza com xargs dentro da
# regra. Mesma razao na regra de trimming.
# ------------------------------------------------------------------------------
```

</details>

<details><summary><code>phylo_gene_trees</code> — phylogenomics.smk (shell)</summary>

```
        """
        exec > {log} 2>&1
        set -euo pipefail
        mkdir -p $(dirname {params.prefix})

        # -S = uma arvore por alinhamento, sem particionar
        iqtree3 -S {input.trim_dir}/aln \
                -m {params.model} \
                -T {threads} \
                --prefix {params.prefix} \
                -redo

        test -s {output.treefile}
        """
```

</details>

<details><summary><code>phylo_summary</code> — phylogenomics.smk (run)</summary>

```
        used = sum(1 for i, l in enumerate(open(input.genes)) if i and l.split("\t")[2] == "USADO")
        inc = [l.split("\t")[0] for i, l in enumerate(open(input.taxa))
               if i and l.split("\t")[2] == "INCLUIDO"]
        exc = [l.split("\t")[0] for i, l in enumerate(open(input.taxa))
               if i and l.split("\t")[2] == "EXCLUIDO"]
        with open(output.summary, "w") as fh:
            fh.write("=" * 54 + "\n")
            fh.write(f" FILOGENOMICA - CLADO: {wildcards.clade.upper()}\n")
            fh.write("=" * 54 + "\n\n")
            fh.write(f"Lineage BUSCO        : {phylo_clade_cfg(wildcards.clade, 'busco_lineage')}\n")
            fh.write(f"Modelo IQ-TREE       : {phylo_clade_cfg(wildcards.clade, 'iqtree_model')}\n")
            fh.write(f"Outgroup(s)          : {', '.join(phylo_outgroups(wildcards.clade))}\n\n")
            fh.write(f"Taxons incluidos     : {len(inc)}\n")
            for t in inc:
                fh.write(f"  + {t}\n")
            if exc:
                fh.write(f"Taxons excluidos     : {len(exc)}\n")
                for t in exc:
                    fh.write(f"  - {t}\n")
            fh.write(f"\nGenes na supermatriz : {used}\n\n")
            fh.write("Arvores:\n")
            # O rotulo acompanha o modo REALMENTE usado. Fixo em
            # "(particionada)" ele mentia: o default passou a ser nao
            # particionado depois do OOM, e o resumo e' o que alguem le para
            # saber o que foi feito.
            modo = ("particionada, uma particao por gene"
                    if phylo_clade_cfg(wildcards.clade, "concat_partitioned")
                    else "nao particionada, modelo unico")
            fh.write(f"  concatenada ({modo}) : {input.concat}\n")
            fh.write(f"  coalescencia (ASTRAL)      : {input.astral}\n")
            fh.write("\nNOTA: divergencia entre as duas topologias e' informacao\n")
            fh.write("biologica (ILS, introgressao), nao necessariamente erro.\n")
            fh.write("=" * 54 + "\n")


# ==============================================================================
# BARCODES TAXONOMICOS (ITS e D1/D2)
# Independente da filogenomica e muito mais barato. Para descricao de especie
# nova de levedura, a D1/D2 da LSU (26S) e o ITS sao os marcadores padrao -
# e' o que permite comparar diretamente com a literatura e com as bases de
# colecao (CBS/Westerdijk), onde a maioria das especies so tem esses loci.
#
# Opera por AMOSTRA da pipeline, nao por clado.
#
# Limitacao conhecida: o cluster de rDNA e' altamente repetitivo e montador de
# short read costuma colapsa-lo ou fragmenta-lo. Se a SSU e a LSU cairem em
# contigs diferentes, o ITS nao e' extraivel - o script reporta isso em vez de
# inventar uma sequencia.
# ==============================================================================
```

</details>

<details><summary><code>phylo_supermatrix</code> — phylogenomics.smk (shell)</summary>

```
        """
        exec > {log} 2>&1
        set -euo pipefail
        mkdir -p $(dirname {output.fasta})
        python3 scripts/phylogenomics/concat_alignments.py \
            --aln-dir {input.trim_dir}/aln \
            --out-fasta {output.fasta} \
            --out-particoes {output.particoes}
        """
```

</details>

<details><summary><code>phylo_tree_concat</code> — phylogenomics.smk (shell)</summary>

```
        """
        exec > {log} 2>&1
        set -euo pipefail
        mkdir -p $(dirname {params.prefix})

        # -p (uma particao por gene) e' mais rigoroso e pode ser PROIBITIVO.
        # Medido aqui com 17 taxons e 2.295 genes: gastou ~6 h de CPU e
        # estourou 24 GB, morto pelo OOM killer na criacao dos valores de
        # bootstrap, depois de concluir a busca de ML e o SH-aLRT. A mesma
        # matriz sem particionar rodou em minutos e deu topologia IDENTICA,
        # com 13 dos 14 nos em 100/100. Default desligado por isso.
        if [ "{params.particionado}" = "True" ]; then
            echo "[INFO] modo PARTICIONADO (uma particao por gene)."
            echo "[AVISO] custo de memoria cresce com o numero de genes;"
            echo "[AVISO] com milhares de particoes isto ja estourou 24 GB aqui."
            MODO="-p {input.particoes} -s {input.fasta}"
        else
            echo "[INFO] modo NAO PARTICIONADO (modelo unico na supermatriz)."
            MODO="-s {input.fasta}"
        fi

        iqtree3 $MODO \
                -m {params.model} \
                -B {params.ufboot} \
                --alrt {params.alrt} \
                -o {params.outgroup} \
                -T {threads} \
                --prefix {params.prefix} \
                -redo

        test -s {output.treefile}
        """


# ------------------------------------------------------------------------------
# 7) Arvores por gene (-S) + 8) coalescencia (ASTRAL)
# Duas abordagens independentes: concatenacao assume uma historia unica,
# coalescencia acomoda conflito entre genes (ILS). Discordancia entre as duas
# arvores e' informacao, nao erro.
# ------------------------------------------------------------------------------
```

</details>

<details><summary><code>phylo_trim</code> — phylogenomics.smk (shell)</summary>

```
        """
        exec > {log} 2>&1
        set -euo pipefail
        # Os alinhamentos vao num SUBdiretorio 'aln/', nao na raiz do output.
        # Motivo: o Snakemake cria um .snakemake_timestamp dentro de todo output
        # directory(), e o IQ-TREE, ao receber um diretorio em -p/-S, tenta ler
        # TODO arquivo dele como alinhamento e aborta no timestamp.
        mkdir -p {output.trim_dir}/aln

        ls {input.aln_dir}/*.faa \
          | xargs -P {threads} -I{{}} sh -c \
            'clipkit "$1" -m {params.mode} -o "{output.trim_dir}/aln/$(basename "$1")" > /dev/null' _ {{}}

        M=$(ls {output.trim_dir}/aln/*.faa 2>/dev/null | wc -l)
        echo "[INFO] alinhamentos trimados: $M"
        [ "$M" -gt 0 ] || {{ echo "[ERRO] trimming nao produziu nada" >&2; exit 1; }}

        # ClipKIT pode zerar um alinhamento muito gappy; remove os vazios para
        # nao quebrar o IQ-TREE mais adiante
        for f in {output.trim_dir}/aln/*.faa; do
            if ! grep -q '[A-Za-z]' "$f"; then
                echo "[AVISO] alinhamento vazio apos trimming, removido: $(basename $f)"
                rm -f "$f"
            fi
        done
        echo "[INFO] restantes: $(ls {output.trim_dir}/aln/*.faa 2>/dev/null | wc -l)"
        """


# ------------------------------------------------------------------------------
# 6) Arvore concatenada (supermatriz particionada)
# O IQ-TREE aceita um DIRETORIO em -p: ele mesmo concatena e monta as particoes,
# uma por gene. Nao precisa de script de supermatriz.
# ------------------------------------------------------------------------------
# Construcao da supermatriz em regra SEPARADA, e SEM container, de proposito.
# O bloco shell de uma regra com `container:` roda DENTRO do container, e a
# imagem do IQ-TREE nao tem interprete Python - chamar o script de dentro dela
# falha com `python3: command not found`. Mesma armadilha dos BioContainers de
# blast e emboss, que tambem nao tem Python.
```

</details>

<details><summary><code>phylo_validate_layout</code> — phylogenomics.smk (run)</summary>

```
        clade = wildcards.clade
        taxa = phylo_taxa(clade)

        if not taxa:
            raise ValueError(
                f"Clado '{clade}' nao tem nenhum genoma em "
                f"{PHYLO_ROOT / clade / 'genomes'}/.\n"
                f"Esperado: arquivos <PREFIXO>_<nome>.fa.gz com prefixo "
                f"SAMPLE_, REF_ ou OUTGROUP_."
            )

        bad = [t for t in taxa if not t.startswith(PHYLO_ROLES)]
        if bad:
            raise ValueError(
                f"Genomas sem prefixo de papel reconhecido em '{clade}': {bad}\n"
                f"Use SAMPLE_, REF_ ou OUTGROUP_."
            )

        if not phylo_outgroups(clade):
            raise ValueError(
                f"Clado '{clade}' nao tem nenhum OUTGROUP_*. A arvore nao pode "
                f"ser enraizada.\n"
                f"Adicione ao menos um genoma OUTGROUP_<taxon>.fa.gz."
            )

        min_taxa = phylo_clade_cfg(clade, "min_taxa_per_gene")
        if len(taxa) < min_taxa:
            raise ValueError(
                f"Clado '{clade}' tem {len(taxa)} taxons, mas "
                f"min_taxa_per_gene={min_taxa} - nenhum gene passaria o filtro "
                f"de ocupancia.\n"
                f"Inclua mais referencias ou baixe min_taxa_per_gene."
            )

        Path(output.ok).parent.mkdir(parents=True, exist_ok=True)
        with open(output.ok, "w") as fh:
            fh.write(f"clado: {clade}\n")
            fh.write(f"lineage: {phylo_clade_cfg(clade, 'busco_lineage')}\n")
            fh.write(f"taxons: {len(taxa)}\n")
            for t in taxa:
                fh.write(f"  {t}\n")


# ------------------------------------------------------------------------------
# 2) BUSCO por taxon, todos contra a mesma lineage do clado
# ------------------------------------------------------------------------------
```

</details>

<details><summary><code>pypolca</code> — assembly.smk (shell)</summary>

```
        """
        pypolca run \
            -a {input.assembly} \
            -1 {input.r1} \
            -2 {input.r2} \
            -t {threads} \
            -o {params.outdir} \
            -p {params.prefix} \
            --careful \
            -f \
            > {log} 2>&1
        """


# Chamada so se a amostra tiver algo diferente de "none" na coluna "reference_genome" em samples.tsv
# RagTag usa um genoma de referência pra montar os scaffolds
```

</details>

<details><summary><code>quast</code> — assembly.smk (shell)</summary>

```
        """
        quast.py {input.assembly} \
                 -o {params.outdir} \
                 -t {threads} \
                 --eukaryote \
                 > {log} 2>&1
        """
```

</details>

<details><summary><code>ragtag_scaffold</code> — assembly.smk (shell)</summary>

```
        """
        ragtag.py scaffold {input.reference} {input.assembly} -o {params.outdir} -t {threads} -u > {log} 2>&1
        """

# Padroniza o nome do arquivo final pra aceitar tanto 
# o resultado do RagTag quanto do seqtk
```

</details>

<details><summary><code>record_input_checksums</code> — assembly.smk (shell)</summary>

```
        """
        exec > {log} 2>&1
        set -euo pipefail
        mkdir -p $(dirname {output.md5})
        md5sum {input.r1} {input.r2} > {output.md5}
        cat {output.md5}
        """


# trimming and pre-processing
```

</details>

<details><summary><code>spades</code> — assembly.smk (shell)</summary>

```
        """
        spades.py \
            -1 {input.r1} -2 {input.r2} \
            -o {params.outdir} \
            -t {threads} \
            -m {params.mem_gb} \
            {params.mode} \
            {params.kmers} \
            {params.cov} \
            > {log} 2>&1
        """

# REMOVE CONTIGS PEQUENAS (MENORES DE 500pb)
```

</details>

<details><summary><code>telomere_explore</code> — characterization.smk (shell)</summary>

```
        """
        exec > {log} 2>&1
        set -euo pipefail
        mkdir -p $(dirname {output.motifs})
        tidk explore --minimum {params.kmin} --maximum {params.kmax} \\
            {input.assembly} > {output.motifs}
        echo "[OK] candidatos encontrados:"
        head -5 {output.motifs}
        """
```

</details>

<details><summary><code>telomere_report</code> — characterization.smk (shell)</summary>

```
        """
        exec > {log} 2>&1
        set -uo pipefail
        # primeira linha de dados do tidk explore = motivo mais frequente.
        # Se o tidk nao achar nada, cai para TTAGGG (motivo canonico) apenas
        # para produzir um relatorio negativo informativo, em vez de falhar.
        MOT=$(awk 'NR>1 && $1 ~ /^[ACGT]+$/ {{print $1; exit}}' {input.motifs})
        if [ -z "$MOT" ]; then
            echo "[AVISO] tidk explore nao encontrou motivo; usando TTAGGG"
            MOT=TTAGGG
        fi
        echo "[INFO] motivo: $MOT"
        python3 scripts/telomere_report.py \\
            --assembly {input.assembly} --motif "$MOT" \\
            --window {params.janela} --min-copies {params.minc} \\
            --report {output.report}
        """


# ------------------------------------------------------------------------------
# MITOGENOMA
# Montado das READS, nao da montagem nuclear: o mitocondrio tem cobertura muito
# mais alta e o GetOrganelle explora isso. Unidade publicavel por si e util em
# filogenia.
# ------------------------------------------------------------------------------
```

</details>

<details><summary><code>unify_assembly</code> — assembly.smk (shell)</summary>

```
        """
        # Symlink relativo com nome unificado (relativo => results/ pode ser movido)
        ln -sf {params.rel_src} {output.final_assembly}
        """


# Checks for contamination
```

</details>

<details><summary><code>verify_sample_identity</code> — phylogenomics.smk (shell)</summary>

```
        """
        exec > {log} 2>&1
        python3 scripts/verify_sample_identity.py \
            --assembly {input.assembly} \
            --sanger {input.sanger} \
            --sample {wildcards.sample} \
            --report {output.report}
        """
```

</details>

