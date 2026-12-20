# Computational Methods for 5S and Candidate 45S rDNA Annotation (*Sedum lineare*)

## 1. 5S rDNA Mapping (`BLAST+ v2.5.0`)
The most abundant identical 119 bp 5S sequence shared between both haplotypes (`sequences/shared_most_common_5S.fa`) was aligned against both full curated assemblies (`Sedum_lineare_hap1.fa` and `Sedum_lineare_hap2.fa`) using `blastn -task blastn-short` (`BLAST+ v2.5.0`, `>=98%` sequence identity). Two complementary coverage summaries were computed directly from the released whole-assembly outputs (`Sedum_lineare_hap{1,2}.5S_rDNA.blastn.tsv`):
1. **Subject-level coverage (`qcovs >= 100%`) on major 5S-bearing chromosomes (`chr2` and `chr12`)**: 584 hits on `chr2_1` (14.13 Mb), 1,683 on `chr12_1` (9.33 Mb), 1,865 on `chr2_2` (13.42 Mb), and 1,271 on `chr12_2` (9.18 Mb), binned in 250 kb windows on a shared 0–15 Mb physical axis (`figures/Figure_5_5S_rDNA.{png,pdf}`).
2. **Per-HSP full-query coverage (`qcovhsp = 100%` of the 119 bp query)**: 1,656 chromosomal (1,657 whole-genome) in `hap1` and 2,515 chromosomal (2,516 whole-genome) in `hap2`.

## 2. Candidate 45S rDNA Cluster Pairing (`Barrnap v0.9`)
Eukaryotic rRNA features (`18S`, `5.8S`, and `28S`/`26S`) were annotated across both full curated assemblies using `barrnap --kingdom euk` (`v0.9`). Co-oriented `18S`, `5.8S`, and `26S` predictions occurring within a `<=10 kb` genomic span on the same strand were grouped into candidate 45S rDNA clusters via `scripts/find_45s_clusters.py`, yielding 172 chromosomal (851 whole-genome) candidate clusters in `hap1` and 207 chromosomal (1,090 whole-genome) candidate clusters in `hap2`. Major 3' subtelomeric candidate NOR chromosomes (`chr6`, `chr8`, and `chr16`) are plotted using exact chromosome lengths extracted directly from `.fa.fai` indices on a shared 0–13 Mb physical scale (`figures/Figure_6_45S_rDNA.{png,pdf}`).

## 3. Additional ncRNA Annotation (`Infernal v1.1.5` + `Rfam v15.0`, `tRNAscan-SE v2.0.12`)
Whole-assembly non-coding RNA scans were performed with `Infernal v1.1.5` (`cmscan --rfam --cut_ga --nohmmonly --oskip --clanin Rfam.clanin`) against `Rfam v15.0` (4,178 models) and `tRNAscan-SE v2.0.12`. Full GFF3 outputs are archived on Figshare (`https://doi.org/10.6084/m9.figshare.31819792`).
