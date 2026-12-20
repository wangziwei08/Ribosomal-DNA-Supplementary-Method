# Computational Methods for 5S and Candidate 45S rDNA Analyses in *Sedum lineare*

This repository archives the scripts, summary tables, representative sequences, and finalized figures used to characterize 5S and candidate 45S ribosomal DNA (rDNA) organization across both curated haplotype-phased assemblies (`hap1` and `hap2`) of *Sedum lineare* Thunb. (accession `SGU-SL-01`).

## Finalized Curated Assembly Inputs (Figshare DOI: `10.6084/m9.figshare.31819792`)

All tables and figures in this release were generated directly from the final gap-free (`0 N`), haplotype-phased assemblies (`Sedum_lineare_hap1.fa`: 205,920,925 bp across 192 contigs; `Sedum_lineare_hap2.fa`: 219,534,905 bp across 139 contigs; uniform chromosome identifiers `chr1_1`–`chr18_1` and `chr1_2`–`chr18_2`):

- `Sedum_lineare_hap1.fa` / `Sedum_lineare_hap2.fa` (and `.fa.fai` indices)
- `Sedum_lineare_hap1.rRNA.barrnap.gff` / `Sedum_lineare_hap2.rRNA.barrnap.gff`
- `Sedum_lineare_hap1.ncRNA.infernal.gff3` / `Sedum_lineare_hap2.ncRNA.infernal.gff3`
- `Sedum_lineare_hap1.5S_rDNA.blastn.tsv` / `Sedum_lineare_hap2.5S_rDNA.blastn.tsv`
- `Sedum_lineare_hap1.45S_rDNA_units.tsv` / `Sedum_lineare_hap2.45S_rDNA_units.tsv`

## Verified Software Versions

- **Barrnap**: `v0.9` (`--kingdom euk`; 18S, 5.8S, and 28S/26S rRNA HMM prediction)
- **Infernal**: `v1.1.5` (`cmscan --rfam --cut_ga --nohmmonly --oskip --clanin Rfam.clanin`) against **Rfam `v15.0`** (4,178 models)
- **BLAST+**: `v2.5.0` (`blastn -task blastn-short`, `>=98%` identity against the shared 119 bp 5S rDNA query)
- **tRNAscan-SE**: `v2.0.12` (tRNA annotation)
- **Python**: `3.10+` with `matplotlib`, `numpy`, `pandas`

## Key Results Summary (Synced to Manuscript Table 6 & Figures 5–6)

- **5S rDNA major chromosomes (`blastn-short`, `>=98%` identity, subject-level `qcovs >= 100%`; Figure 5, shared 0–15 Mb physical scale):**
  - `hap1`: `chr2_1` (14.13 Mb, **584** hits) and `chr12_1` (9.33 Mb, **1,683** hits) — **2,267** hits total (per-HSP full-query `119/119 bp` hits across all chromosomes: **1,656** chromosomal / **1,657** whole-genome)
  - `hap2`: `chr2_2` (13.42 Mb, **1,865** hits) and `chr12_2` (9.18 Mb, **1,271** hits) — **3,136** hits total (per-HSP full-query `119/119 bp` hits across all chromosomes: **2,515** chromosomal / **2,516** whole-genome)
- **Candidate 45S rDNA clusters (strand-aware, co-oriented Barrnap v0.9 18S–5.8S–26S/28S predictions within `<=10 kb`: `+` strand `18S < 5.8S <= 26S`, `-` strand `26S <= 5.8S < 18S`; Figure 6, exact FASTA lengths on shared 0–13 Mb scale):**
  - `hap1`: **196** chromosomal clusters (major 3' subtelomeric candidate NORs in Figure 6: `chr6_1` 11.97 Mb [**46**], `chr8_1` 11.43 Mb [**48**], `chr16_1` 8.32 Mb [**50**]; additional chromosomal arrays: 5'-subtelomeric minus-strand `chr14_1` [**25**], `chr7_1` [**21**], `chr18_1` [**6**]) and **966** whole-genome clusters (median span 5,798 bp)
  - `hap2`: **238** chromosomal clusters (major 3' subtelomeric candidate NORs in Figure 6: `chr6_2` 12.60 Mb [**50**], `chr8_2` 10.81 Mb [**52**], `chr16_2` 8.78 Mb [**72**]; additional chromosomal arrays: 5'-subtelomeric minus-strand `chr14_2` [**48**], `chr18_2` [**12**], `chr17_2` [**4**]) and **1,326** whole-genome clusters (median span 5,798 bp)
  - *Methodological note:* Because Barrnap's eukaryotic `28S` HMM commonly encompasses the nested `5.8S` interval, and because **47** `hap1` / **70** `hap2` whole-assembly pairings (**19** `hap1` / **23** `hap2` chromosomal pairings) include a partial Barrnap component, paired triplets are designated as **candidate 45S rDNA clusters**.

## Repository Layout

- `scripts/`: `find_45s_clusters.py`, `build_5s_98_outputs.py`, `plot_fig5_fig6_rdna.py`, `extract_representative_45s.py`, `extract_shared_representative_45s.py`
- `tables/`: Finalized `hap{1,2}_45S_units.tsv`, `hap{1,2}_45S_summary.tsv`, `45S_summary.txt`, `main_table_5S_98id100cov.tsv`, and representative 45S summaries
- `figures/`: Finalized `Figure_5_5S_rDNA.{png,pdf}` and `Figure_6_45S_rDNA.{png,pdf}`
- `sequences/`: Shared 119 bp 5S query and representative 45S sequences
- `methods/`: Concise workflow notes
- `tests/`: Automated integrity checks verifying script syntax, strand-aware `+`/`-` 45S pairing invariance, and table consistency against final chromosome lengths
