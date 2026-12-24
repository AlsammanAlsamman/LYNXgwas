# LYNXgwas article data: 35 GWAS datasets, 7 diseases, 4 meta-analyses (results only)

This is the processed corpus behind the LYNXgwas article: 35 public GWAS summary-statistics datasets, five
per disease for schizophrenia, type 2 diabetes, coronary artery disease, Alzheimer's disease, rheumatoid
arthritis, inflammatory bowel disease and systemic lupus erythematosus, all on GRCh37, with 2,454
genome-wide-significant loci, and the four meta-analyses of the article that combine studies of one disease.

## Using it

The easiest way is from LYNXgwas itself: on the home page, click **Add example data** (or **Download** on
the banner shown when the example data is not installed yet). LYNXgwas downloads this file, checks it,
merges the 39 projects (35 datasets, 4 meta-analyses) and the cross-dataset run into your workspace, and fetches the GENCODE gene
annotation the projects use. Your own projects are never touched.

To install a copy you downloaded yourself, use **Add example data → Install from a file**. On the server
edition, the administrator installs it with `import-pack` and the projects are shown to every visitor,
read-only.

## What is included

For each of the 35 datasets, everything LYNXgwas shows:

- the loci, the genome-wide and per-locus viewer data, including the LD shown in the viewer
- the input checks: sample size, genome build, allele coding, genomic inflation with the QQ plot and, for
  the 15 datasets that report allele frequencies, the comparison with gnomAD
- fine-mapping (SuSiE, Wakefield ABF, GCTA-COJO), the MAGMA gene test, local heritability (HESS),
  LD-score heritability, regulatory-element enrichment and the causal-SNP ranking, as the latest run of each
  tool at each locus, with its provenance
- the cross-dataset run over all 35 datasets (the Locus Serpent Plot and the Gene Constellation), with its
  joint fine-mapping (mvSuSiE) runs
- the four meta-analysis projects (see below), with the same analyses as the datasets
- the Roadmap Epigenomics histone peaks used for the regulatory tracks (one reference epigenome per disease)

## What is not included, and what that means

- **The GWAS summary statistics.** They belong to the consortia that published them (see the table below)
  and are not redistributed here. Every result can be browsed without them. Re-running an analysis or
  defining new loci needs the original file: download it from its source and point the project at it.
- **The LD matrices, reference-panel subsets and other intermediate files** that LYNXgwas rebuilds itself
  when an analysis is run again. They need the 1000 Genomes reference panel, which is not included either.

The projects are marked *example data (results only)* in LYNXgwas, and the actions that need the original
summary statistics are switched off for them.

## Datasets

All datasets are of European ancestry except Wang et al. 2021 (Han Chinese).

| Disease | Dataset | LYNXgwas project | Loci |
|---|---|---|---|
| Schizophrenia | Trubetskoy et al. 2022 (PGC3) | scz-demo | 177 |
| | Pardiñas et al. 2018 (CLOZUK) | scz-src-clozuk2018 | 140 |
| | Ripke et al. 2014 (PGC2) | scz-src-pgc2-2014 | 94 |
| | Ripke et al. 2013 (Sweden) | scz-src-sweden2013 | 10 |
| | PGC 2011 (PGC1) | scz-src-pgc1-2011 | 8 |
| Type 2 diabetes | Xue et al. 2018 | t2d-demo | 135 |
| | FinnGen R12 | t2d-src-finngen-r12 | 306 |
| | DIAMANTE 2022 (Mahajan et al.) | t2d-src-diamante2022 | 207 |
| | Mahajan et al. 2018 | t2d-src-mahajan2018 | 58 |
| | Scott et al. 2017 (DIAGRAM) | t2d-src-scott2017 | 40 |
| Coronary artery disease | van der Harst & Verweij 2018 | cad-demo | 75 |
| | Aragam et al. 2022 | cad-src-aragam2022 | 209 |
| | Hartiala et al. 2021 | cad-src-hartiala2021 | 81 |
| | Nam et al. 2026 | cad-src-nam2026 | 72 |
| | Nikpay et al. 2015 | cad-src-nikpay2015 | 42 |
| Alzheimer's disease | Kunkle et al. 2019 | alz-demo | 15 |
| | EADB 2026 | alz-src-eadb2026 | 64 |
| | Bellenguez et al. 2022 | alz-src-bellenguez2022 | 55 |
| | Nicolas et al. 2025 | alz-src-nicolas2025 | 43 |
| | FinnGen R12 | alz-src-finngen-r12 | 19 |
| Rheumatoid arthritis | Ishigaki et al. 2022 | ra-demo | 65 |
| | FinnGen R12 | ra-src-finngen-r12 | 30 |
| | Eyre et al. 2012 | ra-src-eyre2012 | 13 |
| | Glanville et al. 2021 | ra-src-glanville2021 | 10 |
| | Stahl et al. 2010 | ra-src-stahl2010 | 5 |
| Inflammatory bowel disease | de Lange et al. 2017 (Crohn's disease) | ibd-demo | 91 |
| | Liu et al. 2015 (Crohn's disease) | ibd-src-liu2015 | 138 |
| | FinnGen R12 | ibd-src-finngen-r12 | 84 |
| | de Lange et al. 2017 (ulcerative colitis) | ibd-src-delange2017uc | 63 |
| | Zorina-Lichtenwalter et al. 2023 (Crohn's disease) | ibd-src-zorina2023 | 7 |
| Systemic lupus erythematosus | Bentham et al. 2015 | sle-src-bentham2015 | 40 |
| | Wang et al. 2021 (Han Chinese) | sle-src-wang2021 | 35 |
| | FinnGen R12 | sle-src-finngen-r12 | 12 |
| | Julià et al. 2018 | sle-src-julia2018 | 7 |
| | Verma et al. 2024 (Million Veteran Program) | sle-src-verma2024 | 4 |

## Meta-analyses

Studies of one disease whose null-SNP z-scores correlate below 0.1 (no detectable sample overlap) were combined
with the LYNXgwas meta-analysis into a new project each. Their meta-analysed summary statistics are not included,
like those of the datasets.

| Disease | Studies combined | Method | LYNXgwas project | Loci |
|---|---|---|---|---|
| Alzheimer's disease | Bellenguez 2022, FinnGen R12 | inverse-variance | meta-demo-alz | 76 |
| Inflammatory bowel disease | FinnGen R12, Zorina-Lichtenwalter 2023 | inverse-variance | meta-demo-ibd | 90 |
| Rheumatoid arthritis | FinnGen R12, Glanville 2021, Stahl 2010 | sample-size weighted | meta-demo-ra | 43 |
| Systemic lupus erythematosus | Bentham 2015, FinnGen R12, Julià 2018, Verma 2024 | inverse-variance | meta-demo-sle | 53 |

If you use these results, please cite the LYNXgwas article and the original publication of each dataset
you use.

## Files

- `projects/<project>/`: one LYNXgwas project per dataset
- `output/multi_locus/<run>/` and `output/mvsusie/<run>/`: the cross-dataset run and its joint
  fine-mapping
- `regulatory_data/`: Roadmap Epigenomics histone peaks (narrowPeak)
- `pack.json`: the pack's contents, and the files whose paths LYNXgwas fills in when it installs them

## Licence

The processed results are released under CC BY 4.0 (see `LICENSE.txt`). The underlying GWAS summary
statistics, the Roadmap Epigenomics data and GENCODE remain under their own terms.
