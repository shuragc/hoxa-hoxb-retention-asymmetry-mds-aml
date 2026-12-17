# HOXA/HOXB Retention and Asymmetry in MDS and AML

<!-- ZENODO-DOI-BADGE:START -->
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25328219.svg)](https://doi.org/10.5281/zenodo.25328219)
<!-- ZENODO-DOI-BADGE:END -->

Reproducible multi-omics, single-cell, DNA methylation, and transatlantic pharmacogenomics analysis code and processed summary tables accompanying the manuscript:

> **Differentiation-uncoupled *HOXA*/*HOXB* retention and epigenetic locus asymmetry link myelodysplastic cytopenias, leukemic transformation, and actionable drug vulnerabilities**
>
> **Authors:** Chao Guo\* (`guochao@cjfh.org.cn`, ORCID: `0000-0003-3729-4594`), Ya-yue Gao, and Zhen-ling Li  
> **Affiliation:** Department of Hematology, China-Japan Friendship Hospital, Beijing, China

---

## Study Overview

Across **19 independent cohorts** (**>3,200 bulk clinical/drug samples** and **159,751 single cells**) spanning North America, Europe, and Asia, this repository provides complete reproducible scripts and summary outputs demonstrating:

1. **Asymmetric physiological silencing & two-wave MDS activation:** *HOXB* extinguishes before CMP/GMP whereas posterior *HOXA* persists through GMP; MDS unfolds in Wave 1 (low-risk *HOXB2*/*HOXB4* and *MEIS1* activation with *HLF* collapse) followed by Wave 2 (high-risk *HOXA3/7/9/10* surge).
2. **Blast-independent MDS cytopenias & leukemic transformation (`GSE58831`, N=159):** *HOXB* selectively suppresses platelets (*HOXA*−*HOXB* adjusted $P=3.79\times10^{-4}$), *HLF* loss drives anemia ($P=0.017$) and RBC transfusion dependence ($P=0.019$), cohesin *STAG2* mutations co-activate both clusters, and *HOXA3*/*HOXA7* surge with *KLF1* collapse predicts AML transformation and leukemia-free survival.
3. **Donor-level single-cell rigor (`GSE116256`, 11-donor `GSE180298`, paired MDS→sAML `GSE205490`):** Under random-intercept linear mixed-effects models (LMMs), primitive AML HSC/progenitor *HOX* overlaps normal HSPCs ($P>0.10$), whereas differentiated myeloid states (`GMP`, `ProMono`, `Mono`, `cDC`) retain 18–70-fold ectopic *HOX* (`DU-HOX`) alongside open *HOXB-AS3*/*HOXA-AS3* cis-lncRNAs across both *NPM1*-mutant and *NPM1*-wildtype AML; paired MDS→sAML scRNA-seq captures real-time *HOXA*↑/*HOXB*↓ decoupling ($P\le5.1\times10^{-6}$).
4. **Epigenetic `HOXA6|HOXA7` TAD methylation switch & `SAMHD1` HMA self-resistance loop (`TCGA-LAML` 450K, N=170):** Sharp cis-methylation discontinuity at `HOXA6|HOXA7` (3' $\rho=-0.17$ vs 5' $\rho=-0.73, P=1.25\times10^{-29}$), reciprocal quadrant methylation (*HOXB5*, *HOXA7*), trans-cohort *DNMT3B* association, and constitutive promoter cis-methylation of *SAMHD1* ($\rho=-0.31, P=4.16\times10^{-5}$).
5. **Transatlantic pharmacogenomic replication & Two-Compartment Resistance Model (`BeatAML 2.0`, `FIMM AML`, `Finland_VENHMA`):** `DU-HOX` splits HOX-high AML into >2-fold, 13-mutation-independent venetoclax resistance ($P=5.34\times10^{-8}$) that replicates across 78 shared drugs in European FIMM AML ($r=+0.431, P=8.18\times10^{-5}$), proving dual azacitidine/BCL-2i resistance rescued by MCL-1 (`A-1210477`), CDK9, HDAC, MEK, BET, and SRC/ABL (`Dasatinib`, independent even of monocytic deconvolution, $P=8.3\times10^{-4}$) inhibitors. In real-world VEN+HMA-treated AML (`Finland_VENHMA`, N=74 sorted blasts), *SAMHD1* independently worsens OS ($\text{HR}=1.46, P=0.012$; adding *SAMHD1*/*BCL2L1*/*BCL2* elevates C-index from `0.573` to `0.666`, LRT $P=0.0056$).

---

## Repository Structure

```text
.
├── scripts/        # Complete Python 3.12 analysis, figure generation, and QC scripts (01–48)
├── results/        # Processed multi-omics, single-cell LMM, methylation, and drug summary CSVs
├── tables/         # Publication summary tables (CSV & Markdown)
├── figures/        # High-resolution 300 DPI multi-panel figures
├── .zenodo.json    # Structured Zenodo metadata (authors, ORCID, keywords, MIT license)
├── LICENSE         # MIT License
└── README.md       # Project documentation and cohort accession guide
```

> **Note on third-party raw data:** Raw primary expression matrices and 10x HDF5 files (~664 MB) are intentionally excluded from this repository to respect third-party redistribution terms and keep the archive lightweight. All 19 primary datasets are publicly available via the exact accessions listed below.

---

## Public Dataset Accessions (19 Cohorts)

| Layer | Cohort / Accession | Primary Source |
|---|---|---|
| **Normal Baselines** | `GSE42519`, `GSE9476`, `UCSC Xena TOIL` (GTEx/TCGA/TARGET) | NCBI GEO / UCSC Xena |
| **MDS Progression & Clinical** | `GSE19429`, `GSE58831` (+ Gerstung 2015 *Nat Commun* Supp Data 1), `GSE114922`, `GSE77750` | NCBI GEO / Nature Communications |
| **AML Multi-Omics & Ex Vivo Drugs** | `BeatAML 2.0` (`biodev/beataml2.0_data`), `TCGA-LAML` (`laml_tcga_pan_can_atlas_2018`, `laml_tcga_methylation_hm450`), `FIMM AML` (Malani et al., *Cancer Discov* 2022) | cBioPortal / GitHub / FIMM |
| **HMA & VEN+HMA Cohorts** | `Finland_VENHMA` (Zenodo `17777357`), `GSE289786`, `GSE281562`, `GSE272173`, `GSE274999`, `GSE270621` | Zenodo / NCBI GEO |
| **Single-Cell Atlases (159,751 cells)** | `GSE116256` (23,383 cells), `GSE180298` (104,240 cells, 11 donors), `GSE205490` (32,128 cells, paired MDS→sAML) | NCBI GEO |

---

## Analysis Pipeline Summary (`scripts/`)

- **`01`–`18`**: Cohort discovery, retrieval, bulk Normal/MDS/AML & HMA exploration, initial `GSE116256`/`GSE180298` single-cell parsing, and Figures 1–4.
- **`19`–`24`**: Multivariable Cox & Simpson's paradox audit, de novo `DU-HOX`/`Prim-HOX` signature derivation from full `GSE116256` matrices, BeatAML 2.0 149-drug scan, and 13-mutation + ELN2017 multivariable independence modeling.
- **`25`, `32`**: Donor-level pseudobulk & random-intercept LMM single-cell analyses (`GSE116256` with `MutTranscripts` stratification and myeloid pseudotime; 11-donor `GSE180298` audit).
- **`26`–`31`, `33`**: Cis-lncRNA/chromatin profiling, TCGA-LAML 450K DNA methylation (`HOXA6|HOXA7` TAD switch & `SAMHD1` cis-methylation), `GSE58831` MDS clinical cytopenias/mutations/AML transformation, and 2026 `GSE281562` MDS AZA validation.
- **`34`–`36`**: Publication multi-panel figure generation (Figures 5–7).
- **`37`–`42`**: External transatlantic replication (`FIMM AML` 515 drugs, 78 shared drugs), real-world `Finland_VENHMA` sorted-blast survival validation, `GSE289786` `XIST`/`RPS4Y1` sample-ID integrity audit, paired MDS→sAML `GSE205490` scRNA-seq, Figure 8, and summary table export.
- **`43`–`48`**: BeatAML 2.0 van Galen monocytic-hierarchy sensitivity audit, `Finland_VENHMA` incremental C-index/LRT modeling, Graphical Abstract, Supplementary Figure S3, journal formatting, and automated 3-part submission package QC audit.

---

## Software Environment

All scripts were executed under **Python 3.12** using: `numpy`, `pandas`, `scipy`, `statsmodels`, `scikit-learn`, `matplotlib`, `seaborn`, `h5py`, `openpyxl`, `Pillow`, and `python-docx`.

```bash
python -m venv .venv
pip install numpy pandas scipy statsmodels scikit-learn matplotlib seaborn h5py openpyxl pillow python-docx
```

---

## Citation & License

Code is released under the **MIT License**. If you use this code or processed summary tables in your research, please cite the accompanying manuscript and the archived Zenodo DOI badge shown above.
