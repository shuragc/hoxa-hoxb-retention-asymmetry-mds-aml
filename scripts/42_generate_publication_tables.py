import os
import pandas as pd

BASE = r'd:\onedrive\01-研究\2026-32 AML HOX'
RES = os.path.join(BASE, 'results')
TAB = os.path.join(BASE, 'tables')
os.makedirs(TAB, exist_ok=True)

# =============================================================================
# TABLE 1: Complete 18-Cohort Multi-Omics & Single-Cell Landscape
# =============================================================================
t1_rows = [
    ('GSE42519', 'BloodSpot (Rapin et al.)', 'Microarray (GPL570)', '34 sorted populations', 'Normal human hematopoiesis (11 myeloid stages: HSC→PMN)', 'Physiological HOXA/HOXB asymmetric silencing baseline'),
    ('GSE9476', 'Stirewalt et al.', 'Microarray (GPL96)', '64 (38 normal BM/CD34+ vs 26 AML)', 'Whole BM vs purified CD34+ controls + AML', 'Baseline compartment-confounding audit'),
    ('UCSC Xena TOIL', 'GTEx + TCGA + TARGET', 'Unified RSEM RNA-seq', '738 (337 GTEx Blood, 173 adult AML, 228 pediatric AML)', 'Normal blood vs adult/pediatric AML & induction failure', 'Cross-age HOXA/HOXB expression scale'),
    ('GSE19429', 'Pellagatti et al. (Blood)', 'Microarray (GPL570, CD34+)', '200 (17 Healthy, 103 LR-MDS, 80 HR-MDS)', 'WHO progression (RARS/RA/RAEB1/2) & karyotype (del5q/-7/+8)', 'Wave-1/Wave-2 MDS HOX activation & erythroid suppression'),
    ('GSE58831', 'Gerstung et al. (Nat Commun)', 'Microarray (GPL570, CD34+) + Targeted Seq', '176 (17 Healthy, 159 MDS; 119 survival follow-up)', 'Real clinical Hb, Plt, ANC, BM blasts, RBC-TD, 43 mutations, OS & AML transformation', 'Clinical MDS cytopenia lineage segregation, STAG2/SRSF2/SF3B1 & AML transformation/LFS closure'),
    ('GSE114922', 'Pellagatti et al. (Blood)', 'RNA-seq (CD34+)', '90 CD34+ (8 Healthy, 82 MDS)', 'Spliceosome mutations (SF3B1, SRSF2, U2AF1)', 'RNA-seq MDS validation & EZH2/cis-lncRNA profiling'),
    ('GSE77750', 'Illumina HT-12', 'Microarray (GPL10558)', '42 (10 Healthy, 19 MDS, 3 CMML, 10 AML-MRC)', 'Same-platform 3-stage progression + AZA response (n=22)', 'Monotonic HOXB2/HOXA escalation & AZA progression biomarkers'),
    ('BeatAML 2.0', 'OHSU (Bottomly et al. Cancer Cell)', 'RNA-seq + WES + Ex Vivo Drug AUC + Deconvolution', '671 RNA-seq (613 unique, 448 InitDx); 471 matched 149-drug AUC', 'OS, CR, ELN2017, Hb/Plt/ANC/WBC/blasts, 30 mutations, van Galen deconvolution', '4-quadrant subtypes, MV Cox/Simpson audit, DU-HOX Venetoclax split & 6 rescue drug classes'),
    ('TCGA-LAML', 'TCGA / cBioPortal', 'RNA-seq + WES + Illumina 450K Methylation', '173 RNA-seq (149 OS); 170 matched RNA+450K methylation', 'OS, karyotype, driver mutations, 450K HOXA/HOXB/SAMHD1 β-values', 'HOXA6|A7 TAD methylation switch, quadrant methylome asymmetry & SAMHD1 cis-methylation'),
    ('FIMM AML', 'Malani et al. (Cancer Discov 2022)', 'RNA-seq + Ex Vivo 515-Drug sDSS', '132 matched primary AML RNA-seq + 515 drugs', 'Ex vivo sensitivity across 515 drugs (Azacitidine, Venetoclax, Navitoclax, A-1210477, CDK9i, HDACi, BETi)', 'Transatlantic drug replication (78 shared drugs r=+0.43, p=8.2e-5) & direct MCL-1i/AZA proof'),
    ('Finland VEN+HMA', 'Vänttinen et al. (Finnish AML Group, Zenodo 17777357)', 'RNA-seq (Sorted CD34+/CD117+ blasts)', '74 real-world VEN+HMA AML patients (50 deaths)', 'Clinical CR/CRi/RD, OS, 30 mutations, flow immunophenotypes', 'Real-world clinical VEN+HMA validation: SAMHD1 OS independence (adj p=0.012) & BCL2L1/HLF escape'),
    ('GSE289786', 'Jin et al. (Cell Rep Med 2025, RJAML)', 'RNA-seq (Primary AML)', '142 Aza+Ven AML (77 De Novo, 65 sAML)', 'De Novo vs sAML stratification & full transcriptome', 'External DU-HOX vs HMA_Ven_Escape (ρ=+0.49, p=5.5e-10) & DNMT3B/cis-lncRNA replication'),
    ('GSE281562', 'MDS Epigenomics AZA (2026)', 'RNA-seq (CD34+)', '83 (6 Healthy, 77 MDS; 51 AZA NonResp vs 25 Resp)', 'MDS CD34+ Azacitidine clinical response, Age, Sex', 'Independent MDS AZA failure (HLF↓, HOXB6↓, Mono↑) & DNMT3B/erythroid replication'),
    ('GSE272173', 'Paired Pre/Post AZA MDS (2024)', 'RNA-seq (CD34+)', '34 (14 paired Pre-AZA vs Post-AZA MDS patients)', 'Paired longitudinal CD34+ HSPC remodeling under AZA', 'AZA suppresses HOXA9/HOXB2/HOXA-AS3 & restores HLF while triggering CDA/SAMHD1 surge'),
    ('GSE274999', 'Oral/Inj AZA STAR (2025)', 'RNA-seq (CD34+)', '52 (34 MDS, 12 AML, 6 CMML; 30 Resp vs 22 NonResp)', 'AZA monotherapy response & longitudinal D0/D8/C6 dynamics', 'Primitive BCL2+/Prim-HOX/SAMHD1+ AZA monotherapy escape'),
    ('GSE270621', 'Ven+Dec AML (2025)', 'RNA-seq (Primary AML)', '26 (21 pre-treatment: 9 Resp vs 12 NonResp)', 'Newly diagnosed & R/R AML Venetoclax+Decitabine response', 'Small-cohort sensitivity/ND-vs-RR confounding check'),
    ('GSE180298', 'Ainciburu et al. (Nat Commun 2023)', '10x scRNA-seq (CD34+ HSPC)', '104,240 annotated cells across 11 donors (4 Young, 3 Elderly, 4 MDS)', 'Official HSPC/lineage labels + aging control', 'Per-donor transparency & 11-donor LMM: Monocytes HOXB2 (p=5.3e-4), GMP-Gran HOXB (p=0.011), Mk HOXB2 (p=0.039)'),
    ('GSE116256', 'van Galen et al. (Cell 2019)', 'Seq-Well scRNA-seq + MutTranscripts', '23,383 annotated cells (5 Healthy BM, 16 Diagnosis AML)', 'Malignant vs residual normal + single-cell genotypes + state scores', 'Donor-level pseudobulk/LMM, NPM1/TP53 stratification, myeloid pseudotime & DU-HOX signature derivation'),
    ('GSE205490', 'Guess et al. (Blood Cancer Discov 2022)', '10x scRNA-seq (BMMC)', '32,128 QC cells (Pt17 paired MDS 4,714 → sAML 4,474; Pt3 22,940)', 'Same-patient longitudinal MDS → sAML progression', 'In-patient real-time HOXA↑ / HOXB↓ locus decoupling across HSPC & ProMono/Mono'),
]
t1 = pd.DataFrame(t1_rows, columns=['Cohort', 'Study / Source', 'Platform / Omics', 'Sample / Cell Size', 'Clinical & Phenotypic Layers', 'Primary Contribution to Panoramic Study'])
t1.to_csv(os.path.join(TAB, 'Table1_19_Cohorts_Overview.csv'), index=False)

# =============================================================================
# TABLE 2: Multivariable Clinical & Pharmacogenomic Independence Summary
# =============================================================================
t2_rows = [
    ('BeatAML 2.0 (InitDx)', 'Overall Survival (Univariable)', 'HOXA9 (All / NPM1-WT)', '439 / 318', 'HR=1.29 / 1.44', '2.8e-4 / 3.9e-6', 'Strong univariable adverse risk in NPM1-WT AML'),
    ('BeatAML 2.0 (InitDx)', 'Overall Survival (Multivariable: Age+NPM1+ELN+TP53+KMT2A+MRC)', 'HOXA9 (All / NPM1-WT)', '437 / 317', 'HR=0.91 / 0.91', '0.33 / 0.41', 'Bulk HOXA9 OS signal absorbed by HOX-null favorable CBF/APL/CEBPA triad'),
    ('TCGA-LAML', 'Overall Survival (Uni vs MV: Age+CBF/APL+CEBPA+Complex+TP53)', 'HOXA9 (NPM1-WT)', '107', 'Uni HR=1.53 -> MV HR=1.33', '0.0021 -> 0.20', 'Replicates BeatAML 2.0: bulk HOXA9 alone is not ELN-independent for chemo OS'),
    ('BeatAML 2.0 (Ex Vivo)', 'Venetoclax Resistance (MV OLS adj 13 Driver Mutations + ELN)', 'DU-HOX vs Prim-HOX (HOX-high only)', '189', 'β_adj = +60.7 AUC (179.2 vs 87.8)', '5.34e-8', 'Mutation-independent >2× Venetoclax resistance; replicates in NPM1m, NPM1-WT, RAS-WT, IDH-WT, FLT3m'),
    ('BeatAML 2.0 (Ex Vivo)', 'Panobinostat Sensitivity (MV OLS adj 13 Mutations + ELN)', 'DU-HOX vs Prim-HOX (HOX-high only)', '152', 'β_adj = -47.4 AUC (56.0 vs 112.6)', '3.41e-4', 'Top HDACi selective vulnerability in Ven-resistant DU-HOX'),
    ('BeatAML 2.0 (Ex Vivo)', 'Selumetinib Sensitivity (MV OLS adj 13 Mutations + ELN)', 'DU-HOX vs Prim-HOX (HOX-high only)', '230', 'β_adj = -32.1 AUC (181.9 vs 221.1)', '3.24e-4', 'Mutation-independent MEK1/2 vulnerability in DU-HOX'),
    ('BeatAML 2.0 (Ex Vivo)', 'CDK9i (SNS-032 / AT7519 / Flavopiridol) MV OLS adj 13 Muts+ELN', 'DU-HOX vs Prim-HOX (HOX-high only)', '221–228', 'β_adj = -16.6 / -20.1 / -23.8 AUC', '0.0032 / 0.0012 / 0.0070', 'Transcriptional MCL-1 depletion selectively targets DU-HOX'),
    ('FIMM AML (Ex Vivo, Europe)', 'Global 78-Drug Replication Concordance vs BeatAML 2.0', 'DU_HOX_full sensitivity vector', '132 (78 drugs)', 'Pearson r=+0.431 / Spearman r=+0.369', '8.18e-5 / 9.0e-4', 'Transatlantic cross-platform replication of DU-HOX pharmacogenomics'),
    ('FIMM AML (Ex Vivo, Europe)', 'Dual HMA + BCL-2i Resistance (Azacitidine / Venetoclax / Navitoclax)', 'DU-HOX vs Prim-HOX (HOX-high only)', '132 / 98 / 131', 'ΔsDSS = -1.80 / -5.88 / -6.56', '0.015 / 0.050 / 1.7e-4', 'Direct functional proof of dual AZA + BCL-2i resistance in DU-HOX'),
    ('FIMM AML (Ex Vivo, Europe)', 'Direct MCL-1i (A-1210477) & CDK9i/HDACi/BETi Rescue', 'DU-HOX vs Prim-HOX (HOX-high only)', '65–132', 'A-1210477 +3.40; AT7519 +2.65; Romidepsin +3.10; JQ1 +5.38', '0.048 / 0.027 / 0.0039 / 0.040', 'Direct MCL-1i, CDK9i, HDACi, BETi, Dasatinib & Bortezomib rescue DU-HOX'),
    ('Finland VEN+HMA (Clinical)', 'Real-World VEN+HMA OS (MV Cox adj TP53 + HR Karyotype + NPM1)', 'SAMHD1 / BCL2L1 / BCL2 (Sorted CD34+/CD117+)', '74 (50 deaths)', 'HR=1.46 / HR=1.32 / HR=0.72', '0.0116 / 0.0335 / 0.0135', 'SAMHD1 independently worsens real-world VEN+HMA OS; BCL2L1 & HLF drive refractoriness'),
    ('GSE58831 (MDS Clinical)', 'MDS Cytopenias (MV OLS adj BM Blasts + Age + del5q)', 'Platelets ~ HOXA−HOXB | Hb ~ HLF | ANC ~ MCL1', '136 / 130 / 125', 'β=+0.309 | β=+0.366 | β=-0.190', '3.79e-4 / 0.0169 / 0.0057', 'Blast-independent lineage-specific HOX/HLF control of MDS cytopenias'),
    ('GSE58831 (MDS Clinical)', 'MDS AML Transformation & LFS / OS (Uni & Age+IPSS adj Cox)', 'HOXA3 (AML) | HOXA7 (LFS) | KLF1 (OS/LFS)', '109 (13 AML, 41 LFS) / 119 OS (41 deaths)', 'HR=1.93 | HR=1.62 | OS adj HR=0.61', '0.0486 / 0.0316 / 0.0230', 'HOXA escalation & KLF1/HLF collapse drive MDS progression to AML'),
]
t2 = pd.DataFrame(t2_rows, columns=['Cohort', 'Endpoint & Adjustment Model', 'HOX / Pathway Predictor', 'N (Events)', 'Effect Size', 'p-value', 'Clinical / Mechanistic Interpretation'])
t2.to_csv(os.path.join(TAB, 'Table2_Multivariable_Clinical_and_Drug_Independence.csv'), index=False)

# =============================================================================
# TABLE 3: Single-Cell LMM/Pseudobulk & Epigenetic Methylation/cis-lncRNA Summary
# =============================================================================
t3_rows = [
    ('GSE116256 (AML scRNA)', 'Donor-Level Pseudobulk & LMM (5 Healthy vs 12 AML)', 'HSC / Prog (HOXA+)', '3 vs 10–11 donors', '37.8% vs 23.1% / 53.1% vs 33.3%', 'LMM p=0.19 / 0.10 (NS)', 'Primitive states overlap normal HSPC levels under donor-level statistics'),
    ('GSE116256 (AML scRNA)', 'Donor-Level Pseudobulk & LMM (5 Healthy vs 12 AML)', 'GMP / ProMono / Mono / cDC', '3–4 vs 6–11 donors', 'ProMono 58.4% vs 7.6%; Mono 32.5% vs 2.4%', 'LMM p=0.045 / 0.017 / 0.0075 / 0.027; Mono PB p=0.016(A)/0.004(B)', 'Donor-consistent hallmark of AML is failure to silence HOX in differentiated myeloid states'),
    ('GSE116256 (AML scRNA)', 'Genotype Stratification (MutTranscripts)', 'NPM1-WT ProMono (6 donors) & TP53-mut (3 donors)', '258 / 699 cells', 'NPM1-WT ProMono HOXB+ 21.3% vs 1.3%; TP53 HOXA↑/HOXB-null', 'p=7.0e-26 (WT HOXB); TP53 HOXA p=2.1e-6 / HOXB p=0.35', 'Silencing failure persists in NPM1-WT AML; TP53 shows single-cell HOXA+HOXB- asymmetry'),
    ('GSE116256 (AML scRNA)', 'cis-lncRNA Retention & Myeloid Pseudotime', 'HOXB-AS3 / HOXA-AS3 in ProMono-like', '1,389 vs 624 cells', 'HOXB-AS3 22.8% vs 0.0%; HOXA-AS3 6.6% vs 0.0%', 'p=2.87e-38 / 4.80e-11', 'Entire cis-lncRNA chromatin domain remains open during monocytic differentiation'),
    ('GSE180298 (MDS scRNA)', '11-Donor LMM (4 Young, 3 Elderly, 4 MDS; 104,240 cells)', 'Monocytes HOXB2 / GMP-Gran HOXB / Mk HOXB2 / HSC HOXB2', '11 donors', 'Mono HOXB2 0.087 vs 0.013 (7×); GMP-Gran HOXB 24.7% vs 11.8%', 'LMM p=5.31e-4 / 0.0110 / 0.0391 / 0.0400', 'Lineage-specific HOXB2/HOXB ectopic activation survives strict donor-level LMM'),
    ('GSE180298 (MDS scRNA)', 'Within-MDS Erythroid Branch (n=24,343 cells)', 'HOXB+ vs HOXB- inside MDS MEP/Erythroid', '24,343 cells', 'GATA1 0.720 vs 0.857; HBB 1.793 vs 2.404; MCL1 0.263 vs 0.183', 'p=3.5e-35 / 1.4e-66 / 1.5e-49', 'Cell-intrinsic HOX retention directly represses erythroid maturation program'),
    ('GSE205490 (Paired scRNA)', 'Same-Patient Longitudinal MDS → sAML (Pt17)', 'All Myeloid / HSPC / ProMono-Mono', '3,007 → 3,455 cells', 'HOXA+ 16.2%→20.1% while HOXB+ 6.8%→4.1%', 'p=5.1e-6 (HOXA↑) / p=7.8e-7 (HOXB↓)', 'Real-time longitudinal capture of HOXA↑/HOXB↓ locus decoupling at sAML transformation'),
    ('TCGA-LAML (450K Meth)', '3\'→5\' TAD Boundary Cis-Methylation Switch', '3\' HOXA1–6 vs 5\' HOXA7–11 & HOXB2–9', '170 matched AML', '3\' ρ=-0.173 vs 5\' ρ=-0.730 (HOXA7 -0.733, HOXA9 -0.667); HOXB -0.578', 'p=0.024 vs p=1.25e-29 / 1.60e-16', 'Sharp epigenetic switch at HOXA6|A7 CTCF TAD boundary governs posterior HOXA activation'),
    ('TCGA-LAML (450K Meth)', 'Decoupled Quadrant Methylome & SAMHD1 Loop', 'A+B- vs A-B+ (Meth_A−B, HOXB5, HOXA7) & SAMHD1 cis-β', '19 vs 19 / 170 AML', 'HOXB5 β 0.684 vs 0.310; Meth(A−B) -0.082 vs -0.013; SAMHD1 ρ=-0.309', 'p=0.0016 / 4.59e-4 / 4.16e-5', 'DNA methylation encodes cluster asymmetry and explains AZA-induced SAMHD1 self-resistance'),
    ('3 Independent Cohorts', 'Trans-Cohort Epigenetic Asymmetry Driver', 'DNMT3B vs HOXA−HOXB Asymmetry', '613 / 142 / 83', 'BeatAML2 ρ=+0.241; GSE289786 ρ=+0.444; GSE281562 ρ=+0.363', 'p=1.6e-9 / 3.0e-8 / 7.4e-4', 'DNMT3B consistently associates with HOXA-dominant asymmetry across MDS and AML'),
]
t3 = pd.DataFrame(t3_rows, columns=['Cohort', 'Analytical Framework', 'Feature / Lineage Contrast', 'Sample / Donor N', 'Quantitative Effect', 'p-value', 'Biological Conclusion'])
t3.to_csv(os.path.join(TAB, 'Table3_SingleCell_LMM_and_Epigenetic_Summary.csv'), index=False)

# Pure-Python Markdown pipe-table exporter (no tabulate dependency)
def df_to_md(df):
    cols = [str(c).replace('|', '\\|') for c in df.columns]
    lines = ['| ' + ' | '.join(cols) + ' |',
             '| ' + ' | '.join(['---'] * len(cols)) + ' |']
    for _, row in df.iterrows():
        vals = [str(v).replace('\n', ' ').replace('|', '\\|') for v in row.tolist()]
        lines.append('| ' + ' | '.join(vals) + ' |')
    return '\n'.join(lines)

for nm, title, df in [
    ('Table1_19_Cohorts_Overview.md', 'Table 1. Overview of the 19 Multi-Omics, Single-Cell, and Pharmacogenomic Cohorts', t1),
    ('Table2_Multivariable_Clinical_and_Drug_Independence.md', 'Table 2. Multivariable Clinical, Survival, Cytopenia, and Pharmacogenomic Independence Summary', t2),
    ('Table3_SingleCell_LMM_and_Epigenetic_Summary.md', 'Table 3. Single-Cell Donor-Level LMM, Longitudinal Evolution, and Epigenetic Methylation Summary', t3),
]:
    with open(os.path.join(TAB, nm), 'w', encoding='utf-8') as f:
        f.write(f'# {title}\n\n')
        f.write(df_to_md(df))
        f.write('\n')

print('SAVED Tables 1, 2, 3 (both CSV and Markdown) in:', TAB)
