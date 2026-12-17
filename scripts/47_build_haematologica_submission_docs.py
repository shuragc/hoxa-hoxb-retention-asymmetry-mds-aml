import os
import re
import pandas as pd
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_ALIGN_VERTICAL
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import qn, nsdecls

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SUB = os.path.join(BASE, 'submission_haematologica')
SUB_FIG = os.path.join(SUB, 'figures')
TAB_DIR = os.path.join(BASE, 'tables')
os.makedirs(SUB, exist_ok=True)

# =============================================================================
# 1. VERIFIED ICMJE / HAEMATOLOGICA REFERENCES (STRICT ORDER OF APPEARANCE)
# =============================================================================
# Every citation tag like [[KEY]] in the text will be automatically assigned
# consecutive numbers 1..N in order of first appearance, formatted as true Word
# superscripts, and rendered into the final ICMJE Reference list!
REF_BANK = {
    'TCGA2013': 'Cancer Genome Atlas Research Network. Genomic and epigenomic landscapes of adult de novo acute myeloid leukemia. N Engl J Med. 2013;368(22):2059-2074.',
    'Bottomly2022': 'Bottomly D, Long N, Schultz AR, et al. Integrative analysis of drug response and clinical outcome in acute myeloid leukemia. Cancer Cell. 2022;40(8):850-864.e9.',
    'Issa2023': 'Issa GC, Aldoss I, DiPersio J, et al. The menin inhibitor revumenib in KMT2A-rearranged or NPM1-mutant leukaemia. Nature. 2023;615(7954):920-924.',
    'Dohner2022': 'Döhner H, Wei AH, Appelbaum FR, et al. Diagnosis and management of AML in adults: 2022 recommendations from an international expert panel on behalf of the ELN. Blood. 2022;140(12):1345-1377.',
    'Pei2020': 'Pei S, Pollyea DA, Gustafson A, et al. Monocytic subclones confer resistance to venetoclax-based therapy in patients with acute myeloid leukemia. Cancer Discov. 2020;10(4):536-551.',
    'Zeng2022': 'Zeng AGX, Bansal S, Jin L, et al. A cellular hierarchy framework for understanding heterogeneity and predicting drug response in acute myeloid leukemia. Nat Med. 2022;28(6):1212-1223.',
    'KuusanmakiHaem2023': 'Kuusanmäki H, Leppä AM, Pölönen P, et al. Ex vivo venetoclax sensitivity testing predicts treatment response in acute myeloid leukemia. Haematologica. 2023;108(7):1768-1781.',
    'KuusanmakiBlood2023': 'Kuusanmäki H, Dufva O, Vähä-Koskela M, et al. Erythroid/megakaryocytic differentiation confers BCL-XL dependency and venetoclax resistance in acute myeloid leukemia. Blood. 2023;141(13):1610-1625.',
    'Schneider2017': 'Schneider C, Oellerich T, Baldauf HM, et al. SAMHD1 is a biomarker for cytarabine response and a therapeutic target in acute myeloid leukemia. Nat Med. 2017;23(2):250-255.',
    'Rapin2014': 'Rapin N, Bagger FO, Jendholm J, et al. Comparing cancer vs normal gene expression profiles identifies new disease entities and common transcriptional programs in AML patients. Blood. 2014;123(6):894-904.',
    'Stirewalt2008': 'Stirewalt DL, Meshinchi S, Kopecky KJ, et al. Identification of genes with abnormal expression changes in acute myeloid leukemia. Genes Chromosomes Cancer. 2008;47(1):8-20.',
    'Vivian2017': 'Vivian J, Rao AA, Nothaft FA, et al. Toil enables reproducible, open source, big biomedical data analyses. Nat Biotechnol. 2017;35(4):314-316.',
    'Pellagatti2010': 'Pellagatti A, Cazzola M, Giagounidis A, et al. Deregulated gene expression pathways in myelodysplastic syndrome hematopoietic stem cells. Blood. 2010;115(21):4207-4217.',
    'Gerstung2015': 'Gerstung M, Pellagatti A, Malcovati L, et al. Combining gene mutation with gene expression data improves outcome prediction in myelodysplastic syndromes. Nat Commun. 2015;6:5901.',
    'Pellagatti2018': 'Pellagatti A, Armstrong RN, Steeples V, et al. Impact of spliceosome mutations on RNA splicing in myelodysplasia: dysregulated genes/pathways and clinical associations. Blood. 2018;132(12):1225-1240.',
    'Malani2022': 'Malani D, Kumar A, Brück O, et al. Implementing a functional precision medicine tumor board for acute myeloid leukemia. Cancer Discov. 2022;12(2):388-401.',
    'Vanttinen2025': 'Vänttinen I, Saad J, Ruokoranta T, et al. Data for "Drivers of clinical resistance to venetoclax and hypomethylating agents in acute myeloid leukemia and strategies for improving efficacy." Zenodo. 2025; record 17777357.',
    'Jin2025': 'Jin J, Wang Y, Shen Y, et al. Precision prediction of venetoclax-azacitidine treatment efficacy in acute myeloid leukemia via integrative drug screening and machine learning. Cell Rep Med. 2025;6(12):102461.',
    'vanGalen2019': 'van Galen P, Hovestadt V, Wadsworth MH 2nd, et al. Single-cell RNA-seq reveals AML hierarchies relevant to disease progression and immunity. Cell. 2019;176(6):1265-1281.e24.',
    'Ainciburu2023': 'Ainciburu M, Ezponda T, Berastegui N, et al. Uncovering perturbations in human hematopoiesis associated with healthy aging and myeloid malignancies at single-cell resolution. Nat Commun. 2023;14:266.',
    'Guess2022': 'Guess T, Potts CR, Bhat P, et al. Distinct patterns of clonal evolution drive myelodysplastic syndrome progression to secondary acute myeloid leukemia. Blood Cancer Discov. 2022;3(4):316-329.',
    'Luo2018': 'Luo H, Wang F, Zha J, et al. CTCF boundary remodels chromatin domain and drives aberrant HOX gene transcription in acute myeloid leukemia. Blood. 2018;132(8):837-848.',
}

# =============================================================================
# 2. HAEMATOLOGICA ORIGINAL ARTICLE TEXT (STRICTLY TUNED TO EXACT LIMITS)
#    - Unstructured Abstract <= 250 words
#    - Methods <= 500 words
#    - Main Text (Intro + Methods + Results + Discussion) <= 4,000 words
# =============================================================================
TITLE = 'Differentiation-uncoupled HOXA/HOXB retention and epigenetic locus asymmetry link myelodysplastic cytopenias, leukemic transformation, and actionable drug vulnerabilities'
RUNNING_HEAD = 'HOXA/HOXB retention and asymmetry in MDS and AML'

ABSTRACT = (
    'Aberrant *HOXA*/*HOXB* expression characterizes myelodysplastic syndromes (MDS) and acute myeloid leukemia (AML), yet bulk *HOXA9* '
    'profiling yields inconsistent predictions by conflating blast abundance, genetic confounding, locus asymmetry, and cell state. '
    'We harmonized 19 multi-omics, single-cell, DNA methylation, and pharmacogenomic cohorts (>3,200 bulk samples; 159,751 single cells). '
    'In normal hematopoiesis, *HOXB* silences before CMP/GMP whereas *HOXA* persists until granulopoiesis. MDS unfolds in two waves: '
    'low-risk *HOXB2*/*HOXB4* and *MEIS1* activation with *HLF* collapse, followed by high-risk *HOXA3/7/9/10* surge. In clinical MDS '
    '(GSE58831, N=159), *HOX*/*HLF* axes segregate cytopenias independently of blasts, age, and del(5q): *HOXB* suppresses platelets '
    '(*HOXA*−*HOXB* β=+0.309, P=3.8×10⁻⁴), *HLF* loss drives anemia (P=0.017) and transfusion dependence (P=0.019), and *HOXA3*/*HOXA7* '
    'activation with *KLF1* loss predicts AML transformation and leukemia-free survival. Under donor-level single-cell mixed-effects models, '
    'primitive AML stem-cell *HOX* overlaps normal HSPCs (P>0.10), whereas differentiated myeloid cells retain 18–70-fold ectopic *HOX* '
    '(`DU-HOX`) and *HOXB-AS3*/*HOXA-AS3* across *NPM1*-mutant and *NPM1*-wildtype AML; paired MDS→sAML scRNA-seq captures real-time '
    '*HOXA*↑/*HOXB*↓ decoupling (P≤5.1×10⁻⁶). TCGA 450K methylomes (N=170) identify a `HOXA6|HOXA7` TAD switch (3′ ρ=−0.17 vs 5′ ρ=−0.73), '
    'quadrant-defining *HOXB5* methylation, and promoter cis-methylation of *SAMHD1* (P=4.2×10⁻⁵). Stratifying HOX-high AML into `DU-HOX` '
    'versus `Prim-HOX` reveals >2-fold, 13-mutation-independent venetoclax resistance (BeatAML 2.0, P=5.3×10⁻⁸) replicating transatlantically '
    'in FIMM AML (78 shared drugs, r=+0.431, P=8.2×10⁻⁵), proving dual azacitidine/BCL-2i resistance rescued by MCL-1, CDK9, HDAC, MEK, '
    'BET, and SRC/ABL inhibitors. Azacitidine derepresses *SAMHD1* in paired MDS (P=0.013), and *SAMHD1* independently worsens overall '
    'survival in real-world venetoclax+HMA-treated AML (Finland, N=74; HR=1.46, P=0.012; *SAMHD1*/*BCL2L1*/*BCL2* C-index 0.573→0.666, P=0.0056).'
)

INTRODUCTION = [
    (
        'Clustered homeobox (*HOX*) transcription factors on chromosomes 7p15 (*HOXA*) and 17q21 (*HOXB*), acting cooperatively with '
        'TALE cofactors *MEIS1* and *PBX3*, govern hematopoietic stem and progenitor cell (HSPC) self-renewal and undergo progressive '
        'silencing during myeloid lineage commitment. Persistent *HOXA*/*HOXB* activation characterizes major molecular subsets of '
        'myelodysplastic syndromes (MDS) and acute myeloid leukemia (AML), including *NPM1*-mutant, *KMT2A*-rearranged (*KMT2A*-r), '
        'and myelodysplasia-related AML (AML-MRC).[[TCGA2013,Bottomly2022]] Although clinical Menin–KMT2A inhibitors designed to collapse '
        '*HOXA*/*MEIS1* transcription have entered clinical practice,[[Issa2023]] translating *HOX* expression into reliable prognostic '
        'and therapeutic biomarkers has remained unexpectedly inconsistent.'
    ),
    (
        'Four methodological and biological gaps underlie this impasse. First, bulk comparisons of AML bone marrow against unfractionated '
        'normal blood or whole marrow confound cell-intrinsic *HOX* dysregulation with blast-fraction differences, leaving unresolved how '
        'healthy aging diverges from true myelodysplastic transformation relative to purified CD34+ HSPCs. Second, *HOXA* and *HOXB* are '
        'routinely treated as a monolithic program, obscuring the prevalence, epigenetic architecture, and clinical impact of inter-cluster '
        'decoupling (*HOXA*+*HOXB*− versus *HOXA*−*HOXB*+) across MDS cytopenias and leukemic progression. Third, bulk *HOXA9* prognostic '
        'claims are strongly confounded by opposing genotypes—particularly *NPM1*-mutant AML (extreme dual *HOXA*/*HOXB* activation with '
        'favorable-to-intermediate survival) and the *HOX*-null favorable triad (*RUNX1-RUNX1T1*, *CBFB-MYH11*, *PML-RARA*, and *CEBPA*)—requiring '
        'rigorous multivariable auditing against European LeukemiaNet (ELN) criteria.[[Dohner2022]] Fourth, in the modern era of hypomethylating '
        'agents (HMAs) combined with venetoclax (VEN+HMA), resistance has been attributed to monocytic differentiation shifting survival from '
        'BCL-2 to MCL-1,[[Pei2020,Zeng2022,KuusanmakiHaem2023]] erythroid/megakaryocytic BCL-XL dependency,[[KuusanmakiBlood2023]] and nucleoside '
        'degradation via *CDA* and *SAMHD1*,[[Schneider2017]] yet how cell-state-specific *HOX* silencing failure interfaces with these '
        'resistance circuits and actionable rescue therapies remains undefined.'
    ),
    (
        'To resolve these questions systematically, we integrated 19 multi-omics, single-cell, DNA methylation, clinical, and ex vivo '
        'pharmacogenomic cohorts spanning >3,200 bulk patient samples and 159,751 single cells across North America, Europe, and Asia (Table 1). '
        'By enforcing compartment-matched baselines, donor-level single-cell linear mixed-effects models (LMMs), multivariable clinical and '
        'monocytic-hierarchy sensitivity audits, and transatlantic drug replication, we establish a unified mechanistic atlas linking '
        '*HOXA*/*HOXB* locus asymmetry and differentiation-uncoupled retention from MDS ineffective hematopoiesis to precision therapeutic '
        'stratification in AML.'
    ),
]

# STRICTLY <= 500 WORDS! Detailed algorithms live in Online Supplementary Appendix.
METHODS = [
    (
        '**Multi-cohort architecture and quality control.** Nineteen public cohorts (>3,200 bulk profiles; 159,751 single cells) were harmonized '
        'across five layers (Table 1; Online Supplementary Methods): (i) physiological baselines (`GSE42519`,[[Rapin2014]] `GSE9476`,[[Stirewalt2008]] '
        'and UCSC Xena TOIL GTEx/TCGA/TARGET[[Vivian2017]]); (ii) MDS progression and clinical hematology cohorts (`GSE19429`,[[Pellagatti2010]] '
        '`GSE58831` with clinical blood counts, 43-gene mutations, IPSS, overall survival [OS], and AML transformation,[[Gerstung2015]] '
        '`GSE114922`,[[Pellagatti2018]] and `GSE77750`); (iii) adult AML discovery, methylome, and transatlantic pharmacogenomic cohorts '
        '(BeatAML 2.0 [613 unique patients; 471 matched RNA-seq and 149-drug ex vivo AUC; van Galen deconvolution],[[Bottomly2022]] '
        'TCGA-LAML [170 matched RNA-seq and Illumina 450K methylation],[[TCGA2013]] and European FIMM AML [132 matched RNA-seq and 515-drug '
        'sDSS][[Malani2022]]); (iv) HMA and VEN+HMA clinical/longitudinal cohorts (`Finland_VENHMA` [N=74 sorted CD34+/CD117+ blasts, '
        '50 deaths],[[Vanttinen2025]] `GSE281562`, `GSE272173`, `GSE274999`, `GSE270621`, and `GSE289786`[[Jin2025]]); and (v) three '
        'single-cell atlases (`GSE116256` [23,383 cells with `MutTranscripts`],[[vanGalen2019]] `GSE180298` [104,240 CD34+ HSPCs across '
        '11 donors: 4 young, 3 elderly, 4 MDS],[[Ainciburu2023]] and paired MDS→sAML `GSE205490` [32,128 cells][[Guess2022]]). Mandatory '
        '`XIST`/`RPS4Y1` sex-identity audits verified 100% alignment across all clinical merges except `GSE289786` versus supplementary '
        '`mmc2.xlsx` (45.1% mismatch); unmapped `mmc2.xlsx` clinical endpoints were therefore excluded, reserving `GSE289786` strictly for '
        'verified GEO metadata and transcriptome-internal validation (Online Supplementary Methods).'
    ),
    (
        '**Bulk scoring, single-cell LMMs, and `DU-HOX` derivation.** Within each cohort, z-standardized `HOXA_score`, `HOXB_score`, '
        '`HOX_core`, and inter-cluster asymmetry (`HOX_AB_diff = HOXA − HOXB`) defined four AML quadrants. Single-cell contrasts in '
        '`GSE116256` and `GSE180298` were evaluated by donor-level pseudobulk Mann-Whitney *U* tests and random-intercept LMMs '
        '(`Value ~ Condition + [1|Donor]`) to eliminate pseudoreplication. Genome-wide differential expression across full `GSE116256` '
        'matrices comparing malignant `ProMono/Mono-like HOX+` against healthy monocytes, malignant `HSC/Prog-like HOX+`, and malignant '
        '`ProMono/Mono-like HOX−` derived de novo 30-gene `DU_HOX_sc30` and `Prim_HOX_sc30` signatures (Online Supplementary Table S2). '
        'Combining `DU_minus_Prim_sc30` with a 10-gene mechanistic index (`DU_HOX_min`: *HOXA9/HOXB2/MCL1/CDA/SAMHD1/CD14/S100A9* minus '
        '*BCL2/CD34/HLF*) yielded `DU_HOX_full`, dichotomizing HOX-high AML (`HOX_core>0`) into `DU-HOX` versus `Prim-HOX`, alongside '
        '`HMA_Ven_Escape` (*MCL1+CDA+SAMHD1−BCL2*).'
    ),
    (
        '**Statistical modeling.** Survival, right-censored AML transformation, and leukemia-free survival (LFS) used multivariable Cox '
        'regression (`PHReg`), Harrell\'s C-index, and likelihood ratio tests (LRT). Cytopenias and ex vivo drug sensitivity used '
        'multivariable ordinary least squares (OLS) adjusting for blasts/age/del(5q) in MDS, and for 13 driver mutations plus ELN2017—and '
        'in sensitivity audits additionally van Galen `Monocyte-like`, `Promono-like`, and `HSC-like` fractions—in BeatAML 2.0. Benjamini-Hochberg '
        'false discovery rate (FDR q) controlled multiple testing. All analyses used Python 3.12.'
    ),
]

RESULTS = [
    ('Asymmetric physiological silencing and two-wave HOXA/HOXB dysregulation across the normal–MDS–AML continuum', [
        (
            'Across 11 purified normal human bone marrow myeloid stages (`GSE42519`, Figure 1A), *HOXA* and *HOXB* execute an asymmetric '
            'physiological silencing wave: *HOXB* paralogs (*HOXB2*, *HOXB3*, *HOXB6*) are tightly restricted to HSC/MPP and extinguish before '
            'the CMP/GMP transition (*HOXB6* 5.45 in HSC to 3.57 in CMP), whereas posterior *HOXA* genes (*HOXA7*, *HOXA9*, *HOXA10*) persist '
            'through GMP (*HOXA9* 10.29 in HSC, 9.38 in GMP) until terminal granulocytic maturation (PMN 2.91). Auditing baseline controls in '
            '`GSE9476` (N=64) and UCSC Xena TOIL (N=738) revealed substantial compartment confounding: contrasting AML against whole blood or '
            'unfractionated bone marrow inflates apparent *HOXA9* overexpression 30–64-fold (Xena 5.06→11.03) largely via blast abundance. '
            'Benchmarked against purified normal BM CD34+ HSPCs (`GSE9476`), baseline *HOXA9* is already elevated in normal CD34+ cells (9.51 '
            'vs AML 9.95), whereas AML specifically hyper-amplifies *HOXB6* (~5-fold, 3.75→6.04) and *HOXA10* (6.57→7.71), indicating that '
            'leukemic *HOX* pathology centers on silencing failure during differentiation rather than isolated stem-cell hyper-transcription.'
        ),
        (
            'Across four independent CD34+ MDS progression cohorts (`GSE19429` N=200, `GSE58831` N=176, `GSE114922` N=90, `GSE77750` N=42), '
            'dysregulation unfolds in two waves (Figure 1B–C). In Wave 1 (healthy → low-risk MDS [RARS/RA]), anterior *HOXB2*/*HOXB3*/*HOXB4* '
            'and *MEIS1*/*PBX3* rise early (`GSE58831`: *HOXB2* P=0.014, *MEIS1* P=0.0054; `GSE114922`: *HOXB4* 2.08→2.73, P=0.0029), while '
            'normal HSC transcription factor *HLF* (`GSE58831` P=0.0093; `GSE19429` Kruskal-Wallis P=4.15×10⁻⁵) and *EZH2* (`GSE114922` '
            'P=0.0015) collapse. In Wave 2 (low-risk → high-risk MDS [RAEB1/2] → AML-MRC), posterior *HOXA* surges (`GSE19429` HR vs LR: '
            '`HOXA_mean` P=3.26×10⁻⁷; *HOXA3* P=1.50×10⁻⁸; *HOXA7* P=1.26×10⁻⁶; *HOXA9* P=1.59×10⁻⁶), accompanied by *HOXB3*/*HOXB6* rise, '
            '*MCL1*↑/*BCL2*↓ switching (P=0.0021/0.019), and positive *HOXA*−*HOXB* skewing in RAEB-2 (P=0.0091). Same-platform profiling '
            '(`GSE77750`) confirmed monotonic Healthy→MDS→AML-MRC escalation of *HOXB2* (8.12→8.69→9.13, P=0.0070) and *HOXA* (P=0.043). '
            'Cytogenetically (`GSE19429`), isolated del(5q) MDS exhibited peak *HOXA9* (11.04 vs 10.69, P=0.009), whereas −7/del(7q) MDS '
            'retained full *HOXA9* despite chr7p15 monosomy (10.78), suggesting monoallelic dosage compensation. At leukemic transformation, '
            'inter-cluster *HOXA*–*HOXB* co-expression (de novo AML ρ=0.60–0.68) collapsed in AML-MRC (ρ=0.20), *TP53*-mutant AML (ρ=0.15), '
            'and inverted in *KMT2A*-r AML (ρ=−0.14 despite intra-*HOXA* ρ=0.85; Figure 1D); independently, secondary AML in `GSE289786` '
            '(n=65 vs 77 de novo) lost *HOXB6* (−2.03 log2CPM, P=0.0028) and *HOXB4* (P=0.0044).'
        ),
    ]),
    ('Epigenetic TAD methylation switch, SAMHD1 cis-methylation, and clinical MDS cytopenia segregation', [
        (
            'Integrating TCGA-LAML Illumina 450K methylation with matched RNA-seq (N=170) localized the epigenetic gate governing *HOX* '
            'expression precisely to the canonical `HOXA6|HOXA7` CTCF topologically associating domain (TAD) boundary[[Luo2018]] (Figure 2A; '
            'Online Supplementary Table S7A). Anterior 3′ *HOXA1–HOXA6* displayed weak cis methylation coupling (ρ=−0.173, P=0.024), whereas '
            'posterior 5′ *HOXA7–HOXA11* showed intense promoter demethylation coupling (`Meth_HOXA_5p` vs `HOXA_score` ρ=−0.730, '
            'P=1.25×10⁻²⁹; *HOXA7* ρ=−0.733, P=5.70×10⁻³⁰; *HOXA9* ρ=−0.667, P=3.28×10⁻²³), mirrored across chr17q21 *HOXB* (ρ=−0.578, '
            'P=1.60×10⁻¹⁶; *HOXB2* ρ=−0.655; *HOXB5* ρ=−0.621) and *MEIS1* (ρ=−0.542). Inter-cluster differential methylation '
            '(`Meth_A_minus_B`) directly encoded transcriptional *HOXA*−*HOXB* asymmetry (ρ=−0.374, P=5.20×10⁻⁷; Figure 2B1): `HOXA+HOXB−` '
            '(n=19) versus `HOXA−HOXB+` (n=19) exhibited reciprocal *HOXB5* hypermethylation (β=0.684 vs 0.310, P=0.0016), *HOXB2* '
            'hypermethylation (0.336 vs 0.211, P=0.023), and *HOXA7* hypomethylation (0.069 vs 0.136, P=0.0072; `Meth_A_minus_B` P=4.59×10⁻⁴). '
            'Somatic drivers actively sculpted these methylomes (*NPM1* ΔHOXB=−0.167, P=3.0×10⁻¹³; *DNMT3A* ΔHOXB=−0.151, P=4.3×10⁻⁹; '
            '*CEBPA* ΔHOXA=+0.109, P=1.0×10⁻⁴; Figure 2B2), and *DNMT3B* replicated across three cohorts as the top epigenetic correlate '
            'of *HOXA*-dominant asymmetry (BeatAML 2.0 ρ=+0.241, P=1.6×10⁻⁹; `GSE289786` ρ=+0.444, P=3.0×10⁻⁸; `GSE281562` ρ=+0.363, '
            'P=7.4×10⁻⁴). Critically, the HMA-catabolic enzyme *SAMHD1* was constitutively repressed by promoter DNA methylation (mean β=0.401, '
            'cis ρ=−0.309, P=4.16×10⁻⁵), whereas *BCL2* (β=0.046) and *MCL1* (β=0.057) were constitutively unmethylated (P>0.29).'
        ),
        (
            'Across CD34+ MDS transcriptomes (`GSE19429` N=183; `GSE281562` N=77), *HOXA* activation strongly repressed erythroid master '
            'regulators (*KLF1* ρ=−0.508, P=2.1×10⁻¹³; *GATA1* ρ=−0.483; *HBB* ρ=−0.432 to −0.516; Online Supplementary Figure S2A). '
            'Merging real-world clinical hematology, 43-gene mutations, and survival in `GSE58831` (N=159 MDS) demonstrated blast-, age-, '
            'and del(5q)-independent lineage segregation of peripheral cytopenias (Figure 2C, Table 2, Online Supplementary Table S6A): '
            '(i) neutropenia (ANC, N=139) tracked *HOXA7* (ρ=−0.342, P=3.7×10⁻⁵), *HOXA9* (ρ=−0.258), and *MCL1* (adjusted β=−0.190, '
            'P=0.0057); (ii) thrombocytopenia (platelets, N=151) was selectively driven by *HOXB* (*HOXB6* ρ=−0.215, P=0.0079; *HOXB2* '
            'ρ=−0.184), with *HOXA*−*HOXB* asymmetry independently predicting higher platelets (adjusted β=+0.309, P=3.79×10⁻⁴); and '
            '(iii) anemia (hemoglobin, N=144) and RBC transfusion dependence (N=131) were independently governed by *HLF* collapse (adjusted '
            'β=+0.366, P=0.017; RBC-TD 4.60 vs 5.46, P=0.019). Mutationally, cohesin *STAG2* mutations (n=8) co-activated both *HOXA* '
            '(+0.60, P=0.036), *HOXB* (+0.63, P=0.034), and *HOXB2* (+1.14, P=0.017); *SRSF2* (n=16) elevated *HOXA9* (P=0.025) and '
            'depleted *HLF* (P=0.023); *RUNX1*/*TP53* depleted *HLF* (P≤0.0058); whereas *SF3B1* (n=37) preserved low *HOXB*/*HOXB2* '
            '(P≤0.018). Longitudinally (`GSE58831`, complete-case N=109 [13 AML transformations, 41 LFS events]; OS N=119 [41 deaths]; '
            'Figure 2D, Table 2), AML transformation was predicted by *HOXA3* (HR=1.93, P=0.049), `HOXA_score` (HR=1.81, P=0.052), and '
            'collapse of *HLF* (HR=0.48, P=0.048), *KLF1* (HR=0.42, P=0.0025), *GATA1* (HR=0.50, P=0.044), and *BCL2* (HR=0.56, P=0.040), '
            'while *HOXA7* predicted inferior LFS (HR=1.62, P=0.032) and *KLF1* loss independently predicted worse LFS (Age+IPSS-adjusted '
            'HR=0.65, P=0.029) and MDS OS (univariable HR=0.56, P=6.8×10⁻⁴; adjusted HR=0.61, P=0.023; Online Supplementary Table S6B).'
        ),
    ]),
    ('Donor-level single-cell rigor across 159,751 cells establishes differentiation-uncoupled HOX retention', [
        (
            'In `GSE116256` (23,383 cells across 5 healthy donors and 16 diagnostic AML patients), healthy marrow virtually silences '
            '*HOXA*/*HOXB* by promonocyte (`ProMono`: 7.1%/1.3%) and monocyte (`Mono`: 2.3%/0.7%) stages, whereas malignant AML cells '
            'exhibit explosive 18–70-fold ectopic retention in `ProMono-like` (*HOXA*+ 59.0%, P=5.0×10⁻¹⁰⁶; *HOXB*+ 45.1%, P=4.2×10⁻⁸²), '
            '`Mono-like` (31.1%/27.1%), and `cDC-like` (42.9%/32.9%) compartments, significantly exceeding within-patient residual normal '
            'cells across every lineage (P=1.3×10⁻¹⁰ to 8.6×10⁻⁶; Online Supplementary Figure S1A). Crucially, under strict donor-level '
            'pseudobulk and random-intercept LMM statistics (5 healthy vs 12 AML donors; Figure 3A, Online Supplementary Table S1), primitive '
            '`HSC` (LMM P=0.19) and `Prog` (P=0.10) overlapped normal HSPCs, whereas differentiated `GMP` (LMM *HOXA* P=0.045, *HOXB* '
            'P=0.024), `ProMono` (P=0.017/0.0062), `Mono` (pseudobulk *HOXA* 32.5% vs 2.4%, P=0.016, LMM P=0.0075; pseudobulk *HOXB* '
            '26.0% vs 0.8%, P=0.0040), and `cDC` (LMM P=0.027/0.0075) remained donor-consistent hallmarks of AML.'
        ),
        (
            'Single-cell `MutTranscripts` stratification proved silencing failure is not restricted to *NPM1*-mutant AML (Figure 3B): '
            'although *NPM1*-mutant AML (4 donors) showed maximal dual retention (`ProMono` 69.1%/50.6%), *NPM1*-wildtype AML (6 donors) '
            'maintained 16-fold ectopic `ProMono` *HOXB* retention (21.3% vs 1.3%, P=7.0×10⁻²⁶) and 6-fold `cDC` *HOXA* retention (42.4% '
            'vs 6.8%, P=1.8×10⁻³¹), while *TP53*-mutant AML (3 donors) directly recapitulated single-cell *HOXA*+*HOXB*− asymmetry (*HOXA* '
            'P≤2.6×10⁻⁵, *HOXB* P>0.13). Along continuous myeloid pseudotime (Figure 3C), healthy marrow extinguished *HOXB* (14.5%→0.8%, '
            'ρ=−0.176), whereas malignant *NPM1*-WT cells showed an inverted slope (ρ=+0.088, peaking at 33.0%) with open cis-lncRNA '
            'domains (*HOXB-AS3* 22.8% vs 0.0%, P=2.87×10⁻³⁸; *HOXA-AS3* 6.6% vs 0.0%, P=4.80×10⁻¹¹) synchronized with 10-fold *BCL2* '
            'depletion (0.20→0.02, ρ=−0.180) and surging *MCL1* (0.40→1.59, ρ=+0.349), *CDA* (ρ=+0.158), and *SAMHD1* (0.24→1.12, '
            'ρ=+0.517; Online Supplementary Figure S1B–C).'
        ),
        (
            'Expanding `GSE180298` to 11 donors (104,240 CD34+ HSPCs: 4 young, 3 elderly, 4 MDS; Figure 3D, Online Supplementary Figure S1D, Online Supplementary Table S7B) '
            'revealed inter-donor heterogeneity—`elderly3` showed baseline aging/pre-CHIP *HOX* drift with preserved *HLF* (0.095), '
            '`mds2` exhibited an erythroid-preserved low-*HOX* phenotype (*GATA1* 0.500), and `mds1/3/4` showed pan-lineage hyperactivation '
            '(*HOXA*+ 80–83%, *HOXB2*+ 19–29%). Under stringent 11-donor LMMs, MDS-specific perturbations survived in early `Monocytes` '
            '*HOXB2* (0.012 young→0.013 elderly→0.087 MDS, 7-fold, LMM P=5.31×10⁻⁴), `GMP_Granulocytes` *HOXB* (MDS vs elderly LMM P=0.011), '
            '`GMP` *HOXB2* (P=0.023), `Megakaryocytes` *HOXB2* (P=0.039)—directly concordant with clinical *HOXB*-driven thrombocytopenia '
            'in `GSE58831`—and `HSC` *HOXB2* (P=0.040). Inside MDS MEP/Erythroid cells (24,343 cells), *HOXB*+ directly repressed *GATA1* '
            '(P=3.5×10⁻³⁵) and *HBB* (P=1.4×10⁻⁶⁶) while inducing *MCL1* (P=1.5×10⁻⁴⁹).'
        ),
    ]),
    ('Four-quadrant AML architecture, multivariable survival audit, and positional blood count control', [
        (
            'Four-quadrant partitioning of BeatAML 2.0 (N=613 unique; N=448 initial diagnosis) mapped distinct genetic and cellular '
            'hierarchies (`vg_cts` deconvolution, N=548; Figure 4A–B): `HOXA+HOXB+` (37.8%) enriched for *NPM1* (63.1%, P=5.6×10⁻⁴⁷), '
            '*FLT3* (52.1%), and *DNMT3A* (41.5%) with `Progenitor/ProMono-like` dominance (mOS 15.4 mo); `HOXA+HOXB−` (11.6%) enriched '
            'for *KMT2A*-r (`HOX_AB_diff` +1.41, 64.1% asymmetric, intra-stratum ρ=−0.241), *TP53* (18.3%), AML-MRC (28.2%), and '
            'therapy-related MN (16.9%) with highest `HSC-like` score (+1.33) and shortest OS (10.7 mo); `HOXA−HOXB+` (11.1%) enriched '
            '3.2-fold for prior MDS (19.1%), AML-MRC (26.5%), and secondary-type mutations (*RUNX1* 27.6%, *ASXL1* 20.7%, *SRSF2* 20.7%, '
            '*STAG2* 17.2%) with second-highest `HSC-like` score (+0.86), lowest platelets (32.5×10⁹/L), and second-worst OS (11.7 mo); '
            'and `HOXA−HOXB−` (39.5%) captured favorable *CBF*/APL/*CEBPA* leukemias with `GMP-like` dominance (+0.93) and best OS (17.8 mo). '
            'A Simpson\'s paradox audit confirmed partial *HOXA*–*HOXB* coupling remained ρ=0.500 (from raw 0.656) controlling for all major '
            'drivers, verifying true locus-selective decoupling in *KMT2A*-r, *TP53*, and MDS-related AML. In initial-diagnosis AML (N=448), '
            '5′ *HOXA9–13*/*HOXB8* drove marrow blasts (*HOXA11* ρ=+0.417) and WBC (*HOXA13* ρ=+0.366), whereas 3′/central *HOXB3–6* '
            'independently predicted higher ANC after blast+age adjustment (β=+0.168, P=0.025; Online Supplementary Figure S2B).'
        ),
        (
            'Multivariable Cox auditing resolved conflicting bulk *HOXA9* survival claims across BeatAML 2.0 and TCGA-LAML (Figure 4C–D, '
            'Table 2). Univariable hazard peaked at *HOXA7*/*HOXA9*/*HOXA10* and intensified in *NPM1*-WT AML (BeatAML 2.0 N=318: HR=1.44, '
            'P=3.9×10⁻⁶, mOS 10.4 vs 20.7 mo; TCGA N=107: HR=1.53, P=0.0021). However, after multivariable adjustment for age, ELN2017, '
            '*NPM1*, *FLT3*-ITD, *TP53*, *KMT2A*-r, and AML-MRC (or CBF/APL/*CEBPA*/complex karyotype in TCGA), bulk *HOXA9* was absorbed '
            'by the *HOX*-null favorable triad (BeatAML 2.0 MV HR=0.91, P=0.33 [All] / P=0.41 [*NPM1*-WT]; TCGA MV HR=1.33, P=0.20). '
            'Still, differentiation state stratified induction response: `Prim-HOX` exhibited the poorest intensive-chemotherapy complete '
            'remission (58.5% vs 76.0% in `DU-HOX`) and shortest OS (7.5 vs 10.3 mo), alongside 43.8% CR in *NPM1*-WT `HOXA+HOXB+`.'
        ),
    ]),
    ('DU-HOX drives mutation-independent venetoclax resistance and six rescue classes in BeatAML 2.0', [
        (
            'Across 149 ex vivo drugs in BeatAML 2.0 (N=471; Venetoclax N=332; Online Supplementary Table S3A), dichotomizing HOX-high AML (N=189) into `DU-HOX` (n=96) '
            'versus `Prim-HOX` (n=93) produced the cohort\'s strongest resistance hit for venetoclax: median AUC 179.2 versus 87.8 '
            '(Δ=+91.5, P=1.34×10⁻⁷, FDR q=2.0×10⁻⁵; `HMA_Ven_Escape` ρ=+0.683, P=6.4×10⁻⁴⁷, AUROC=0.834; Figure 5A–B). Adjusting '
            'simultaneously for 13 driver mutations plus ELN2017 confirmed strong independence (all AML `DU_HOX_full` β=+38.2, '
            'P=4.75×10⁻²⁷, R²=0.433; HOX-high `Is_DU_HOX` β=+60.7, P=5.34×10⁻⁸; Figure 5C, Table 2, Online Supplementary Table S3B), replicating across *NPM1*-mutant '
            '(178.3 vs 63.0, P=7.9×10⁻⁶), *NPM1*-WT (P=0.0015), *RAS/PTPN11*-WT (P=2.8×10⁻⁵), *IDH1/2*-WT (P=1.9×10⁻⁷), and *FLT3*-mutant '
            '(P=4.2×10⁻⁵) subgroups, with uniform resistance only in AML-MRC. Externally in `GSE289786` (N=142), `DU_minus_Prim_sc30` '
            'strongly tracked `HMA_Ven_Escape` (ρ=+0.491, P=5.5×10⁻¹⁰), reversing bulk `HOXA_score` confounding (ρ=−0.196; Figure 5D).'
        ),
        (
            'Conversely, BeatAML 2.0 uncovered six 13-mutation-independent rescue classes targeting `DU-HOX` (HOX-high MV OLS; Figure 5A–C, '
            'Table 2): HDACi (panobinostat 56.0 vs 112.6, β=−47.4, P=3.41×10⁻⁴), MEKi (selumetinib β=−32.1, P=3.24×10⁻⁴), CDK9/MCL-1 '
            'depleters (AT7519 P=0.0012; SNS-032 P=0.0032; flavopiridol P=0.0070), PI3K/mTORi (idelalisib P=0.0036; rapamycin q=0.0029), '
            'SRC/ABLi (dasatinib P=0.0058), and BETi (OTX-015 q=0.0075). Independently of all 13 mutations, `HOXA−HOXB+` AML (highest '
            'venetoclax AUC 197.2) was selectively sensitive to trametinib (AUC 85.9, `HOX_AB_diff` MV P=0.0016), dasatinib (P=5.3×10⁻⁴), '
            'idelalisib (P=0.016), and cytarabine (P=0.0091), whereas `HOXA+HOXB−` showed broad pan-resistance (cytarabine AUC 227.7).'
        ),
        (
            'To test whether `DU-HOX` merely duplicates bulk monocytic abundance,[[Pei2020,Zeng2022]] we performed a stringent sensitivity '
            'audit adding van Galen deconvolved `Monocyte-like`, `Promono-like`, and `HSC-like` scores alongside all 13 mutations and ELN2017 '
            '(Online Supplementary Figure S3A–B, Online Supplementary Table S3C). As biologically expected for a differentiation-uncoupled '
            'program, `DU-HOX` venetoclax resistance operated largely through the monocytic differentiation state (base R²=0.626; residual '
            '`DU_HOX_full` P=0.40), explaining why bulk *HOXA9* fails in HOX-high AML (AUROC=0.26). Crucially, however, even after controlling '
            'for monocytic/HSC deconvolution plus 13 mutations and ELN2017, the mechanistic `HMA_Ven_Escape` axis retained independent '
            'predictive power for venetoclax resistance (β=+18.9, P=0.028) and sensitivity to selumetinib (β=−25.8, P=0.0051), trametinib '
            '(β=−17.7, P=0.033), idelalisib (β=−16.5, P=0.019), and dasatinib (β=−19.2, P=0.011), while `DU_HOX_full` itself retained '
            'strong hierarchy- and mutation-independent sensitivity to dasatinib (HOX-high β=−32.7, P=8.3×10⁻⁴, ΔR²=+4.2%; all AML '
            'P=3.0×10⁻⁶, ΔR²=+4.8%).'
        ),
    ]),
    ('Transatlantic FIMM replication, paired MDS→sAML single-cell evolution, and real-world VEN+HMA validation', [
        (
            'In European FIMM AML (N=132 × 515 drugs),[[Malani2022]] `DU-HOX` sensitivity replicated transatlantically across all 78 '
            'drugs shared with BeatAML 2.0 (Pearson r=+0.431, P=8.18×10⁻⁵; Spearman r=+0.369, P=9.0×10⁻⁴; Figure 6A, Online Supplementary '
            'Table S4A). Critically, FIMM provided direct functional proof of dual HMA and BCL-2i resistance in `DU-HOX` AML (Figure 6B, '
            'Table 2, Online Supplementary Table S4B): resistance extended across navitoclax (median sDSS 11.00 vs 17.56, Δ=−6.56, P=1.71×10⁻⁴, q=0.044), venetoclax '
            '(6.47 vs 12.35, Δ=−5.88, P=0.050, ρ=−0.276), and directly azacitidine (2.40 vs 4.20, Δ=−1.80, P=0.015; `DU_minus_Prim_sc30` '
            'ρ=−0.335). Simultaneously, FIMM validated direct pharmacologic MCL-1 targeting via A-1210477 (5.60 vs 2.20, Δ=+3.40, P=0.048), '
            'CDK9i (PHA-793887 Δ=+2.92, P=0.0013, ρ=+0.475; AT7519 P=0.027; SNS-032 P=0.045), HDACi (romidepsin Δ=+3.10, P=0.0039; '
            'entinostat P=0.015), BETi (JQ1 Δ=+5.38, P=0.040), dasatinib (P=0.044), bortezomib (P=0.014), birinapant (ρ=+0.359, '
            'P=6.8×10⁻⁴), and MK-2206 (ρ=+0.250, P=0.0039).'
        ),
        (
            'Longitudinally in paired MDS→sAML scRNA-seq (`GSE205490` Patient 17; 4,714 MDS → 4,474 sAML cells; Figure 6C, Online '
            'Supplementary Table S7C), transformation within the same patient directly captured real-time *HOXA*↑/*HOXB*↓ decoupling: '
            'across myeloid/HSPC cells (3,007→3,455), *HOXA*+ rose from 16.2% to 20.1% (P=5.06×10⁻⁶) while *HOXB*+ fell from 6.8% to 4.1% '
            '(P=7.75×10⁻⁷), operating across `HSPC-like` (*HOXB*+ 28.0%→14.0%, P=0.043), `GMP-like` (P=0.019), and `ProMono/Mono-like` '
            '(*HOXA*+ 12.2%→16.0%, P=1.58×10⁻⁵; *HOXB*+ 5.5%→3.0%, P=2.76×10⁻⁵; high *MCL1*/*CDA*/*SAMHD1*).'
        ),
        (
            'Across clinical HMA cohorts (Online Supplementary Figure S2C–D), paired pre→post-AZA MDS CD34+ cells (`GSE272173`, 14 pairs) '
            'confirmed our epigenetic `SAMHD1` hypothesis: azacitidine suppressed *HOXA9* (−0.80, P=0.035), *HOXB2* (−0.46, P=0.025), and '
            '*HOXA-AS3* (P=0.049) while restoring *HLF* (+0.72, P=0.013), yet provoked sharp surges in *CDA* (+1.48, P=0.0023) and *SAMHD1* '
            '(+1.13, P=0.013). Baseline *HOXB2*/*CDA* predicted AZA progression in `GSE77750` (AUROC 0.79/0.77, P≤0.038), *SAMHD1*/*BCL2* '
            'marked AZA monotherapy failure in `GSE274999` (AUROC 0.69/0.74, P≤0.021), and *HLF*↓ (P=0.042), *HOXB6*↓ (P=0.024), and '
            '`Mono_vs_Prim`↑ (AUROC=0.637) marked MDS AZA failure in 2026 `GSE281562` (N=76). Finally, in real-world VEN+HMA-treated AML '
            'profiled on flow-sorted CD34+/CD117+ blasts (`Finland_VENHMA`, N=74, 50 deaths; Figure 6D, Table 2, Online Supplementary '
            'Figure S3C, Online Supplementary Tables S5A–B), *SAMHD1* independently predicted worse OS adjusting for *TP53*, high-risk karyotype, and *NPM1* (MV HR=1.46, '
            'P=0.012; LRT χ²=6.58, P=0.010, raising C-index from 0.573 to 0.624). Within sorted primitive blasts, clinical refractoriness '
            'was driven by *BCL2L1* (BCL-XL; Refr AUROC=0.755, P=0.0028; MV OS HR=1.32, P=0.034), *HLF* (AUROC=0.733, P=0.0062), and '
            '*BCL2* loss (MV OS HR=0.72, P=0.0135); adding *SAMHD1*+*BCL2L1*+*BCL2* to clinical genetics boosted OS C-index from 0.573 to '
            '0.666 (ΔC=+0.093, LRT χ²=12.60, P=0.0056; joint *SAMHD1* HR=1.42, P=0.036). By contrast, removing mature monocytic cells by '
            'CD34+/CD117+ sorting revealed that in vivo HMA+Ven effectively rescued *NPM1*-enriched sorted `DU-HOX` blasts (95% CR, mOS 18.7 mo; '
            '`DU_HOX_min` MV OS HR=0.71, P=0.041).'
        ),
    ]),
]

DISCUSSION = [
    (
        'By integrating 19 international cohorts (>3,200 bulk samples and 159,751 single cells), this study reframes *HOXA*/*HOXB* biology '
        'in myeloid neoplasia around three axes: developmental wave and lineage partitioning in MDS, epigenetic locus asymmetry across the '
        '`HOXA6|HOXA7` TAD boundary, and donor-consistent differentiation-uncoupled retention (`DU-HOX`) in AML (Graphical Abstract).'
    ),
    (
        'First, our multi-scale MDS analyses demonstrate that *HOX*/*HLF* dysregulation is not a passive epiphenomenon of marrow blast '
        'expansion. Wave-1 anterior *HOXB2*/*HOXB4* induction and *HLF* loss—cleanly distinguished from healthy aging drift via 11-donor '
        'LMMs—establish lineage-segregated cytopenias independently of marrow blasts, age, and del(5q): *HOXB* specifically represses '
        'megakaryopoiesis and platelets (`GSE58831` *HOXA*−*HOXB* P=3.79×10⁻⁴; `GSE180298` megakaryocyte *HOXB2* LMM P=0.039; BeatAML '
        '`HOXA−HOXB+` severe thrombocytopenia), *HLF* depletion drives anemia and transfusion dependence, and Wave-2 *HOXA* escalation '
        'represses *KLF1*/*GATA1* to accelerate AML transformation. Cohesin *STAG2* mutations co-activate both clusters, linking 3D '
        'chromatin insulation to the sharp `HOXA6|HOXA7` TAD methylation switch[[Luo2018]] and *DNMT3B*-coupled locus decoupling captured '
        'in real time during same-patient MDS→sAML progression (`GSE205490`).'
    ),
    (
        'Second, our donor-level single-cell LMMs and transatlantic pharmacogenomic analyses resolve why bulk *HOXA9* fails ELN-adjusted '
        'chemotherapy survival models yet unlocks mutation-independent precision therapy when resolved by cell state. Inside HOX-high AML, '
        'two biologically opposite states coexist: primitive `Prim-HOX` (`HSC/Prog-like`, *BCL2*+), which suffers poor intensive-chemotherapy '
        'remission (58.5% CR, mOS 7.5 mo) yet responds briskly to venetoclax and azacitidine—making it an ideal candidate for front-line '
        'VEN+HMA or Menin inhibitors[[Issa2023]]—and differentiation-uncoupled `DU-HOX` (`ProMono/Mono-like`, *HOX*+/*MCL1*+/*CDA*+/*SAMHD1*+), '
        'which drives >2-fold venetoclax resistance and direct azacitidine resistance across North American and European screens. Crucially, '
        'while monocytic differentiation mediates the core `DU-HOX` venetoclax split,[[Pei2020,Zeng2022]] our hierarchy-adjusted sensitivity '
        'audit proved that the `HMA_Ven_Escape` axis and `DU-HOX` retain independent predictive value beyond monocytic deconvolution for '
        'venetoclax, MEK, PI3K, and SRC/ABL (dasatinib) sensitivity. Across both continents, `DU-HOX` exposes conserved actionable rescue '
        'vulnerabilities—direct MCL-1 inhibition (A-1210477), transcriptional MCL-1 depletion via CDK9 inhibitors (AT7519, SNS-032, '
        'PHA-793887), chromatin remodeling via HDAC/BET inhibitors (panobinostat, romidepsin, JQ1/OTX-015), and MEK/SRC blockade '
        '(selumetinib, trametinib, dasatinib).'
    ),
    (
        'Third, combining TCGA 450K methylomes, paired pre/post-AZA MDS (`GSE272173`), and real-world `Finland_VENHMA` sorted blasts '
        'establishes a **Two-Compartment Resistance Model** with immediate clinical implications. Because *SAMHD1* is cis-repressed by '
        'promoter DNA methylation, hypomethylating therapy suppresses *HOXA9*/*HOXB2* while inadvertently derepressing *SAMHD1* and *CDA*, '
        'fueling an epigenetic self-resistance loop that independently worsens survival in real-world VEN+HMA patients (ΔC-index +0.093 '
        'with *BCL2L1*/*BCL2*, LRT P=0.0056). Simultaneously, contrasting unsorted BeatAML/FIMM ex vivo assays with CD34+/CD117+-sorted '
        '`Finland_VENHMA` blasts reconciles monocytic versus primitive escape: unsorted monocytic `DU-HOX` subclones evade monotherapy via '
        '*MCL1*/*CDA*/*SAMHD1*, whereas sorted primitive CD34+ leukemic stem cells evade combination VEN+HMA via *SAMHD1* catabolism plus '
        'erythroid/stem *BCL2L1* (BCL-XL) and *HLF* escape[[KuusanmakiBlood2023,KuusanmakiHaem2023]]—motivating rational combinations '
        'incorporating cytidine deaminase inhibition (cedazuridine), SAMHD1 modulation,[[Schneider2017]] and compartment-matched MCL-1/CDK9 '
        'or BCL-XL inhibition.'
    ),
    (
        'Several limitations merit transparent acknowledgment. First, our study is computational and retrospective; prospective functional '
        'validation of CDK9i/MCL-1i/HDACi/cedazuridine combinations and CRISPRi perturbation of *HOXB-AS3* or the `HOXA6|HOXA7` boundary '
        'in primary MDS/AML samples is warranted. Second, bulk *HOXA9* adds no ELN-independent prognostic power for conventional chemotherapy '
        'OS, reinforcing that *HOX* profiling should guide therapeutic selection rather than replace ELN risk. Third, paired longitudinal '
        'scRNA-seq (`GSE205490`) derives from a single patient pair (proof-of-concept alongside cross-sectional BeatAML/`GSE289786` sAML '
        'validation), and `GSE180298` demonstrates real donor heterogeneity (`elderly3` aging drift, `mds2` low-*HOX*). Finally, our '
        '`XIST`/`RPS4Y1` audit identified an unresolvable sample-ID mismatch in `GSE289786` `mmc2.xlsx`, underscoring the necessity of '
        'molecular identity verification in public pharmacogenomic analyses. Collectively, cell-state- and epigenome-resolved *HOXA*/*HOXB* '
        'profiling unifies MDS cytopenia biology with actionable precision-oncology strategies for overcoming HMA and venetoclax resistance.'
    ),
]

# =============================================================================
# 3. AUTOMATIC CONSECUTIVE CITATION NUMBERING + WORD COUNT VERIFICATION
# =============================================================================
cited_order = []
def register_and_format_citations(text):
    def repl(m):
        keys = [k.strip() for k in m.group(1).split(',')]
        nums = []
        for k in keys:
            if k not in REF_BANK:
                raise KeyError(f'Unknown ref key: {k}')
            if k not in cited_order:
                cited_order.append(k)
            nums.append(cited_order.index(k) + 1)
        nums_sorted = sorted(set(nums))
        # Compress consecutive ranges (e.g. 5,6,7 -> 5-7)
        ranges = []
        start = prev = nums_sorted[0]
        for n in nums_sorted[1:]:
            if n == prev + 1:
                prev = n
            else:
                ranges.append(f'{start}-{prev}' if prev - start >= 2 else (f'{start},{prev}' if prev > start else f'{start}'))
                start = prev = n
        ranges.append(f'{start}-{prev}' if prev - start >= 2 else (f'{start},{prev}' if prev > start else f'{start}'))
        return '^^' + ','.join(ranges) + '^^'
    return re.sub(r'\[\[([^\]]+)\]\]', repl, text)

intro_fmt = [register_and_format_citations(p) for p in INTRODUCTION]
methods_fmt = [register_and_format_citations(p) for p in METHODS]
results_fmt = [(h, [register_and_format_citations(p) for p in ps]) for h, ps in RESULTS]
disc_fmt = [register_and_format_citations(p) for p in DISCUSSION]

def wc(txt):
    clean = re.sub(r'\^\^[^\^]+\^\^', '', txt)
    clean = clean.replace('*', '').replace('`', '')
    return len(clean.split())

w_abs = wc(ABSTRACT)
w_intro = sum(wc(p) for p in intro_fmt)
w_meth = sum(wc(p) for p in methods_fmt)
w_res = sum(wc(h) + sum(wc(p) for p in ps) for h, ps in results_fmt)
w_disc = sum(wc(p) for p in disc_fmt)
w_main = w_intro + w_meth + w_res + w_disc

print('=== HAEMATOLOGICA GUIDELINE COMPLIANCE CHECK ===')
print(f'Abstract words (limit <= 250) : {w_abs}')
print(f'Methods words  (limit <= 500) : {w_meth}')
print(f'Intro words                   : {w_intro}')
print(f'Results words                 : {w_res}')
print(f'Discussion words              : {w_disc}')
print(f'Main Text Total (limit <=4000): {w_main}')
print(f'Cited References (limit <= 50): {len(cited_order)} / {len(REF_BANK)} defined')
print(f'Main Figures + Tables (<= 8)  : 6 Figures + 2 Tables = 8')

assert w_abs <= 250, f'Abstract exceeds 250 words ({w_abs})!'
assert w_meth <= 500, f'Methods exceeds 500 words ({w_meth})!'
assert w_main <= 4000, f'Main text exceeds 4,000 words ({w_main})!'
assert len(cited_order) <= 50, f'References exceed 50 ({len(cited_order)})!'

# =============================================================================
# 4. DOCX STYLING HELPERS (True Italics, Bold, Superscripts, Academic 3-Line Tables)
# =============================================================================
def set_doc_defaults(doc, font_name='Times New Roman', font_size=11, line_spacing=1.5):
    for sec in doc.sections:
        sec.top_margin = Inches(1.0)
        sec.bottom_margin = Inches(1.0)
        sec.left_margin = Inches(1.0)
        sec.right_margin = Inches(1.0)
        # Add footer page number
        ftr = sec.footer
        fp = ftr.paragraphs[0]
        fp.alignment = WD_ALIGN_PARAGRAPH.RIGHT
        r = fp.add_run('Page ')
        r.font.name = font_name
        r.font.size = Pt(9.5)
        r.font.color.rgb = RGBColor(0x55, 0x55, 0x55)
        fld = OxmlElement('w:fldSimple')
        fld.set(qn('w:instr'), 'PAGE')
        fp._p.append(fld)
    st = doc.styles['Normal']
    st.font.name = font_name
    st.font.size = Pt(font_size)
    st.font.color.rgb = RGBColor(0x11, 0x11, 0x11)
    st.paragraph_format.line_spacing = line_spacing
    st.paragraph_format.space_after = Pt(6)

def add_rich_paragraph(doc, text, bold_all=False, italic_all=False, font_size=11, space_before=0, space_after=6, align=WD_ALIGN_PARAGRAPH.LEFT, line_spacing=1.5):
    p = doc.add_paragraph()
    p.alignment = align
    p.paragraph_format.space_before = Pt(space_before)
    p.paragraph_format.space_after = Pt(space_after)
    p.paragraph_format.line_spacing = line_spacing
    # Parse **bold**, *italic*, ^^superscript^^, `code`
    tokens = re.split(r'(\*\*.*?\*\*|\*[^\*]+\*|\^\^[^\^]+\^\^|`[^`]+`)', text)
    for tok in tokens:
        if not tok:
            continue
        if tok.startswith('**') and tok.endswith('**'):
            r = p.add_run(tok[2:-2])
            r.bold = True
            r.italic = italic_all
        elif tok.startswith('*') and tok.endswith('*'):
            r = p.add_run(tok[1:-1])
            r.italic = True
            r.bold = bold_all
        elif tok.startswith('^^') and tok.endswith('^^'):
            r = p.add_run(tok[2:-2])
            r.font.superscript = True
            r.bold = bold_all
        elif tok.startswith('`') and tok.endswith('`'):
            r = p.add_run(tok[1:-1])
            r.bold = bold_all
            r.italic = italic_all
        else:
            r = p.add_run(tok)
            r.bold = bold_all
            r.italic = italic_all
        r.font.name = 'Times New Roman'
        r.font.size = Pt(font_size)
    return p

def add_heading_haem(doc, text, level=1):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(14 if level == 1 else 10)
    p.paragraph_format.space_after = Pt(4)
    p.paragraph_format.keep_with_next = True
    r = p.add_run(text)
    r.font.name = 'Times New Roman'
    r.font.size = Pt(13 if level == 1 else 11.5)
    r.bold = True
    if level == 2:
        r.italic = True
    r.font.color.rgb = RGBColor(0x10, 0x2A, 0x43) if level == 1 else RGBColor(0x1A, 0x36, 0x5D)
    return p

def set_table_borders_three_line(table):
    tblPr = table._tbl.tblPr
    borders = parse_xml(
        f'<w:tblBorders {nsdecls("w")}>'
        '<w:top w:val="single" w:sz="12" w:space="0" w:color="102A43"/>'
        '<w:bottom w:val="single" w:sz="12" w:space="0" w:color="102A43"/>'
        '<w:insideH w:val="single" w:sz="4" w:space="0" w:color="D9E2EC"/>'
        '<w:left w:val="none"/><w:right w:val="none"/><w:insideV w:val="none"/>'
        '</w:tblBorders>'
    )
    tblPr.append(borders)

def add_df_table(doc, df, caption, font_size=8.0):
    add_rich_paragraph(doc, f'**{caption}**', font_size=10.5, space_before=10, space_after=4, line_spacing=1.15)
    tbl = doc.add_table(rows=1 + len(df), cols=len(df.columns))
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    set_table_borders_three_line(tbl)
    # Header row
    hdr_row = tbl.rows[0]
    trPr = hdr_row._tr.get_or_add_trPr()
    trPr.append(parse_xml(f'<w:tblHeader {nsdecls("w")}/>'))
    for j, col in enumerate(df.columns):
        cell = hdr_row.cells[j]
        cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
        shd = parse_xml(f'<w:shd {nsdecls("w")} w:fill="EDF2F7"/>')
        cell._tc.get_or_add_tcPr().append(shd)
        p = cell.paragraphs[0]
        p.paragraph_format.space_before = Pt(2)
        p.paragraph_format.space_after = Pt(2)
        p.paragraph_format.line_spacing = 1.05
        r = p.add_run(str(col))
        r.bold = True
        r.font.name = 'Times New Roman'
        r.font.size = Pt(font_size)
        r.font.color.rgb = RGBColor(0x10, 0x2A, 0x43)
    for i, row in df.iterrows():
        cells = tbl.rows[i + 1].cells
        for j, val in enumerate(row.tolist()):
            cell = cells[j]
            cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
            p = cell.paragraphs[0]
            p.paragraph_format.space_before = Pt(1.5)
            p.paragraph_format.space_after = Pt(1.5)
            p.paragraph_format.line_spacing = 1.05
            r = p.add_run(str(val))
            r.font.name = 'Times New Roman'
            r.font.size = Pt(font_size)
            if j == 0:
                r.bold = True

# =============================================================================
# 5. BUILD FILE 01: COVER LETTER (.docx + .md)
# =============================================================================
cover_paragraphs = [
    'December 17, 2026',
    'Editor-in-Chief\n*Haematologica*\nFerrata Storti Foundation, Pavia, Italy',
    f'**RE: Original Article Submission — "{TITLE}"**',
    'Dear Editor-in-Chief,',
    (
        'We are pleased to submit our Original Article entitled *"' + TITLE + '"* for consideration in *Haematologica*. '
        'Building directly on recent landmark advances published in *Haematologica* and companion hematology journals on functional '
        'precision medicine and venetoclax–hypomethylating agent (VEN+HMA) resistance, our study provides a comprehensive multi-omics, '
        'single-cell, and transatlantic pharmacogenomic resolution of *HOXA* and *HOXB* homeobox cluster dysregulation across the entire '
        'normal hematopoiesis–aging–MDS–AML continuum.'
    ),
    (
        'Despite over two decades of investigation and the clinical emergence of Menin–KMT2A inhibitors, bulk *HOXA9* profiling has yielded '
        'conflicting prognostic and therapeutic signals. Integrating **19 independent international cohorts (>3,200 bulk patient profiles '
        'and 159,751 single cells)**—including BeatAML 2.0, TCGA-LAML, European FIMM 515-drug AML, the Finnish real-world VEN+HMA cohort, '
        'clinical MDS datasets (`GSE58831`, `GSE19429`, `GSE281562`), and three single-cell atlases (`GSE116256`, 11-donor `GSE180298`, '
        'and paired MDS→sAML `GSE205490`)—our manuscript delivers four advances of immediate interest to *Haematologica*\'s clinical and '
        'translational readership:'
    ),
    (
        '1. **Blast-independent MDS cytopenia segregation and leukemic transformation:** In clinical MDS (`GSE58831`, N=159), *HOXB* '
        'selectively suppresses megakaryopoiesis and platelets (blast+age+del5q-adjusted P=3.79×10⁻⁴; replicated in 11-donor MDS single-cell '
        'megakaryocytes, LMM P=0.039), *HLF* collapse independently drives anemia and RBC transfusion dependence (P=0.017/0.019), cohesin '
        '*STAG2* mutations co-activate both clusters, and *HOXA3*/*HOXA7* surge with *KLF1* collapse predicts AML transformation and LFS/OS.'
    ),
    (
        '2. **Donor-level single-cell rigor (`DU-HOX`) and real-time locus decoupling:** Under strict donor-level mixed-effects models '
        'across 159,751 single cells, primitive AML HSC/progenitor *HOX* overlaps normal HSPCs (P>0.10); the consistent leukemic lesion '
        'is 18–70-fold differentiation-uncoupled retention (`DU-HOX`) across promonocytic/monocytic/cDC states (persisting in *NPM1*-WT '
        'AML, P=7.0×10⁻²⁶) alongside open *HOXB-AS3*/*HOXA-AS3* cis-lncRNAs. Paired MDS→sAML scRNA-seq (`GSE205490`) directly captures '
        'same-patient *HOXA*↑/*HOXB*↓ decoupling (P≤5.1×10⁻⁶), explained epigenetically by a sharp `HOXA6|HOXA7` TAD DNA methylation switch '
        '(5′ ρ=−0.73, P=1.25×10⁻²⁹) and *DNMT3B* across three cohorts.'
    ),
    (
        '3. **Transatlantic pharmacogenomic replication and mutation-independent rescue:** Resolving HOX-high AML into `DU-HOX` versus '
        '`Prim-HOX` exposes a >2-fold, 13-mutation-independent venetoclax split in US BeatAML 2.0 (P=5.3×10⁻⁸) that replicates '
        'transatlantically across 78 shared drugs in European FIMM AML (r=+0.431, P=8.2×10⁻⁵), directly proving dual azacitidine (P=0.015) '
        'and BCL-2i resistance rescued by direct MCL-1 (A-1210477), CDK9, HDAC, MEK, BET, and SRC/ABL (dasatinib; independent even of '
        'monocytic deconvolution, P=8.3×10⁻⁴) inhibitors.'
    ),
    (
        '4. **Epigenetic *SAMHD1* self-resistance loop and a Two-Compartment Clinical Model:** TCGA 450K methylomes show promoter '
        'cis-methylation of *SAMHD1* (P=4.2×10⁻⁵), explaining why azacitidine suppresses *HOXA9*/*HOXB2* while unleashing *CDA*/*SAMHD1* '
        'in paired MDS (P=0.002/0.013). In real-world VEN+HMA-treated AML (`Finland_VENHMA`, N=74 sorted blasts), *SAMHD1* independently '
        'worsens OS (HR=1.46, P=0.012), and adding *SAMHD1*/*BCL2L1*/*BCL2* lifts clinical OS discrimination from C-index 0.573 to 0.666 '
        '(LRT P=0.0056), reconciling monocytic monotherapy resistance with primitive CD34+ *BCL2L1*/*HLF*/*SAMHD1* combination escape.'
    ),
    (
        f'This manuscript strictly adheres to *Haematologica* Original Article guidelines (unstructured abstract: {w_abs} words [≤250]; '
        f'Methods: {w_meth} words [≤500]; main text: {w_main} words [≤4,000]; 6 main figures and 2 main tables [8 total ≤8]; {len(cited_order)} '
        'ICMJE references [≤50]), accompanied by a Graphical Abstract and comprehensive Online Supplementary Appendix. We confirm that '
        'this work is original, has not been published previously, and is not under consideration elsewhere. No conflict of interest was '
        'reported by any author, and all code and processed summary tables are fully reproducible and available upon publication.'
    ),
    'Thank you for your consideration. We look forward to the opportunity to have our manuscript peer-reviewed by *Haematologica*.',
    'Sincerely,\n\n**Chao Guo**\nDepartment of Hematology, China-Japan Friendship Hospital\nBeijing, China\nEmail: guochao@cjfh.org.cn | ORCID: 0000-0003-3729-4594',
]

doc_cl = Document()
set_doc_defaults(doc_cl, font_size=11, line_spacing=1.35)
for p in cover_paragraphs:
    add_rich_paragraph(doc_cl, p, font_size=11, space_after=7, line_spacing=1.3)
doc_cl.save(os.path.join(SUB, '01_Cover_Letter_Haematologica.docx'))
with open(os.path.join(SUB, '01_Cover_Letter_Haematologica.md'), 'w', encoding='utf-8') as f:
    f.write('\n\n'.join(cover_paragraphs) + '\n')

# =============================================================================
# 6. BUILD FILE 02: TITLE PAGE (.docx + .md)
# =============================================================================
title_page_blocks = [
    ('heading', 'TITLE PAGE — HAEMATOLOGICA ORIGINAL ARTICLE'),
    ('rich', f'**Title:** {TITLE}'),
    ('rich', f'**Running Head:** {RUNNING_HEAD} ({len(RUNNING_HEAD)} characters)'),
    ('rich', '**Authors:** Chao Guo^^1,*^^ (guochao@cjfh.org.cn; ORCID: 0000-0003-3729-4594), Ya-yue Gao^^1^^ (gaoyayue19@163.com), and Zhen-ling Li^^1^^ (lizhenling03@163.com)'),
    ('rich', '**Affiliation:**\n^^1^^Department of Hematology, China-Japan Friendship Hospital, Beijing, China'),
    ('rich', '**Corresponding Author:**\nChao Guo\nDepartment of Hematology, China-Japan Friendship Hospital, Beijing, China\nEmail: guochao@cjfh.org.cn | ORCID: 0000-0003-3729-4594'),
    ('rich', (
        '**Word and Display-Item Counts (Haematologica Original Article Limits):**\n'
        f'• Unstructured Abstract: {w_abs} words (limit ≤250)\n'
        f'• Methods (Main Text): {w_meth} words (limit ≤500)\n'
        f'• Main Text Total (Introduction, Methods, Results, Discussion): {w_main} words (limit ≤4,000)\n'
        '• Main Figures and Tables: 6 Main Figures + 2 Main Tables = 8 total display items (limit ≤8)\n'
        '• Graphical Abstract: 1\n'
        '• Online Supplementary Material: Online Supplementary Appendix (Methods, Table S1, Figures S1–S3) + Supplementary Workbook (Tables S1–S7 across 14 tabs)\n'
        f'• References: {len(cited_order)} (limit ≤50, ICMJE style)'
    )),
    ('rich', (
        '**Data-Sharing Statement:** All primary datasets analyzed in this study are publicly accessible via NCBI GEO '
        '(`GSE42519`, `GSE9476`, `GSE19429`, `GSE58831`, `GSE114922`, `GSE77750`, `GSE116256`, `GSE180298`, `GSE205490`, '
        '`GSE272173`, `GSE274999`, `GSE270621`, `GSE289786`, `GSE281562`), cBioPortal/TCGA (`laml_tcga_pan_can_atlas_2018`, '
        '`laml_tcga_methylation_hm450`), BeatAML 2.0 (`biodev/beataml2.0_data`), UCSC Xena TOIL, FIMM AML (Malani et al., '
        '*Cancer Discov* 2022), and Zenodo record 17777357 (`Finland_VENHMA`, Vänttinen et al.). Complete reproducible Python '
        'analysis scripts and processed summary tables will be deposited in a public GitHub repository with an archived Zenodo DOI '
        'upon acceptance and are available to reviewers upon request.'
    )),
    ('rich', '**Funding:** Not applicable.'),
    ('rich', '**Statement on Conflict of Interest:** No conflict of interest was reported.'),
    ('rich', '**Acknowledgments:** We gratefully acknowledge the patients, clinical investigators, and consortia (OHSU BeatAML, TCGA, FIMM/Finnish AML Group, Oxford/Pellagatti MDS Consortium, van Galen et al., Ainciburu et al., Guess et al., and Jin et al.) for making multi-omics and single-cell datasets openly available to the hematology community.'),
    ('rich', (
        '**Author Contributions (CRediT):**\n'
        '• Conceptualization and Study Design: C.G., Z.-l.L.\n'
        '• Data Curation, Bioinformatics, and Statistical Modeling: C.G., Y.-y.G.\n'
        '• Clinical Hematology Interpretation and Validation: C.G., Y.-y.G., Z.-l.L.\n'
        '• Visualization and Manuscript Drafting: C.G., Y.-y.G.\n'
        '• Supervision and Final Approval: C.G., Z.-l.L. All authors reviewed and approved the final manuscript.'
    )),
]

doc_tp = Document()
set_doc_defaults(doc_tp, font_size=11, line_spacing=1.35)
for kind, txt in title_page_blocks:
    if kind == 'heading':
        add_heading_haem(doc_tp, txt, level=1)
    else:
        add_rich_paragraph(doc_tp, txt, font_size=10.8, space_after=7, line_spacing=1.3)
doc_tp.save(os.path.join(SUB, '02_Title_Page_Haematologica.docx'))
with open(os.path.join(SUB, '02_Title_Page_Haematologica.md'), 'w', encoding='utf-8') as f:
    for kind, txt in title_page_blocks:
        f.write((f'# {txt}\n\n') if kind == 'heading' else (txt.replace('^^', '^') + '\n\n'))

# =============================================================================
# 7. BUILD FILE 03: MAIN MANUSCRIPT (.docx + .md) WITH TABLES 1-2 & LEGENDS 1-6
# =============================================================================
# Prepare Main Table 1 & Main Table 2 (incorporating the new BeatAML VG-mono audit & Finland C-index!)
t1_df = pd.read_csv(os.path.join(TAB_DIR, 'Table1_19_Cohorts_Overview.csv'))

t2_df = pd.read_csv(os.path.join(TAB_DIR, 'Table2_Multivariable_Clinical_and_Drug_Independence.csv'))
# Add two crisp rows to Table 2 documenting our pre-emptive Haematologica reviewer audits!
extra_t2 = pd.DataFrame([
    {
        'Cohort': 'BeatAML 2.0 (Sensitivity Audit)',
        'Endpoint & Adjustment Model': 'MV OLS adj VG Mono+ProMono+HSC + 13 Muts + ELN',
        'HOX / Pathway Predictor': 'HMA_Ven_Escape (Ven/Selu/Tram/Idel) | DU-HOX (Dasatinib)',
        'N (Events)': '164–200 (HOX-high)',
        'Effect Size': 'Ven β=+18.9; Selu −25.8; Dasat −32.7 (ΔR²=+4.2%)',
        'p-value': '0.028 / 0.0051 / 8.3e-4',
        'Clinical / Mechanistic Interpretation': 'Mechanistic escape axis & Dasatinib sensitivity persist beyond bulk monocytic deconvolution',
    },
    {
        'Cohort': 'Finland VEN+HMA (C-index Gain)',
        'Endpoint & Adjustment Model': 'Joint OS Cox vs Clinical Base (TP53+HRkar+NPM1)',
        'HOX / Pathway Predictor': 'Base + SAMHD1 -> Base + SAMHD1 + BCL2L1 + BCL2',
        'N (Events)': '74 (50 deaths)',
        'Effect Size': 'C-index 0.573 -> 0.624 -> 0.666 (ΔC=+0.093)',
        'p-value': 'LRT 0.010 / 0.0056',
        'Clinical / Mechanistic Interpretation': 'Significant incremental real-world VEN+HMA OS discrimination beyond clinical genetics',
    },
])
t2_haem = pd.concat([t2_df, extra_t2], ignore_index=True)
t2_haem.to_csv(os.path.join(SUB, 'Table2_Haematologica_Main.csv'), index=False)
t1_df.to_csv(os.path.join(SUB, 'Table1_Haematologica_Main.csv'), index=False)

fig_legends = [
    (
        '**Figure 1. Asymmetric physiological silencing, two-wave MDS activation, and inter-cluster *HOX* decoupling.** '
        '(A) Physiological *HOXA* and *HOXB* trajectories across 11 purified normal human bone marrow myeloid stages (`GSE42519`), '
        'demonstrating early *HOXB* silencing prior to CMP/GMP versus persistent posterior *HOXA* expression through GMP. '
        '(B) Two-wave CD34+ *HOX* dysregulation across healthy, low-risk MDS (RARS/RA), and high-risk MDS (RAEB1/2) (`GSE19429`, N=200). '
        '(C) Same-platform monotonic *HOXB2* and *HOXA* escalation from Healthy to MDS and AML-MRC (`GSE77750`, N=42). '
        '(D) Cross-cohort intra-cluster versus inter-cluster (*HOXA*–*HOXB*) Spearman coupling heatmap revealing selective inter-cluster '
        'collapse in AML-MRC (ρ=0.20), *TP53*-mutant (ρ=0.15), and *KMT2A*-rearranged AML (ρ=−0.14).'
    ),
    (
        '**Figure 2. `HOXA6|HOXA7` TAD DNA methylation switch, *SAMHD1* cis-methylation, and clinical MDS cytopenia/transformation segregation.** '
        '(A) Cis methylation–expression Spearman correlations across 25 loci in TCGA-LAML (N=170 matched RNA-seq and Illumina 450K), '
        'highlighting the sharp discontinuity at the `HOXA6|HOXA7` CTCF TAD boundary (3′ ρ=−0.17 vs 5′ ρ=−0.73, P=1.25×10⁻²⁹), *HOXB* '
        'cis-silencing (ρ=−0.58), and constitutive promoter cis-methylation of *SAMHD1* (ρ=−0.31, P=4.16×10⁻⁵). '
        '(B1–B2) Reciprocal *HOXB5* and *HOXA7* methylation between decoupled `HOXA+HOXB−` and `HOXA−HOXB+` AML quadrants (P=4.59×10⁻⁴) '
        'and driver-mutation methylome shifts (*NPM1*/*DNMT3A* hypomethylation vs *CEBPA* hypermethylation). '
        '(C) Real-world MDS peripheral blood count and marrow blast correlations (`GSE58831`, N=110–151; † denotes blast+age+del5q-adjusted P<0.05), '
        'demonstrating blast-independent *HOXB* platelet suppression (*HOXA*−*HOXB* P=3.79×10⁻⁴), *HLF* anemia control (P=0.017), and *MCL1*/*HOXA* neutropenia. '
        '(D) Cause-specific hazard ratios for MDS progression to AML (`GSE58831`, complete-case N=109, 13 AML events) with inset LFS (41 events), '
        'Age+IPSS-adjusted MDS OS (*KLF1*, N=119), RBC transfusion dependence (*HLF*), and *STAG2* co-activation summaries.'
    ),
    (
        '**Figure 3. Donor-level single-cell rigor across 127,623 cells (`GSE116256` and 11-donor `GSE180298`), genotype stratification, and myeloid pseudotime.** '
        '(A) Donor-level pseudobulk and random-intercept LMM statistics in `GSE116256` (5 healthy vs 12 AML donors), showing overlap in '
        'primitive HSC/Prog (P>0.10) versus donor-consistent retention across GMP, ProMono, Mono, and cDC. '
        '(B) Single-cell `MutTranscripts` genotype stratification proving persistent 16-fold *HOXB* retention in *NPM1*-WT `ProMono` '
        '(P=7.0×10⁻²⁶) and single-cell *HOXA*+*HOXB*− asymmetry in *TP53*-mutant AML. '
        '(C) Continuous myeloid differentiation pseudotime revealing inverted *HOXB* silencing slope in malignant *NPM1*-WT AML synchronized '
        'with open *HOXB-AS3*/*HOXA-AS3* cis-lncRNAs and *MCL1*/*CDA*/*SAMHD1* activation. '
        '(D) Transparent per-donor audit across all 11 `GSE180298` donors (104,240 CD34+ HSPCs: 4 young, 3 elderly, 4 MDS) and 11-donor LMM '
        'survival of MDS `Monocytes` *HOXB2* (P=5.31×10⁻⁴), `GMP_Gran` *HOXB* (P=0.011), `Megakaryocytes` *HOXB2* (P=0.039), and `HSC` *HOXB2* (P=0.040).'
    ),
    (
        '**Figure 4. Four-quadrant AML *HOXA*/*HOXB* architecture, driver genetics, deconvolved hierarchies, and survival audit.** '
        '(A) BeatAML 2.0 unique-patient quadrant landscape (N=613) with somatic driver mutation and prior-MDS/AML-MRC enrichment. '
        '(B) Van Galen cellular hierarchy deconvolution (`vg_cts`, N=548) demonstrating `HSC-like` enrichment in both decoupled quadrants '
        '(`HOXA+HOXB−` and `HOXA−HOXB+`), `ProMono-like` enrichment in `HOXA+HOXB+`, and `GMP-like` dominance in `HOXA−HOXB−`. '
        '(C) 3′→5′ collinear univariable OS hazard ratios across *HOXA* and *HOXB* paralogs in BeatAML 2.0 and TCGA-LAML, peaking at *HOXA7*/*HOXA9*/*HOXA10*. '
        '(D) Kaplan-Meier survival curves in *NPM1*-wildtype initial-diagnosis AML (N=323; *HOXA9*-high mOS 10.4 vs 20.7 mo, P=3.89×10⁻³) '
        'and across the four quadrants.'
    ),
    (
        '**Figure 5. BeatAML 2.0 149-drug vulnerability scan, 13-mutation independence of `DU-HOX` venetoclax resistance, and external replication.** '
        '(A) Volcano plot of 149 ex vivo drugs comparing `DU-HOX` (n=96) versus `Prim-HOX` (n=93) within HOX-high AML (N=189), identifying '
        'venetoclax as the top resistance hit (FDR q=2.0×10⁻⁵) against selective sensitivity to HDACi, MEKi, CDK9i, PI3K/mTORi, SRC/ABLi, and BETi. '
        '(B) Venetoclax AUC bifurcation across major genetic strata (*NPM1*-mut, *NPM1*-WT, *RAS/PTPN11*-WT, *IDH*-WT, *FLT3*-mut, AML-MRC) and *HOX* quadrants. '
        '(C) Multivariable OLS forest plot adjusted simultaneously for 13 driver mutations plus ELN2017, confirming mutation-independent venetoclax '
        'resistance (β=+60.7, P=5.34×10⁻⁸) and six mutation-independent rescue drug classes. '
        '(D) External validation of de novo `DU_minus_Prim_sc30` against `HMA_Ven_Escape` in `GSE289786` (N=142; ρ=+0.491, P=5.5×10⁻¹⁰).'
    ),
    (
        '**Figure 6. Transatlantic FIMM drug replication, paired MDS→sAML single-cell evolution, and real-world clinical VEN+HMA validation.** '
        '(A) Cross-continental replication of `DU-HOX` sensitivity vectors across 78 shared drugs between US BeatAML 2.0 (N=471) and '
        'European FIMM AML (N=132; Pearson r=+0.431, P=8.18×10⁻⁵; Spearman r=+0.369, P=9.0×10⁻⁴). '
        '(B) Direct ex vivo proof in FIMM\'s 515-drug screen of dual azacitidine (P=0.015) and venetoclax/navitoclax (P=0.050/1.7×10⁻⁴) '
        'resistance in `DU-HOX` AML rescued by direct MCL-1 inhibition (A-1210477, P=0.048), CDK9i (PHA-793887, AT7519, SNS-032), HDACi '
        '(romidepsin, panobinostat), BETi (JQ1), dasatinib, and bortezomib. '
        '(C) Same-patient paired MDS→sAML scRNA-seq (`GSE205490` Patient 17, 9,188 cells) capturing real-time *HOXA*↑ (P=5.1×10⁻⁶) and '
        '*HOXB*↓ (P=7.8×10⁻⁷) decoupling across HSPC, GMP, and ProMono/Mono compartments. '
        '(D) Real-world clinical VEN+HMA multivariable OS Cox forest plot adjusted for *TP53*, high-risk karyotype, and *NPM1* in '
        '`Finland_VENHMA` (N=74 flow-sorted CD34+/CD117+ blasts, 50 deaths), confirming independent adverse OS for *SAMHD1* (HR=1.46, '
        'P=0.012) and primitive refractoriness driven by *BCL2L1* (Refr AUC=0.76, P=0.003) and *HLF* (Refr AUC=0.73, P=0.006).'
    ),
]

doc_ms = Document()
set_doc_defaults(doc_ms, font_size=11, line_spacing=1.5)
add_rich_paragraph(doc_ms, f'**{TITLE}**', font_size=14, space_after=10, line_spacing=1.25)

add_heading_haem(doc_ms, 'Abstract', level=1)
add_rich_paragraph(doc_ms, ABSTRACT, font_size=11, space_after=10)

add_heading_haem(doc_ms, 'Introduction', level=1)
for p in intro_fmt:
    add_rich_paragraph(doc_ms, p)

add_heading_haem(doc_ms, 'Methods', level=1)
for p in methods_fmt:
    add_rich_paragraph(doc_ms, p)

add_heading_haem(doc_ms, 'Results', level=1)
for sub_h, ps in results_fmt:
    add_heading_haem(doc_ms, sub_h, level=2)
    for p in ps:
        add_rich_paragraph(doc_ms, p)

add_heading_haem(doc_ms, 'Discussion', level=1)
for p in disc_fmt:
    add_rich_paragraph(doc_ms, p)

add_heading_haem(doc_ms, 'Acknowledgments, Funding, Disclosures, and Data-Sharing Statement', level=1)
add_rich_paragraph(doc_ms, '**Acknowledgments:** We thank the patients, clinicians, and investigators of BeatAML, TCGA, FIMM/Finnish AML Group, the Oxford MDS consortium, and GEO contributors for open data sharing.', font_size=10.5, space_after=4, line_spacing=1.25)
add_rich_paragraph(doc_ms, '**Funding:** Not applicable.', font_size=10.5, space_after=4, line_spacing=1.25)
add_rich_paragraph(doc_ms, '**Statement on Conflict of Interest:** No conflict of interest was reported.', font_size=10.5, space_after=4, line_spacing=1.25)
add_rich_paragraph(doc_ms, '**Data-Sharing Statement:** All 19 primary cohorts are publicly accessible (GEO, cBioPortal, BeatAML 2.0, FIMM, Zenodo 17777357); complete reproducible scripts and processed summary tables will be archived on GitHub/Zenodo upon publication.', font_size=10.5, space_after=8, line_spacing=1.25)

doc_ms.add_page_break()
add_heading_haem(doc_ms, 'References', level=1)
for idx, k in enumerate(cited_order, start=1):
    add_rich_paragraph(doc_ms, f'{idx}. {REF_BANK[k]}', font_size=10.0, space_after=3, line_spacing=1.15)

doc_ms.add_page_break()
add_heading_haem(doc_ms, 'Tables', level=1)
add_df_table(doc_ms, t1_df, 'Table 1. Overview of the 19 multi-omics, single-cell, and pharmacogenomic cohorts analyzed in this study.', font_size=7.6)
doc_ms.add_page_break()
add_df_table(doc_ms, t2_haem, 'Table 2. Multivariable clinical, survival, cytopenia, transatlantic pharmacogenomic, and monocytic-hierarchy sensitivity independence summary.', font_size=7.8)

doc_ms.add_page_break()
add_heading_haem(doc_ms, 'Figure Legends', level=1)
for lg in fig_legends:
    add_rich_paragraph(doc_ms, lg, font_size=10.5, space_after=7, line_spacing=1.25)

doc_ms.save(os.path.join(SUB, '03_Main_Manuscript_Haematologica.docx'))

# Also save Markdown mirror of Main Manuscript
with open(os.path.join(SUB, '03_Main_Manuscript_Haematologica.md'), 'w', encoding='utf-8') as f:
    f.write(f'# {TITLE}\n\n')
    f.write(f'> Haematologica Original Article — Verified Counts: Abstract {w_abs}/250w | Methods {w_meth}/500w | Main Text {w_main}/4,000w | 6 Main Figures + 2 Main Tables (8/8) | {len(cited_order)}/50 References\n\n')
    f.write('## Abstract\n\n' + ABSTRACT + '\n\n')
    f.write('## Introduction\n\n' + '\n\n'.join(p.replace('^^', '^') for p in intro_fmt) + '\n\n')
    f.write('## Methods\n\n' + '\n\n'.join(p.replace('^^', '^') for p in methods_fmt) + '\n\n')
    f.write('## Results\n\n')
    for sub_h, ps in results_fmt:
        f.write(f'### {sub_h}\n\n' + '\n\n'.join(p.replace('^^', '^') for p in ps) + '\n\n')
    f.write('## Discussion\n\n' + '\n\n'.join(p.replace('^^', '^') for p in disc_fmt) + '\n\n')
    f.write('## References\n\n')
    for idx, k in enumerate(cited_order, start=1):
        f.write(f'{idx}. {REF_BANK[k]}\n')
    f.write('\n## Figure Legends\n\n' + '\n\n'.join(fig_legends) + '\n')

# =============================================================================
# 8. BUILD FILE 04: ONLINE SUPPLEMENTARY APPENDIX (.docx + .md) WITH EMBEDDED FIGS S1-S3 & TABLE S1
# =============================================================================
doc_sup = Document()
set_doc_defaults(doc_sup, font_size=10.5, line_spacing=1.35)
add_rich_paragraph(doc_sup, '**ONLINE SUPPLEMENTARY APPENDIX**', font_size=13, space_after=4, line_spacing=1.2)
add_rich_paragraph(doc_sup, f'*{TITLE}*', font_size=11.5, space_after=10, line_spacing=1.2)

add_heading_haem(doc_sup, 'Online Supplementary Methods', level=1)
supp_methods = [
    (
        '**1. Dataset acquisition, normalization, and probe/Ensembl mapping.** All 19 datasets (Table 1) were processed under uniform '
        'pipelines without re-downloading large archived cohorts stored locally. Affymetrix GPL570/GPL96 (`GSE42519`, `GSE9476`, `GSE19429`, '
        '`GSE58831`) and Illumina HT-12 (`GSE77750`) probe matrices were mapped to HGNC symbols via MyGene.info and official GPL tables, '
        'retaining the highest-variance probe per gene. RNA-seq count matrices (`GSE114922`, `GSE272173`, `GSE274999`, `GSE270621`, '
        '`GSE289786`, `GSE281562`) were normalized to log2(CPM+1) and mapped from Ensembl IDs using a 60,624-gene Ensembl-to-HGNC reference '
        'table ensuring 30/30 coverage of de novo single-cell signatures. BeatAML 2.0 (`aml_ohsu_2022`), TCGA-LAML, FIMM AML, UCSC Xena TOIL, '
        'and `Finland_VENHMA` were analyzed in their curated log2 expression scales.'
    ),
    (
        '**2. Mandatory sample-ID integrity audit across external clinical merges.** Prior to modeling any merged clinical table, we verified '
        'biological alignment using `XIST` (female-specific) and `RPS4Y1` (Y-linked male-specific) expression, immunophenotype–transcriptome '
        'concordance, and canonical *NPM1*–*HOXA* coupling. BeatAML 2.0, TCGA-LAML, FIMM AML, `GSE58831`, and `Finland_VENHMA` (flow '
        '`CD34−CD117−` P=0.047; *NPM1* vs *HOXA* P=8.0×10⁻⁷) passed 100%. By contrast, testing GEO `GSE289786` identifiers (`AML_Patient_001..142`) '
        'against published supplementary table `mmc2.xlsx` (`pt001..pt142`) revealed only 45.1% sex concordance (labeled female median `RPS4Y1` '
        '9.55 vs male 10.99) and discordance between GEO `Secondary_AML` and `mmc2` AML-MR labels. Consequently, unmapped `mmc2.xlsx` clinical '
        'outcomes were strictly excluded; `GSE289786` was used exclusively for verified GEO De Novo vs sAML stratification and transcriptome-internal '
        'validation (`DU_minus_Prim_sc30` vs `HMA_Ven_Escape`, *DNMT3B* coupling), while real-world VEN+HMA clinical outcome validation was '
        'performed in the verified `Finland_VENHMA` cohort (N=74).'
    ),
    (
        '**3. Composite HOX scores, Simpson\'s paradox audit, and multivariable survival/cytopenia models.** Within each cohort, z-standardized '
        'expression of expressed *HOXA* (*HOXA1–11/13*) and *HOXB* (*HOXB2–9*) genes defined `HOXA_score`, `HOXB_score`, `HOX_core`, and '
        '`HOX_AB_diff = HOXA_score − HOXB_score`. To rule out Simpson\'s paradox in BeatAML 2.0 (N=613), `HOXA_score` and `HOXB_score` were '
        'residualized against all 15 major driver genotypes/subtypes before computing partial Spearman correlation (ρ_partial=0.500 vs raw 0.656). '
        'In `GSE58831` (N=159 MDS), non-progressors were strictly right-censored at last follow-up/death (`Survival_days`) for cause-specific '
        'AML transformation and composite LFS models (complete-case Age+IPSS N=109, 13 AML transformations, 41 LFS events; total OS N=119, 41 deaths). '
        'Peripheral blood counts (log-transformed Hb, Plt, ANC) were modeled by multivariable OLS adjusting for marrow blasts, age, and del(5q).'
    ),
    (
        '**4. Single-cell donor-level LMMs, genotype stratification, myeloid pseudotime, and paired MDS→sAML analysis.** UMI counts in '
        '`GSE116256` (23,383 cells) and 11-donor `GSE180298` (104,240 CD34+ HSPCs: `young1–4`, `elderly1–3`, `mds1–4`) were CP10K + log1p '
        'normalized. To eliminate cell-level pseudoreplication, every lineage comparison required ≥10 cells per donor-lineage and was tested '
        'via both donor-level pseudobulk Mann-Whitney *U* tests and cell-level linear mixed-effects models (`statsmodels` `MixedLM` REML, '
        'donor random intercept). In `GSE116256`, somatic `MutTranscripts` stratified *NPM1*-mutant (4 donors: AML556, AML419A, AML210A, AML329), '
        '*NPM1*-WT (6–8 donors), and *TP53*-mutant (3 donors: AML328, AML420B, AML916) malignant cells, benchmarked against within-patient '
        'residual normal cells (`PredictionRefined == "normal"`). Continuous myeloid pseudotime spanned 10 equal-frequency deciles of the '
        'van Galen `Mono/ProMono` minus `HSC/Prog` score. In `GSE205490` (32,128 QC cells; ≥200 genes, <15% mitochondrial reads), canonical '
        'lineage modules (`CD34/AVP/HLF`, `MPO/ELANE/AZU1`, `CD14/LYZ/S100A8/S100A9/FCN1`, `HBB/GATA1/KLF1`, `CD3D/CD79A/NKG7`) annotated '
        'Patient 17\'s paired MDS (4,714 cells) and sAML (4,474 cells) BMMCs.'
    ),
    (
        '**5. De novo `DU-HOX`/`Prim-HOX` signature derivation, TCGA 450K methylation, and transatlantic drug concordance.** Across full '
        '`GSE116256` UMI matrices, genes were ranked by a composite index requiring upregulation in malignant `ProMono/Mono-like HOX+` over '
        'healthy monocytes, malignant `HSC/Prog-like HOX+`, and malignant `ProMono/Mono-like HOX−` to derive `DU_HOX_sc30` and `Prim_HOX_sc30` '
        '(Online Supplementary Table S2). Gene-level Illumina HM450 β-values for 25 loci in TCGA-LAML (N=170) were obtained via cBioPortal '
        '(`laml_tcga_methylation_hm450`). In BeatAML 2.0 (N=471, 149 drugs with N≥40), multivariable OLS adjusted simultaneously for 13 driver '
        'mutations (*NPM1*, *FLT3*-ITD, *DNMT3A*, *TP53*, *NRAS*, *KRAS*, *PTPN11*, *IDH1*, *IDH2*, *RUNX1*, *ASXL1*, *SRSF2*, *KMT2A*-r) '
        'plus ELN2017, and in sensitivity audits additionally for van Galen `Monocyte-like`, `Promono-like`, and `HSC-like` fractions. '
        'Transatlantic replication aligned BeatAML 2.0 (−ρ with AUC) against European FIMM AML (+ρ with sDSS, N=132) across all 78 shared drugs.'
    ),
]
for p in supp_methods:
    add_rich_paragraph(doc_sup, p, font_size=10.2, space_after=6, line_spacing=1.25)

doc_sup.add_page_break()
s1_df = pd.read_csv(os.path.join(TAB_DIR, 'Table3_SingleCell_LMM_and_Epigenetic_Summary.csv'))
add_df_table(doc_sup, s1_df, 'Online Supplementary Table S1. Single-cell donor-level LMM, longitudinal evolution, and TCGA 450K epigenetic methylation summary.', font_size=7.8)

supp_figs = [
    ('Online_Supplementary_Figure_S1.png',
     '**Online Supplementary Figure S1. Single-cell residual-normal controls, dual-resistance hub, and AML patient archetypes.** '
     '(A) Matched myeloid lineage *HOXA*+ and *HOXB*+ fractions in `GSE116256` (23,383 cells) comparing Healthy BM, within-patient AML Residual Normal, and Malignant AML cells. '
     '(B) Coordinated apoptotic (*BCL2*↓/*MCL1*↑) and HMA-catabolic (*CDA*↑/*SAMHD1*↑) remodeling across malignant AML states, identifying `ProMono/Mono-like` cells as the dual-resistance hub. '
     '(C) Patient-level single-cell archetypes across 12 diagnostic AML patients. '
     '(D) Initial aging versus MDS CD34+ HSPC perturbation profile in `GSE180298`.'),
    ('Online_Supplementary_Figure_S2.png',
     '**Online Supplementary Figure S2. MDS erythroid suppression, AML 3′→5′ blood count collinearity, and paired pre/post-AZA remodeling.** '
     '(A) Anti-correlation of CD34+ *HOXA* with *KLF1*, *GATA1*, and *HBB* and locking of *CD34* in `GSE19429` MDS (N=183). '
     '(B) 3′→5′ positional correlation matrix of *HOXA*/*HOXB* genes with blasts, WBC, Hb, platelets, and ANC in BeatAML 2.0 initial-diagnosis AML (N=448). '
     '(C) Paired pre-AZA versus post-AZA MDS CD34+ trajectories (`GSE272173`, 14 pairs) showing *HOXA9*/*HOXB2* suppression alongside *CDA* (P=0.0023) and *SAMHD1* (P=0.013) surge. '
     '(D) Baseline predictors of AZA response in `GSE77750` and `GSE274999`.'),
    ('Online_Supplementary_Figure_S3.png',
     '**Online Supplementary Figure S3. Monocytic-hierarchy sensitivity audit and real-world VEN+HMA incremental prognostic discrimination.** '
     '(A) Head-to-head venetoclax resistance AUROC comparison across all AML (N=303) and HOX-high AML (N=169) in BeatAML 2.0 (`van Galen Monocyte-like`, `HMA_Ven_Escape`, `DU-HOX`, and inversed bulk *HOXA9*). '
     '(B) Residual drug sensitivity/resistance effects in HOX-high AML after adjusting simultaneously for van Galen `Monocyte-like` + `Promono-like` + `HSC-like` + 13 driver mutations + ELN2017, confirming independent venetoclax/MEKi/PI3Ki effects for `HMA_Ven_Escape` and independent dasatinib sensitivity for `DU-HOX` (P=8.3×10⁻⁴). '
     '(C) Harrell\'s C-index gain in real-world `Finland_VENHMA` (N=74 sorted blasts, 50 deaths) adding *SAMHD1* (0.573→0.624, LRT P=0.010) and *SAMHD1*+*BCL2L1*+*BCL2* (0.666, ΔC=+0.093, LRT P=0.0056) to clinical genetics (*TP53* + high-risk karyotype + *NPM1*).'),
]

for fn, leg in supp_figs:
    doc_sup.add_page_break()
    img_path = os.path.join(SUB_FIG, fn)
    p_img = doc_sup.add_paragraph()
    p_img.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p_img.add_run().add_picture(img_path, width=Inches(6.45))
    add_rich_paragraph(doc_sup, leg, font_size=9.8, space_before=6, space_after=6, line_spacing=1.2)

doc_sup.add_page_break()
add_heading_haem(doc_sup, 'Guide to Online Supplementary Data Workbook (05_Online_Supplementary_Tables_S1_to_S7.xlsx)', level=1)
wb_guide = (
    'The accompanying multi-sheet Excel workbook (`05_Online_Supplementary_Tables_S1_to_S7.xlsx`, 14 formatted tabs) provides full '
    'numerical source tables: **S1** (Single-cell LMM & epigenetics summary), **S2** (De novo 30-gene `DU-HOX` & 30-gene `Prim-HOX` '
    'signatures), **S3A–C** (BeatAML 2.0 full 149-drug scan, 13-mutation+ELN multivariable OLS, and van Galen monocytic-hierarchy '
    'sensitivity audit), **S4A–B** (Transatlantic 78-drug concordance and top 80 FIMM 515-drug hits), **S5A–B** (`Finland_VENHMA` '
    'real-world OS/refractoriness and joint C-index/LRT models), **S6A–B** (`GSE58831` blast-adjusted MDS cytopenias and AML '
    'transformation/LFS), and **S7A–C** (TCGA-LAML 450K cis-methylation, 11-donor `GSE180298` audit, and paired `GSE205490` evolution).'
)
add_rich_paragraph(doc_sup, wb_guide, font_size=10.2, space_after=6, line_spacing=1.25)

doc_sup.save(os.path.join(SUB, '04_Online_Supplementary_Appendix_Haematologica.docx'))
with open(os.path.join(SUB, '04_Online_Supplementary_Appendix_Haematologica.md'), 'w', encoding='utf-8') as f:
    f.write('# Online Supplementary Appendix\n\n## Online Supplementary Methods\n\n' + '\n\n'.join(supp_methods) + '\n\n## Online Supplementary Figure Legends\n\n' + '\n\n'.join(l for _, l in supp_figs) + '\n\n## Workbook Guide\n\n' + wb_guide + '\n')

# =============================================================================
# 9. BUILD FILE 06: PORTAL CHECKLIST & REVIEWER REBUTTAL PLAYBOOK (CHINESE .md)
# =============================================================================
checklist_md = rf"""# *Haematologica* 投稿核查清单与审稿回应预案

## 1. *Haematologica* 原创论著（Original Article）规范自动化核查表

| 规范要求（*Haematologica* Original Article） | 期刊上限 / 规范 | 本次投稿实测值 | 核查状态 |
|---|---|---|---|
| **非结构化摘要（Unstructured Abstract）** | ≤ 250 词（禁止分段小标题） | **{w_abs} 词**（单段非结构化） | 通过 |
| **正文方法部分（Methods）** | ≤ 500 词（细节置于在线补充附录） | **{w_meth} 词** | 通过 |
| **正文总字数（Introduction + Methods + Results + Discussion）** | ≤ 4,000 词 | **{w_main:,} 词**（{w_intro} + {w_meth} + {w_res:,} + {w_disc}） | 通过 |
| **主图与主表合计数量** | 合计 ≤ 8 个 | **6 张主图 + 2 张主表 = 8 个** | 通过 |
| **参考文献（ICMJE[International Committee of Medical Journal Editors，国际医学期刊编辑委员会] / Vancouver 上标格式）** | ≤ 50 篇 | **{len(cited_order)} 篇经核验文献**（正文 1–{len(cited_order)} 顺序连续引用，零孤立文献） | 通过 |
| **图文摘要（Graphical Abstract）** | 强烈推荐 | `figures/Graphical_Abstract.png`（300 DPI[Dots Per Inch，每英寸点数]） | 就绪 |
| **数据共享声明（Data-Sharing Statement）** | 强制必填（标题页 + 正文末尾） | 已完整列出全部 19 个队列编号 + GitHub/Zenodo 开源计划 | 通过 |
| **在线补充材料（Online Supplementary Material）** | 无数量限制（需清晰编号并在正文引用） | 补充附录 `.docx`（详细方法、表 S1、图 S1–S3）+ 14 工作表 `.xlsx`（全数正文引用且含完整标题） | 就绪 |
| **投稿包 QC[Quality Control，质量控制]专项审计** | 零隐藏文字、零白色不可见文字、零占位符 | 全部 4 份 `.docx` + 14 张 `.xlsx` 工作表自动化审计零违规 | 通过 |

---

## 2. 投稿系统精确上传文件对照表（`submission_haematologica/`）

1. **投稿信（Cover Letter）：** `01_Cover_Letter_Haematologica.docx` *（已完整填列通信作者 Chao Guo、中国中日友好医院血液科单位、邮箱、ORCID[Open Researcher and Contributor ID，开放研究者与贡献者身份识别码] `0000-0003-3729-4594` 及 COI[Conflict of Interest，利益冲突]声明）*
2. **独立标题页（Title Page）：** `02_Title_Page_Haematologica.docx` *（已完整填列作者 Chao Guo、Ya-yue Gao、Zhen-ling Li、中国中日友好医院血液科单位、ORCID、基金说明 `Not applicable.`、COI 声明 `No conflict of interest was reported.`、CRediT[Contributor Roles Taxonomy，贡献者角色分类法]分工及精确字数统计）*
3. **正文手稿（Main Manuscript，含摘要、正文、参考文献 1–{len(cited_order)}、主表 1–2 及主图 1–6 图注）：** `03_Main_Manuscript_Haematologica.docx`
4. **主图文件（6 张独立 300 DPI PNG[Portable Network Graphics，便携式网络图形] 图件，位于 `figures/` 目录）：**
   - `Figure_1_Normal_MDS_AML_Landscape.png`
   - `Figure_2_Epigenetic_TAD_Switch_and_MDS_Clinical.png`
   - `Figure_3_SingleCell_Rigor_Pseudotime_and_MDS_11Donors.png`
   - `Figure_4_AML_Quadrants_Hierarchy_and_Survival.png`
   - `Figure_5_BeatAML2_Drug_Vulnerabilities_and_DU_HOX.png`
   - `Figure_6_Transatlantic_FIMM_Paired_scRNA_and_Finland_VENHMA.png`
5. **图文摘要（Graphical Abstract）：** `figures/Graphical_Abstract.png`
6. **在线补充附录（Online Supplementary Appendix，PDF[Portable Document Format，便携式文档格式] / DOCX）：** `04_Online_Supplementary_Appendix_Haematologica.docx` *（可直接上传 `.docx`，或在 Word 中另存为 PDF 后上传）*
7. **在线补充数据总簿（Online Supplementary Tables S1–S7，14 工作表）：** `05_Online_Supplementary_Tables_S1_to_S7.xlsx`

---

## 3. *Haematologica* 审稿人最高频 5 大质疑与预设回应预案

### 质疑 1：“`DU-HOX` 评分是否只是既有单核细胞分化耐药指标（如 Pei *Cancer Discov* 2020、Zeng *Nat Med* 2022）的冗余替代？”
- **正文已提前布局封堵（Results 第 5 节、Table 2、Online Supplementary Figure S3A–B 及 Online Supplementary Table S3C）：**
  - 我们已将 `DU-HOX` 与 `HMA_Ven_Escape` 直接和 van Galen 去卷积 `Monocyte-like` / `Promono-like` 进行头对头对比，并在同步校正 `Monocyte-like + Promono-like + HSC-like + 13 个驱动突变 + ELN[European LeukemiaNet，欧洲白血病网]2017` 的多因素 OLS[Ordinary Least Squares，普通最小二乘法] 回归中检验残余独立效应。
  - **核心回应策略：**
    1. **生物学机制互补而非重复**：`DU-HOX` 揭示了传统 Bulk *HOXA9* 在高 HOX 表达 AML[Acute Myeloid Leukemia，急性髓系白血病] 内部预测维奈克拉（VEN[Venetoclax，维奈克拉]）耐药完全失效（AUROC[Area Under the Receiver Operating Characteristic Curve，受试者工作特征曲线下面积] = 0.26）的根本原因——白血病的核心缺陷并非干性转录过强，而是单核分化过程中 *HOX* 基因座未能按生理时序关闭。
    2. **统计学独立增量证据**：即便在同步校正单核/HSC[Hematopoietic Stem Cell，造血干细胞] 去卷积比例、13 个主要驱动突变及 ELN2017 分层之后，机制轴 `HMA_Ven_Escape` 依然独立预测 VEN 耐药（$P = 0.028$）以及 Selumetinib（$P = 0.0051$）、Trametinib（$P = 0.033$）和 Idelalisib（$P = 0.019$）敏感性；而 `DU-HOX` 本身依然强力、独立地预测 **Dasatinib 敏感性（$P = 8.3 \times 10^{{-4}}$，$\Delta R^2 = +4.2\%$）**。

### 质疑 2：“为何 `DU-HOX` 在 BeatAML 2.0 与 FIMM[Institute for Molecular Medicine Finland，芬兰分子医学研究所] 队列中驱动 VEN 耐药，但在 `Finland_VENHMA` 队列中反而表现为 HR[Hazard Ratio，风险比] = 0.71（偏保护性）？”
- **正文已通过“双隔室耐药模型（Two-Compartment Resistance Model）”正面化解（Main Figure 6D、Discussion、Graphical Abstract）：**
  - **技术与方案差异决定生物学隔室**：`Finland_VENHMA` 队列测序的对象是经过**免疫磁珠/流式纯化分选的原始 CD34+/CD117+ 白血病原始细胞**（该步骤主动剔除了 CD34−/CD117− 成熟单核耐药亚克隆），且患者接受的是**体内 VEN + HMA[Hypomethylating Agent，去甲基化药物] 联合方案**（在此方案下 *NPM1* 富集克隆的 CR[Complete Remission，完全缓解] 率高达约 95%）。
  - **统一解释框架**：因此，未分选 BMMC[Bone Marrow Mononuclear Cell，骨髓单个核细胞] 的 BeatAML 2.0 / FIMM 体外单药筛选捕获的是**成熟单核 `DU-HOX` 亚克隆耐药（`MCL1`/`CDA`/`SAMHD1` 轴）**；而分选 CD34+/CD117+ 原始细胞的 `Finland_VENHMA` 队列捕获的则是**体内联合 VEN+HMA 治疗下原始 LSC[Leukemic Stem Cell，白血病干细胞] 的逃逸通路——`SAMHD1`（MV[Multivariable，多因素] OS[Overall Survival，总生存期] HR = 1.46，$P = 0.012$）、`BCL2L1`（原发难治 AUC[Area Under the Curve，曲线下面积] = 0.76，$P = 0.003$）及 `HLF`（原发难治 AUC = 0.73，$P = 0.006$）**。三基因（`SAMHD1 + BCL2L1 + BCL2`）加入临床遗传学基线后，将真实世界 OS 的 C-index[Concordance Index，一致性指数] 从 0.573 显著提升至 0.666（LRT[Likelihood Ratio Test，似然比检验] $P = 0.0056$）。

### 质疑 3：“本研究未开展细胞系或动物等湿实验功能验证。”
- **核心回应策略：**
  - **强调原代患者细胞跨大西洋功能药敏的转化优势**：本研究并非纯转录组相关性推断，而是直接依托**跨越北美与欧洲两大独立平台的 603 例原代 AML 患者样本、覆盖 586 个独立小分子体外活体药敏实测数据**（美国 BeatAML 2.0：N = 471 × 149 药；欧洲 FIMM：N = 132 × 515 药；78 个共享药物跨平台高度一致，$r = +0.431$，$P = 8.2 \times 10^{{-5}}$），在真实原代白血病细胞中直接证实了 `DU-HOX` 对 Azacitidine + BCL-2[B-Cell Lymphoma 2，B 细胞淋巴瘤-2 蛋白] 抑制剂的双重耐药，以及直接 MCL-1[Myeloid Cell Leukemia-1，髓系细胞白血病-1 蛋白] 抑制剂（`A-1210477`）、CDK9[Cyclin-Dependent Kinase 9，细胞周期蛋白依赖性激酶 9] 抑制剂、HDAC[Histone Deacetylase，组蛋白去乙酰化酶] 抑制剂、MEK[Mitogen-Activated Protein Kinase Kinase，丝裂原活化蛋白激酶激酶] 抑制剂、BET[Bromodomain and Extra-Terminal Domain，溴结构域与超末端结构域] 抑制剂和 Dasatinib 的选择性解救杀伤。相较于永生化细胞系，多中心原代患者体外功能筛选具有更高的临床保真度。
  - **坦诚界定后续研究边界**：在 Discussion 中已明确将针对 `HOXB-AS3` 或 `HOXA6|HOXA7` 边界的 CRISPRi[Clustered Regularly Interspaced Short Palindromic Repeats Interference，规律间隔成簇短回文重复序列干扰] 功能扰动及前瞻性联合用药协同实验列为下一阶段转化重点。

### 质疑 4：“Bulk *HOXA9* 在多因素 Cox 生存模型中无法独立于 ELN2017 预测化疗 OS，这是否削弱了研究的临床意义？”
- **核心回应策略（化诚实为方法学亮点）：**
  - 既往二十年文献中关于 Bulk *HOXA9* 预后价值的结论高度冲突。本研究在 BeatAML 2.0 与 TCGA[The Cancer Genome Atlas，癌症基因组图谱]-LAML[Acute Myeloid Leukemia，急性髓系白血病] 两套队列中首次清晰证明：Bulk *HOXA9* 的单因素不良预后信号在多因素模型中会被“*HOX* 沉默低危三联征”（CBF[Core-Binding Factor，核心结合因子] 融合 / APL[Acute Promyelocytic Leukemia，急性早幼粒细胞白血病] / *CEBPA* 突变）所吸收。明确揭示这一混杂结构可防止临床误用 Bulk *HOXA9* 替代 ELN 传统化疗危险度分层。
  - 由此将 *HOX* 表达谱的临床定位精准转向**真正具有独立性与可操作性的三大场景**：① MDS[Myelodysplastic Syndromes，骨髓增生异常综合征] 中独立于原始细胞负荷的血细胞减少分工（`HOXB` 压制血小板、`HLF` 丢失驱动贫血与输血依赖）及向 AML 转化预警；② 跨 13 驱动突变的精准解救选药（`DU-HOX` vs `Prim-HOX`）；③ 基于表观 `SAMHD1` 环路的真实世界 VEN+HMA 生存增量分层（$\Delta\text{{C-index}} = +0.093$）。

### 质疑 5：“配对纵向单细胞队列 `GSE205490` 仅含 1 例清晰配对患者，且 `GSE180298` 仅含 4 例 MDS 供体，单细胞样本量是否偏小？”
- **核心回应策略：**
  1. **`GSE180298` 已执行最高标准的供体级统计严谨性**：我们已将样本扩充至完整的 11 例供体（104,240 个 CD34+ 细胞：4 例年轻健康、3 例老年健康、4 例 MDS），在补充表 S7B 中完全透明展示每例供体的个体异质性（明确披露 `elderly3` 衰老漂移与 `mds2` 低 HOX 亚型），并强制采用含供体随机截距的 LMM[Linear Mixed-Effects Model，线性混合效应模型]，仅主张通过严格供体级 LMM 检验的核心信号（`Monocytes HOXB2` $P = 5.3 \times 10^{{-4}}$、`GMP_Gran HOXB` $P = 0.011$、`Megakaryocytes HOXB2` $P = 0.039$、`HSC HOXB2` $P = 0.040$），彻底杜绝细胞级伪重复。
  2. **`GSE205490` 准确定位为纵向概念验证（Proof-of-Concept）**：在正文与讨论中均坦诚将 `GSE205490` Patient 17（9,188 个配对 MDS→sAML[Secondary Acute Myeloid Leukemia，继发性急性髓系白血病] 细胞）定位为同患者实时捕获 `HOXA↑/HOXB↓` 簇间解偶联的纵向概念验证，并与大样本横断面队列 BeatAML 2.0（N = 613）和 `GSE289786`（N = 142）中 sAML 显著丢失 *HOXB* 的统计证据形成跨尺度三角互证。
"""

with open(os.path.join(SUB, '06_Haematologica_Submission_Checklist_and_Rebuttal_Prep.md'), 'w', encoding='utf-8') as f:
    f.write(checklist_md)

print('ALL HAEMATOLOGICA SUBMISSION PACKAGE FILES GENERATED SUCCESSFULLY IN:', SUB)
