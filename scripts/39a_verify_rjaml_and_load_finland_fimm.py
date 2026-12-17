import os, zipfile, warnings
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score
from statsmodels.duration.hazard_regression import PHReg
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings('ignore')

BASE = r'd:\onedrive\01-研究\2026-32 AML HOX'
RES = os.path.join(BASE, 'results')

# =============================================================================
# 0. Sanity-check RJAML GSE289786 ID alignment (Secondary_AML vs AML-MR/postMPN/t-AML!)
# =============================================================================
rj = pd.read_csv(os.path.join(RES, 'phaseD_rjaml_142_azaven_merged.csv'))
g289_m = pd.read_csv(os.path.join(RES, 'gse289786_azaven_processed.csv'))
rj_chk = rj.merge(g289_m[['title', 'genotype', 'batch']], on='title', how='left')
rj_chk['Any_sAML_clin'] = ((rj_chk['AML-MR'].astype(str)=='Yes') | (rj_chk['therapy related'].astype(str)=='Yes') | (rj_chk['post MPN'].astype(str)=='Yes'))
print('=== RJAML ID ALIGNMENT SANITY CHECK (GEO Secondary_AML vs mmc2 AML-MR/t-AML/post-MPN) ===')
print(pd.crosstab(rj_chk['genotype'], rj_chk['Any_sAML_clin']).to_string())
print('Match accuracy:', round(100 * ((rj_chk['genotype'].str.contains('Yes')) == rj_chk['Any_sAML_clin']).mean(), 1), '%')
# Also check BM blast vs CD34/MPO and Diagnosis M4/M5 vs CD14/LYZ!
print('RJAML M4/M5 vs Mono_vs_Prim MW p:', stats.mannwhitneyu(rj_chk[rj_chk['Is_M4_M5']==1]['Mono_vs_Prim'], rj_chk[rj_chk['Is_M4_M5']==0]['Mono_vs_Prim'])[1])
print('RJAML M4/M5 median Mono_vs_Prim:', rj_chk.groupby('Is_M4_M5')['Mono_vs_Prim'].median().to_dict())

# Check RF8 / BCL2L1 / MCL1 / BCL2 in RJAML too!
g289_raw = pd.read_csv(os.path.join(BASE, 'data', 'geo', 'GSE289786', 'GSE289786_RJAML_AzaVen_Cohort1_110_Cohort2_32_RawCount.txt.gz'), sep='\t', index_col=0)
# Check Sex vs XIST/RPS4Y1 expression to be 1000% sure of sample ID alignment!
for ensg, nm in [('ENSG00000229807', 'XIST'), ('ENSG00000129824', 'RPS4Y1')]:
    hit = [ix for ix in g289_raw.index if str(ix).startswith(ensg)]
    if hit:
        vals = np.log2(g289_raw.loc[hit[0]] + 1)
        rj_chk[nm] = rj_chk['title'].map(vals)
        print(f'Sex alignment check [{nm}]:', rj_chk.groupby('Sex')[nm].median().round(2).to_dict())

# =============================================================================
# 1. FINLAND_VENHMA (N=74 Real-World Venetoclax + HMA AML Patients!)
# =============================================================================
print('\n======================================================================')
print('=== 1. FINLAND_VENHMA REAL-WORLD VEN+HMA COHORT ===')
fin_dir = r'D:\onedrive\03-仓储\09_大件\Finland_VENHMA'
fin_clin = pd.read_excel(os.path.join(fin_dir, '非测序数据', 'File1_Cohort_annotation_113pts.xlsx'))
fin_expr = pd.read_excel(os.path.join(fin_dir, '测序数据', 'File2_Log2CPM_filteredgenes_74pts.xlsx'))
print('Finland clin shape:', fin_clin.shape, 'cols:', list(fin_clin.columns))
print(fin_clin.head(3).to_string())
print('Finland expr shape:', fin_expr.shape, 'cols[:8]:', list(fin_expr.columns)[:8])

# Parse Finland expression (genes x samples -> samples x genes)
gcol_f = next((c for c in fin_expr.columns if 'symbol' in c.lower() or 'gene' in c.lower() or 'name' in c.lower()), fin_expr.columns[0])
if fin_expr[gcol_f].astype(str).str.startswith('ENSG').mean() > 0.5:
    # check if second column is symbol
    if fin_expr.shape[1] > 1 and not fin_expr.iloc[:, 1].astype(str).str.startswith('ENSG').mean() > 0.5:
        gcol_f = fin_expr.columns[1]
num_cols_f = [c for c in fin_expr.columns if c != gcol_f and pd.api.types.is_numeric_dtype(fin_expr[c])]
fe = fin_expr.set_index(gcol_f)[num_cols_f].groupby(level=0).mean().T  # samples x genes
print('Finland expr samples x genes:', fe.shape, 'sample head:', list(fe.index[:5]))

# Match Finland clin <-> expr
best_fc, best_ov = None, 0
fe_ids = set(fe.index.astype(str))
for c in fin_clin.columns:
    ov = len(set(fin_clin[c].dropna().astype(str)) & fe_ids)
    if ov > best_ov:
        best_fc, best_ov = c, ov
print(f'Finland join key: {best_fc} (overlap={best_ov})')

# Compute HOX & DU-HOX scores in Finland_VENHMA
du_sig = pd.read_csv(os.path.join(RES, 'phaseA_du_hox_core_signature.csv'))['Gene'].head(30).tolist()
prim_sig = pd.read_csv(os.path.join(RES, 'phaseA_prim_hox_specific.csv'))['Gene'].head(30).tolist()
HOXA_G = ['HOXA1','HOXA2','HOXA3','HOXA4','HOXA5','HOXA6','HOXA7','HOXA9','HOXA10','HOXA11','HOXA13']
HOXB_G = ['HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','HOXB7','HOXB8','HOXB9']
HOX_CORE = ['HOXA7','HOXA9','HOXA10','HOXB2','HOXB3','HOXB6','MEIS1']
MONO_M = ['CD14','LYZ','VCAN','S100A8','S100A9']
PRIM_M = ['CD34','PROM1','ADGRG1','HLF','MECOM']

def score_matrix(ex):
    Z = (ex - ex.mean()) / ex.std().replace(0, np.nan)
    def zm(gl):
        pr = [g for g in gl if g in Z.columns and Z[g].notna().sum() > 15]
        if not pr: return pd.Series(np.nan, index=ex.index)
        s = Z[pr].mean(axis=1)
        return (s - s.mean()) / (s.std() if s.std() > 0 else 1.0)
    sc = pd.DataFrame(index=ex.index)
    sc['HOXA_score'] = zm(HOXA_G)
    sc['HOXB_score'] = zm(HOXB_G)
    sc['HOX_AB_diff'] = sc['HOXA_score'] - sc['HOXB_score']
    sc['HOX_core'] = zm(HOX_CORE)
    sc['Mono_vs_Prim'] = zm(MONO_M) - zm(PRIM_M)
    sc['Mono_vs_Prim'] = (sc['Mono_vs_Prim'] - sc['Mono_vs_Prim'].mean()) / sc['Mono_vs_Prim'].std()
    sc['DU_HOX_sc30'] = zm(du_sig)
    sc['Prim_HOX_sc30'] = zm(prim_sig)
    sc['DU_minus_Prim_sc30'] = sc['DU_HOX_sc30'] - sc['Prim_HOX_sc30']
    sc['DU_HOX_min'] = np.minimum(sc['HOX_core'], sc['Mono_vs_Prim'])
    esc = []
    for g, sgn in [('MCL1', 1), ('BCL2', -1), ('CDA', 1), ('SAMHD1', 1), ('UCK2', -1)]:
        if g in Z.columns: esc.append(sgn * Z[g])
    sc['HMA_Ven_Escape'] = pd.concat(esc, axis=1).mean(axis=1)
    sc['HMA_Ven_Escape'] = (sc['HMA_Ven_Escape'] - sc['HMA_Ven_Escape'].mean()) / sc['HMA_Ven_Escape'].std()
    sc['DU_HOX_full'] = (sc['HOX_core'] + sc['Mono_vs_Prim'] + sc['HMA_Ven_Escape']) / np.sqrt(3.0)
    sc['DU_HOX_state'] = np.where((sc['HOX_core'] > 0) & (sc['Mono_vs_Prim'] > 0), 'DU-HOX (HOX+ Mono)',
                         np.where((sc['HOX_core'] > 0) & (sc['Mono_vs_Prim'] <= 0), 'Prim-HOX (HOX+ Prim)',
                         np.where((sc['HOX_core'] <= 0) & (sc['Mono_vs_Prim'] > 0), 'HOX-low Mono', 'HOX-low Prim')))
    sc['HOX_quad'] = np.where((sc['HOXA_score'] > 0) & (sc['HOXB_score'] > 0), 'HOXA+HOXB+',
                     np.where((sc['HOXA_score'] > 0) & (sc['HOXB_score'] <= 0), 'HOXA+HOXB-',
                     np.where((sc['HOXA_score'] <= 0) & (sc['HOXB_score'] > 0), 'HOXA-HOXB+', 'HOXA-HOXB-')))
    for g in ['HOXA9','HOXA10','HOXB2','HOXB6','MEIS1','HLF','BCL2','MCL1','BCL2L1','CDA','SAMHD1','DNMT3B']:
        if g in ex.columns: sc[g] = ex[g]
    return sc

if best_fc and best_ov >= 30:
    fsc = score_matrix(fe)
    fm = fin_clin.merge(fsc, left_on=best_fc, right_index=True, how='inner')
    fm.to_csv(os.path.join(RES, 'phaseD_finland_venhma_74_merged.csv'), index=False)
    print(f'Merged Finland_VENHMA: N={len(fm)}')
    # Print value counts of response / survival columns
    for c in fin_clin.columns:
        if any(k in c.lower() for k in ['resp','cr','os','surv','dead','status','time','alive','relap','refr','stage','type','fab']):
            print(f'  {c}: {fm[c].value_counts(dropna=False).head(6).to_dict()}')

# =============================================================================
# 2. FIMM_AML_Malani2022 (515 Ex Vivo Drugs × ~160 Primary AML RNA-seq!)
# =============================================================================
print('\n======================================================================')
print('=== 2. FIMM_AML_Malani2022 EX VIVO 515-DRUG REPLICATION ===')
fimm_dir = r'D:\onedrive\03-仓储\09_大件\FIMM_AML_Malani2022'
f_ann = pd.read_excel(os.path.join(fimm_dir, '非测序数据', 'File_0_Common_sample_annotation_252S.xlsx'))
f_sdss = pd.read_excel(os.path.join(fimm_dir, '非测序数据', 'File_3.1_Drug_response_sDSS_164S_17Healthy.xlsx'))
f_lib = pd.read_excel(os.path.join(fimm_dir, '非测序数据', 'File_2_Drug_library_515D.xlsx'))
print('FIMM annot:', f_ann.shape, list(f_ann.columns))
print('FIMM sDSS:', f_sdss.shape, 'cols[:8]:', list(f_sdss.columns)[:8])
print('FIMM lib:', f_lib.shape, 'cols[:6]:', list(f_lib.columns)[:6])
with zipfile.ZipFile(os.path.join(fimm_dir, '测序数据', 'FIMM_AML_Zenodo7274740_RNAseq.zip')) as zf:
    znames = zf.namelist()
    print('FIMM RNAseq zip files:', znames)
    # Find log2CPM or TPM or counts file inside zip
    rna_f = next((n for n in znames if ('cpm' in n.lower() or 'tpm' in n.lower() or 'count' in n.lower() or 'expr' in n.lower()) and not n.endswith('/') and '__MACOSX' not in n), None)
    if not rna_f:
        rna_f = next((n for n in znames if n.lower().endswith(('.txt','.tsv','.csv','.xlsx','.gz')) and '__MACOSX' not in n), None)
    print('Selected FIMM RNA-seq file:', rna_f)
    if rna_f:
        with zf.open(rna_f) as fh:
            if rna_f.endswith('.xlsx'):
                f_rna = pd.read_excel(fh)
            elif rna_f.endswith('.csv'):
                f_rna = pd.read_csv(fh)
            else:
                f_rna = pd.read_csv(fh, sep='\t')
        print('FIMM RNA-seq loaded:', f_rna.shape, 'cols[:8]:', list(f_rna.columns)[:8])
        print('FIMM RNA-seq head(2):', f_rna.iloc[:2, :6].to_string())
