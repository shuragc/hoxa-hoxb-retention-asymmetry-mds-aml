import os
import zipfile
import warnings
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score
from statsmodels.duration.hazard_regression import PHReg
from statsmodels.stats.multitest import multipletests
import statsmodels.api as sm

warnings.filterwarnings('ignore')

BASE = r'd:\onedrive\01-研究\2026-32 AML HOX'
DATA = os.path.join(BASE, 'data')
RES = os.path.join(BASE, 'results')

# Build 60,624-gene ENSG -> Symbol map from GSE270621
g270_idx_df = pd.read_csv(os.path.join(DATA, 'geo', 'GSE270621', 'GSE270621_raw_counts.txt.gz'), sep='\t', usecols=[0])
ENSG2SYM = {}
for raw_id in g270_idx_df.iloc[:, 0].astype(str):
    if '(' in raw_id and 'ENSG' in raw_id:
        sym, rest = raw_id.split('(', 1)
        ensg = rest.split(')', 1)[0].split('.')[0]
        if sym and ensg.startswith('ENSG'):
            ENSG2SYM[ensg] = sym.strip()

du_sig = pd.read_csv(os.path.join(RES, 'phaseA_du_hox_core_signature.csv'))['Gene'].head(30).tolist()
prim_sig = pd.read_csv(os.path.join(RES, 'phaseA_prim_hox_specific.csv'))['Gene'].head(30).tolist()
HOXA_G = ['HOXA1','HOXA2','HOXA3','HOXA4','HOXA5','HOXA6','HOXA7','HOXA9','HOXA10','HOXA11','HOXA13']
HOXB_G = ['HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','HOXB7','HOXB8','HOXB9']
HOX_CORE = ['HOXA7','HOXA9','HOXA10','HOXB2','HOXB3','HOXB6','MEIS1']
MONO_M = ['CD14','LYZ','VCAN','S100A8','S100A9']
PRIM_M = ['CD34','PROM1','ADGRG1','HLF','MECOM']

def score_matrix(ex):
    """ex: samples x genes (log2CPM / log expression)."""
    Z = (ex - ex.mean()) / ex.std().replace(0, np.nan)
    def zm(gl):
        pr = [g for g in gl if g in Z.columns and Z[g].notna().sum() > 15]
        if not pr: return pd.Series(np.nan, index=ex.index), 0
        s = Z[pr].mean(axis=1)
        return (s - s.mean()) / (s.std() if s.std() > 0 else 1.0), len(pr)
    sc = pd.DataFrame(index=ex.index)
    sc['HOXA_score'], n_ha = zm(HOXA_G)
    sc['HOXB_score'], n_hb = zm(HOXB_G)
    sc['HOX_AB_diff'] = sc['HOXA_score'] - sc['HOXB_score']
    sc['HOX_core'], _ = zm(HOX_CORE)
    mz, _ = zm(MONO_M)
    pz, _ = zm(PRIM_M)
    sc['Mono_vs_Prim'] = mz - pz
    sc['Mono_vs_Prim'] = (sc['Mono_vs_Prim'] - sc['Mono_vs_Prim'].mean()) / sc['Mono_vs_Prim'].std()
    sc['DU_HOX_sc30'], n_du = zm(du_sig)
    sc['Prim_HOX_sc30'], n_pr = zm(prim_sig)
    sc['DU_minus_Prim_sc30'] = sc['DU_HOX_sc30'] - sc['Prim_HOX_sc30']
    sc['DU_HOX_min'] = np.minimum(sc['HOX_core'], sc['Mono_vs_Prim'])
    esc = []
    for g, sgn in [('MCL1', 1), ('BCL2', -1), ('CDA', 1), ('SAMHD1', 1), ('UCK2', -1)]:
        if g in Z.columns and Z[g].notna().sum() > 15:
            esc.append(sgn * Z[g])
    sc['HMA_Ven_Escape'] = pd.concat(esc, axis=1).mean(axis=1)
    sc['HMA_Ven_Escape'] = (sc['HMA_Ven_Escape'] - sc['HMA_Ven_Escape'].mean()) / sc['HMA_Ven_Escape'].std()
    sc['DU_HOX_full'] = (sc['HOX_core'] + sc['Mono_vs_Prim'] + sc['HMA_Ven_Escape']) / np.sqrt(3.0)
    sc['DU_HOX_state'] = np.where((sc['HOX_core'] > 0) & (sc['Mono_vs_Prim'] > 0), 'DU-HOX (HOX+ Mono)',
                         np.where((sc['HOX_core'] > 0) & (sc['Mono_vs_Prim'] <= 0), 'Prim-HOX (HOX+ Prim)',
                         np.where((sc['HOX_core'] <= 0) & (sc['Mono_vs_Prim'] > 0), 'HOX-low Mono', 'HOX-low Prim')))
    sc['HOX_quad'] = np.where((sc['HOXA_score'] > 0) & (sc['HOXB_score'] > 0), 'HOXA+HOXB+',
                     np.where((sc['HOXA_score'] > 0) & (sc['HOXB_score'] <= 0), 'HOXA+HOXB-',
                     np.where((sc['HOXA_score'] <= 0) & (sc['HOXB_score'] > 0), 'HOXA-HOXB+', 'HOXA-HOXB-')))
    for g in ['HOXA9','HOXA10','HOXB2','HOXB6','MEIS1','HLF','BCL2','MCL1','BCL2L1','CDA','SAMHD1','DNMT3B','EZH2','HOTAIRM1','HOXA-AS3','HOXB-AS3']:
        if g in ex.columns: sc[g] = ex[g]
    print(f'  Score coverage: HOXA={n_ha}, HOXB={n_hb}, DU_sc30={n_du}/30, Prim_sc30={n_pr}/30, Esc={len(esc)}/5')
    return sc

# =============================================================================
# 1. FINLAND_VENHMA REAL-WORLD VENETOCLAX + HMA CLINICAL COHORT (N=74!)
# =============================================================================
print('======================================================================')
print('=== 1. FINLAND_VENHMA REAL-WORLD VEN+HMA COHORT (N=74) ===')
fin_dir = r'D:\onedrive\03-仓储\09_大件\Finland_VENHMA'
fin_clin = pd.read_excel(os.path.join(fin_dir, '非测序数据', 'File1_Cohort_annotation_113pts.xlsx'))
fin_raw = pd.read_excel(os.path.join(fin_dir, '测序数据', 'File2_Log2CPM_filteredgenes_74pts.xlsx'))
print('Finland raw col0 head:', fin_raw.iloc[:5, 0].tolist())
# Map ENSG -> Symbol on col0
g0 = fin_raw.iloc[:, 0].astype(str)
if g0.str.startswith('ENSG').mean() > 0.5:
    syms = [ENSG2SYM.get(x.split('.')[0], x.split('.')[0]) for x in g0]
else:
    syms = [x.strip() for x in g0]
num_cols = [c for c in fin_raw.columns[1:]]
fe = fin_raw[num_cols].copy()
fe.index = syms
fe = fe.groupby(fe.index).mean().T  # samples x genes
fe.index = fe.index.astype(str).str.strip()
fin_clin['Study_subject_str'] = fin_clin['Study_subject'].astype(str).str.strip()

fsc = score_matrix(fe)
fm = fin_clin.merge(fsc, left_on='Study_subject_str', right_index=True, how='inner')
print(f'>>> MERGED FINLAND_VENHMA REAL-WORLD CLINICAL + RNA-SEQ: N = {len(fm)} PATIENTS! <<<')
print('Response_group:', fm['Response_group'].value_counts(dropna=False).to_dict())
print('Best_response:', fm['Best_response_VEN/HMA'].value_counts(dropna=False).to_dict())
print('Enriched_cells_RNA:', fm['Enriched_cells_RNA'].value_counts(dropna=False).to_dict())
print('Status:', fm['status'].value_counts(dropna=False).to_dict())

# Sanity check: Flow cytometry CD34-CD117- (monocytic) vs Mono_vs_Prim & NPM1 vs HOXA/HOXB!
if 'Phenotype_CD34-CD117-' in fm.columns:
    p_flow = stats.mannwhitneyu(fm[fm['Phenotype_CD34-CD117-']==1]['Mono_vs_Prim'], fm[fm['Phenotype_CD34-CD117-']==0]['Mono_vs_Prim'])[1]
    print(f'  Sanity check Flow CD34-CD117- vs Mono_vs_Prim: med={fm[fm["Phenotype_CD34-CD117-"]==1]["Mono_vs_Prim"].median():+.2f} vs {fm[fm["Phenotype_CD34-CD117-"]==0]["Mono_vs_Prim"].median():+.2f} (p={p_flow:.3g})')
if 'NPM1' in fm.columns:
    p_npm = stats.mannwhitneyu(fm[fm['NPM1']=='Yes']['HOXA_score'], fm[fm['NPM1']=='No']['HOXA_score'])[1]
    print(f'  Sanity check NPM1-mut vs HOXA_score: med={fm[fm["NPM1"]=="Yes"]["HOXA_score"].median():+.2f} vs {fm[fm["NPM1"]=="No"]["HOXA_score"].median():+.2f} (p={p_npm:.3g})')

fm['Refractory'] = fm['Response_group'].astype(str).str.lower().apply(lambda x: 1 if 'refr' in x or 'non' in x else (0 if 'resp' in x else np.nan))
fm['OS_ev'] = (fm['status'].astype(str).str.lower() == 'dead').astype(float)
fm['OS_mo'] = pd.to_numeric(fm['OS_time_months'], errors='coerce')
fm['TP53_bin'] = (fm['TP53'].astype(str) == 'Yes').astype(float)
fm['NPM1_bin'] = (fm['NPM1'].astype(str) == 'Yes').astype(float)
fm['RAS_bin'] = ((fm['NRAS'].astype(str)=='Yes') | (fm['KRAS'].astype(str)=='Yes') | (fm['PTPN11'].astype(str)=='Yes')).astype(float)
fm['HR_kar'] = (fm['HR_karyotype'].astype(str) == 'Yes').astype(float)

fm.to_csv(os.path.join(RES, 'phaseD_finland_venhma_74_merged.csv'), index=False)

# Evaluate Refractory vs Responder & OS under real-world VEN+HMA!
fin_rows = []
sub_f = fm.dropna(subset=['Refractory']).copy()
print(f'\n--- FINLAND_VENHMA CLINICAL REFRACTORY ({int(sub_f.Refractory.sum())}) vs RESPONDER ({int((sub_f.Refractory==0).sum())}) & OS (N={len(fm)}, Deaths={int(fm.OS_ev.sum())}) ---')
for feat in ['HOXA_score','HOXB_score','HOX_AB_diff','HOX_core','HOXA9','HOXB2','HOXB6','MEIS1','HLF',
             'Mono_vs_Prim','DU_HOX_min','DU_HOX_sc30','Prim_HOX_sc30','DU_minus_Prim_sc30',
             'HMA_Ven_Escape','DU_HOX_full','BCL2','MCL1','BCL2L1','CDA','SAMHD1']:
    if feat not in fm.columns: continue
    v1 = sub_f[sub_f['Refractory']==1][feat].dropna()
    v0 = sub_f[sub_f['Refractory']==0][feat].dropna()
    _, p_mw = stats.mannwhitneyu(v1, v0)
    auc = roc_auc_score(sub_f.loc[v1.index.union(v0.index), 'Refractory'], sub_f.loc[v1.index.union(v0.index), feat])
    # OS Cox (univariable + adjusted for TP53 + HR_kar + NPM1)
    s_os = fm[['OS_mo','OS_ev', feat, 'TP53_bin','HR_kar','NPM1_bin']].dropna()
    s_os = s_os[s_os['OS_mo'] > 0]
    s_os['fz'] = (s_os[feat] - s_os[feat].mean()) / (s_os[feat].std() if s_os[feat].std() > 0 else 1.0)
    r_u = PHReg(s_os['OS_mo'].values, s_os[['fz']].values, status=s_os['OS_ev'].values).fit()
    r_m = PHReg(s_os['OS_mo'].values, s_os[['fz','TP53_bin','HR_kar','NPM1_bin']].values, status=s_os['OS_ev'].values).fit()
    fin_rows.append({
        'Feature': feat, 'Med_Refr': round(float(v1.median()), 3), 'Med_Resp': round(float(v0.median()), 3),
        'AUROC_Refr': round(float(auc), 3), 'MW_p_Refr': float(p_mw),
        'OS_HR_uni': round(float(np.exp(r_u.params[0])), 3), 'OS_p_uni': float(r_u.pvalues[0]),
        'OS_HR_adjTP53KarNPM1': round(float(np.exp(r_m.params[0])), 3), 'OS_p_adj': float(r_m.pvalues[0]),
    })
fin_res = pd.DataFrame(fin_rows).sort_values('MW_p_Refr')
fin_res.to_csv(os.path.join(RES, 'phaseD_finland_venhma_clinical_stats.csv'), index=False)
print(fin_res.to_string(index=False))

print('\n--- Finland VEN+HMA Response & Median OS by DU_HOX_state & HOX_quad ---')
for gc in ['DU_HOX_state', 'HOX_quad']:
    print(f'[{gc}]')
    for k, sub in sub_f.groupby(gc):
        resp_pct = 100 * (1 - sub['Refractory'].mean())
        med_os = sub['OS_mo'].median()
        print(f'  {k:22s}: N={len(sub):2d} | Resp={int((sub.Refractory==0).sum()):2d}/{len(sub):2d} ({resp_pct:5.1f}%) | Refr={100*sub.Refractory.mean():5.1f}% | MedOS={med_os:5.1f}m')
# Direct DU-HOX vs Prim-HOX inside HOX-high Finland VEN+HMA!
fh_hi = sub_f[sub_f['HOX_core'] > 0]
f_du = fh_hi[fh_hi['DU_HOX_state'] == 'DU-HOX (HOX+ Mono)']
f_pr = fh_hi[fh_hi['DU_HOX_state'] == 'Prim-HOX (HOX+ Prim)']
if len(f_du) >= 3 and len(f_pr) >= 3:
    tab = [[int(f_du['Refractory'].sum()), int((f_du['Refractory']==0).sum())],
           [int(f_pr['Refractory'].sum()), int((f_pr['Refractory']==0).sum())]]
    or_f, p_f = stats.fisher_exact(tab)
    print(f'  >>> FINLAND HOX-HIGH (N={len(fh_hi)}): DU-HOX Refr={100*f_du.Refractory.mean():.1f}% ({tab[0][0]}/{len(f_du)}) vs Prim-HOX Refr={100*f_pr.Refractory.mean():.1f}% ({tab[1][0]}/{len(f_pr)}) | OR={or_f:.2f}, p={p_f:.4g} <<<')
# Also check DNMT3B vs HOX_AB_diff in Finland_VENHMA!
if 'DNMT3B' in fm.columns:
    r_d, p_d = stats.spearmanr(fm['DNMT3B'], fm['HOX_AB_diff'], nan_policy='omit')
    print(f'  4th Cohort Replication: DNMT3B vs HOX_AB_diff in Finland_VENHMA: rho={r_d:+.3f}, p={p_d:.3g}')

# =============================================================================
# 2. FIMM_AML_Malani2022 EX VIVO 515-DRUG REPLICATION (INCLUDING S63845 MCL-1i!)
# =============================================================================
print('\n======================================================================')
print('=== 2. FIMM_AML_Malani2022 EX VIVO 515-DRUG REPLICATION ===')
fimm_dir = r'D:\onedrive\03-仓储\09_大件\FIMM_AML_Malani2022'
f_ann = pd.read_excel(os.path.join(fimm_dir, '非测序数据', 'File_0_Common_sample_annotation_252S.xlsx'))
f_sdss = pd.read_excel(os.path.join(fimm_dir, '非测序数据', 'File_3.1_Drug_response_sDSS_164S_17Healthy.xlsx'))
f_lib = pd.read_excel(os.path.join(fimm_dir, '非测序数据', 'File_2_Drug_library_515D.xlsx'))

with zipfile.ZipFile(os.path.join(fimm_dir, '测序数据', 'FIMM_AML_Zenodo7274740_RNAseq.zip')) as zf:
    znames = zf.namelist()
    print('FIMM RNAseq zip entries:', znames)
    # Prefer log2CPM or TPM or raw counts matrix
    rna_cand = [n for n in znames if not n.endswith('/') and '__MACOSX' not in n and n.lower().endswith(('.txt','.tsv','.csv','.xlsx'))]
    # pick CPM/TPM first, else counts
    rna_f = next((n for n in rna_cand if 'cpm' in n.lower() or 'tpm' in n.lower()), rna_cand[0])
    print('Loading FIMM RNA-seq:', rna_f)
    with zf.open(rna_f) as fh:
        if rna_f.endswith('.xlsx'):
            f_rna = pd.read_excel(fh)
        elif rna_f.endswith('.csv'):
            f_rna = pd.read_csv(fh)
        else:
            f_rna = pd.read_csv(fh, sep='\t')

print('FIMM RNA-seq raw shape:', f_rna.shape, 'cols[:8]:', list(f_rna.columns)[:8])
# Detect gene symbol column & numeric sample columns
gcol = next((c for c in f_rna.columns[:5] if 'symbol' in c.lower() or 'gene_name' in c.lower() or 'hgnc' in c.lower()), f_rna.columns[0])
if f_rna[gcol].astype(str).str.startswith('ENSG').mean() > 0.5:
    syms_f = [ENSG2SYM.get(str(x).split('.')[0], str(x).split('.')[0]) for x in f_rna[gcol]]
else:
    syms_f = f_rna[gcol].astype(str).str.strip().tolist()
s_cols = [c for c in f_rna.columns if c not in f_rna.columns[:2] and pd.api.types.is_numeric_dtype(f_rna[c])]
if len(s_cols) < 50:
    s_cols = [c for c in f_rna.columns[1:] if pd.api.types.is_numeric_dtype(f_rna[c])]
f_ex = f_rna[s_cols].copy()
f_ex.index = syms_f
f_ex = f_ex.groupby(f_ex.index).mean()
# If raw counts (max > 1000), convert to log2(CPM+1)
if f_ex.values.max() > 1000:
    lib = f_ex.sum(axis=0).replace(0, 1.0)
    f_ex = np.log2(f_ex.div(lib, axis=1) * 1e6 + 1.0)
f_ex = f_ex.T  # samples x genes
f_ex.index = f_ex.index.astype(str).str.strip()
print('FIMM expr samples x genes:', f_ex.shape, 'sample head:', list(f_ex.index[:6]))

# Parse FIMM sDSS drug matrix (HIGHER sDSS = MORE SENSITIVE!! Opposite sign to BeatAML AUC!)
print('FIMM sDSS cols[:8]:', list(f_sdss.columns)[:8])
d_id_col = next((c for c in f_sdss.columns[:4] if 'name' in c.lower() or 'drug' in c.lower() or 'chemical' in c.lower()), f_sdss.columns[1] if f_sdss.shape[1]>1 else f_sdss.columns[0])
d_samp_cols = [c for c in f_sdss.columns if c in set(f_ex.index)]
print(f'Direct sample ID overlap between FIMM RNA-seq and sDSS: {len(d_samp_cols)}')
if len(d_samp_cols) < 50:
    # Check sample annotation crosswalk (e.g. Sample_ID vs RNA_seq_ID)
    print('FIMM annot head:', f_ann.head(3).to_string())
    # Strip suffixes or check substring
    ex_ids = set(f_ex.index)
    sd_ids = set(f_sdss.columns.astype(str))
    print('sDSS sample col examples:', list(f_sdss.columns[5:12]))
    print('RNA sample row examples:', list(f_ex.index[:7]))

if len(d_samp_cols) >= 50:
    f_drug_mat = f_sdss.set_index(d_id_col)[d_samp_cols].groupby(level=0).mean().T  # samples x drugs
    f_scores = score_matrix(f_ex.loc[d_samp_cols])
    print(f'\n>>> FIMM MATCHED RNA-SEQ + 515-DRUG sDSS: N = {len(f_scores)} PRIMARY AML SAMPLES! <<<')
    print('FIMM DU_HOX_state counts:', f_scores['DU_HOX_state'].value_counts().to_dict())

    # Sanity check Venetoclax direction in sDSS (in FIMM sDSS, HIGHER sDSS = MORE SENSITIVE!)
    ven_c = next((c for c in f_drug_mat.columns if 'venetoclax' in str(c).lower()), None)
    if ven_c:
        sv = f_drug_mat[ven_c].dropna()
        r_bcl = stats.spearmanr(f_scores.loc[sv.index, 'BCL2'], sv)[0]
        r_duf = stats.spearmanr(f_scores.loc[sv.index, 'DU_HOX_full'], sv)[0]
        r_esc = stats.spearmanr(f_scores.loc[sv.index, 'HMA_Ven_Escape'], sv)[0]
        print(f'  Sanity check FIMM [{ven_c}] (N={len(sv)}): BCL2 rho={r_bcl:+.3f} (+ = HIGHER sDSS = MORE SENSITIVE!) | DU_HOX_full rho={r_duf:+.3f} | Escape rho={r_esc:+.3f}')

    # Scan ALL 515 FIMM drugs for DU-HOX vs Prim-HOX inside HOX-high AML!
    fimm_rows = []
    for dr in f_drug_mat.columns:
        s = f_drug_mat[dr].dropna()
        if len(s) < 35: continue
        m = f_scores.loc[s.index]
        r_duf, p_duf = stats.spearmanr(m['DU_HOX_full'], s, nan_policy='omit')
        r_dusc, p_dusc = stats.spearmanr(m['DU_minus_Prim_sc30'], s, nan_policy='omit')
        r_ha, p_ha = stats.spearmanr(m['HOXA_score'], s, nan_policy='omit')
        r_hb, p_hb = stats.spearmanr(m['HOXB_score'], s, nan_policy='omit')
        v_du = s[m['DU_HOX_state'] == 'DU-HOX (HOX+ Mono)']
        v_pr = s[m['DU_HOX_state'] == 'Prim-HOX (HOX+ Prim)']
        if len(v_du) >= 8 and len(v_pr) >= 8:
            _, p_du_pr = stats.mannwhitneyu(v_du, v_pr)
            d_sdss = float(v_du.median() - v_pr.median()) # POSITIVE = DU-HOX MORE SENSITIVE; NEGATIVE = DU-HOX MORE RESISTANT!
        else:
            p_du_pr, d_sdss = np.nan, np.nan
        fimm_rows.append({
            'Drug': dr, 'N': len(s),
            'Med_sDSS_DU_HOX': round(float(v_du.median()), 2) if len(v_du) >= 5 else np.nan,
            'Med_sDSS_Prim_HOX': round(float(v_pr.median()), 2) if len(v_pr) >= 5 else np.nan,
            'd_sDSS_DU_minus_Prim': round(d_sdss, 2) if np.isfinite(d_sdss) else np.nan,
            'p_DU_vs_Prim': p_du_pr,
            'rho_DU_HOX_full': round(float(r_duf), 3), 'p_DU_HOX_full': float(p_duf),
            'rho_DU_minus_Prim_sc30': round(float(r_dusc), 3), 'p_DU_sc30': float(p_dusc),
            'rho_HOXA': round(float(r_ha), 3), 'rho_HOXB': round(float(r_hb), 3),
        })
    fimm_df = pd.DataFrame(fimm_rows)
    valid_q = fimm_df['p_DU_vs_Prim'].notna()
    fimm_df['q_DU_vs_Prim'] = np.nan
    fimm_df.loc[valid_q, 'q_DU_vs_Prim'] = multipletests(fimm_df.loc[valid_q, 'p_DU_vs_Prim'], method='fdr_bh')[1]
    fimm_df.to_csv(os.path.join(RES, 'phaseD_fimm_515drugs_du_hox_replication.csv'), index=False)

    print('\n=== FIMM TOP 20 MOST DIVERGENT DRUGS: DU-HOX vs PRIM-HOX (Positive d_sDSS = DU-HOX SENSITIVE; Negative = DU-HOX RESISTANT!) ===')
    print(fimm_df.dropna(subset=['p_DU_vs_Prim']).sort_values('p_DU_vs_Prim')[['Drug','N','Med_sDSS_DU_HOX','Med_sDSS_Prim_HOX','d_sDSS_DU_minus_Prim','p_DU_vs_Prim','q_DU_vs_Prim','rho_DU_HOX_full']].head(22).to_string(index=False))

    print('\n=== FIMM KEY REPLICATION PANEL (Venetoclax, MCL-1i, HMAs, MEKi, HDACi, CDK9i, BETi, PI3K/mTORi, SRCi) ===')
    kw_rep = ['venetoclax','navitoclax','s63845','azd5991','a-1210477','azacitidine','decitabine','panobinostat','vorinostat','trametinib','selumetinib','cobimetinib','binimetinib','alvocidib','flavopiridol','dinaciclib','sns-032','at7519','otx-015','birabresib','jq1','dasatinib','idelalisib','rapamycin','everolimus','temsirolimus','sorafenib','quizartinib','gilteritinib','pinometostat']
    rep_df = fimm_df[fimm_df['Drug'].astype(str).str.lower().apply(lambda x: any(k in x for k in kw_rep))].sort_values('d_sDSS_DU_minus_Prim')
    print(rep_df[['Drug','N','Med_sDSS_DU_HOX','Med_sDSS_Prim_HOX','d_sDSS_DU_minus_Prim','p_DU_vs_Prim','q_DU_vs_Prim','rho_DU_HOX_full']].to_string(index=False))
