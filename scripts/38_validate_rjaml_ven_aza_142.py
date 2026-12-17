import os
import re
import warnings
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score
import statsmodels.api as sm

warnings.filterwarnings('ignore')

BASE = r'd:\onedrive\01-研究\2026-32 AML HOX'
RES = os.path.join(BASE, 'results')
DATA = os.path.join(BASE, 'data')

# 1. Load Jin 2025 clinical Table S1 (142 RJAML Aza+Ven patients!)
jin = pd.read_excel(os.path.join(DATA, 'geo', 'GSE289786', 'Jin2025_mmc2_clinical.xlsx'), header=1)
jin = jin[jin['PatientID'].astype(str).str.match(r'^pt\d+', case=False, na=False)].copy()
jin['pt_num'] = jin['PatientID'].astype(str).str.extract(r'(\d+)').astype(int)

# 2. Load GSE289786 processed metadata (links title LJRxxxx <-> desc AML_Patient_001) + DU-HOX scores!
g289_m = pd.read_csv(os.path.join(RES, 'gse289786_azaven_processed.csv'))
g289_sc = pd.read_csv(os.path.join(RES, 'phaseA_gse289786_du_hox_scores.csv'), index_col=0)

print('GSE289786 meta desc head:', g289_m[['title', 'desc', 'batch']].head(8).to_string())
g289_m['pt_num'] = g289_m['desc'].astype(str).str.extract(r'(\d+)').astype(float)
# Also check exact mapping in raw GSM soft file if any NaN
with open(os.path.join(DATA, 'geo', 'GSE289786', 'GSE289786_gsm_meta.soft.txt'), encoding='utf-8', errors='replace') as f:
    soft = f.read()
soft_rows = []
for b in soft.split('^SAMPLE = ')[1:]:
    t = re.findall(r'!Sample_title = (.*)', b)
    descs = re.findall(r'!Sample_description = (.*)', b)
    chs = re.findall(r'!Sample_characteristics_ch1 = (.*)', b)
    if t:
        title = t[0].strip()
        d_str = ' '.join(descs)
        m_num = re.search(r'AML_Patient_(\d+)', d_str)
        pt_n = int(m_num.group(1)) if m_num else np.nan
        batch_s = next((c.split(':',1)[1].strip() for c in chs if 'batch:' in c.lower()), '')
        soft_rows.append({'title': title, 'pt_num': pt_n, 'soft_batch': batch_s})
smap = pd.DataFrame(soft_rows)
print('Soft matched pt_num count:', smap['pt_num'].notna().sum(), 'range:', smap['pt_num'].min(), '-', smap['pt_num'].max())

# Merge Jin clinical + soft map + DU-HOX scores!
merged = smap.merge(jin, on='pt_num', how='inner').merge(g289_sc, left_on='title', right_index=True, how='inner')
print(f'\n>>> MERGED RJAML GSE289786 REAL-WORLD AZA+VEN CLINICAL + RNA-SEQ: N = {len(merged)} PATIENTS! <<<')

# Check alignment sanity: Cohort 1/2 & AML-MR vs Secondary_AML!
print('Cohort crosstab:', pd.crosstab(merged['soft_batch'], merged['Cohort']).to_dict())
print('ResponseGroup:', merged['ResponseGroup'].value_counts().to_dict())
print('Diagnosis (FAB):', merged['Diagnosis'].value_counts().head(10).to_dict())
print('ELN 2022:', merged['ELN 2022'].value_counts().to_dict())
print('ELN 2024:', merged['ELN 2024'].value_counts().to_dict())

merged['NonCR'] = (merged['ResponseGroup'].astype(str).str.strip() == 'Non-CR/CRi').astype(int)
merged['Age_num'] = pd.to_numeric(merged['Age'], errors='coerce')
merged['Blast_num'] = pd.to_numeric(merged['BM blast'], errors='coerce')
merged['AML_MR_bin'] = (merged['AML-MR'].astype(str).str.lower() == 'yes').astype(int)
merged['ELN22_Adv'] = (merged['ELN 2022'].astype(str).str.lower() == 'adverse').astype(int)
merged['ELN24_Adv'] = (merged['ELN 2024'].astype(str).str.lower() == 'adverse').astype(int)
merged['Is_M4_M5'] = merged['Diagnosis'].astype(str).str.contains('M4|M5', case=False).astype(int)

# Assign 4-state cell-state-resolved HOX & 4 HOX Quadrants
merged['DU_HOX_state'] = np.where((merged['HOX_core'] > 0) & (merged['Mono_vs_Prim'] > 0), 'DU-HOX (HOX+ Mono)',
                         np.where((merged['HOX_core'] > 0) & (merged['Mono_vs_Prim'] <= 0), 'Prim-HOX (HOX+ Prim)',
                         np.where((merged['HOX_core'] <= 0) & (merged['Mono_vs_Prim'] > 0), 'HOX-low Mono', 'HOX-low Prim')))
merged['HOX_quad'] = np.where((merged['HOXA_score'] > 0) & (merged['HOXB_score'] > 0), 'HOXA+HOXB+',
                     np.where((merged['HOXA_score'] > 0) & (merged['HOXB_score'] <= 0), 'HOXA+HOXB-',
                     np.where((merged['HOXA_score'] <= 0) & (merged['HOXB_score'] > 0), 'HOXA-HOXB+', 'HOXA-HOXB-')))

merged.to_csv(os.path.join(RES, 'phaseD_rjaml_142_azaven_merged.csv'), index=False)

# 3. Evaluate CR/CRi vs Non-CR/CRi prediction across ALL features!
print('\n=== RJAML GSE289786 (N=142 REAL-WORLD AZA+VEN: 43 Non-CR/CRi vs 99 CR/CRi) ===')
test_cols = ['HOXA_score','HOXB_score','HOX_AB_diff','HOX_core','HOXA9','HOXA10','HOXB2','HOXB6','MEIS1',
             'Mono_vs_Prim','DU_HOX_min','DU_HOX_sc30','Prim_HOX_sc30','DU_minus_Prim_sc30',
             'HMA_Ven_Escape','DU_HOX_full','BCL2','MCL1','CDA','SAMHD1','UCK1','UCK2']
rows = []
for f in test_cols:
    if f not in merged.columns: continue
    v1 = merged[merged['NonCR'] == 1][f].dropna()
    v0 = merged[merged['NonCR'] == 0][f].dropna()
    _, p = stats.mannwhitneyu(v1, v0)
    auc = roc_auc_score(merged.loc[v1.index.union(v0.index), 'NonCR'], merged.loc[v1.index.union(v0.index), f])
    # Adjusted Logistic Regression: NonCR ~ feat_z + Age + ELN22_Adv + AML_MR_bin
    s_l = merged[['NonCR', f, 'Age_num', 'ELN22_Adv', 'ELN24_Adv', 'AML_MR_bin']].dropna()
    s_l['fz'] = (s_l[f] - s_l[f].mean()) / (s_l[f].std() if s_l[f].std() > 0 else 1.0)
    m22 = sm.Logit(s_l['NonCR'], sm.add_constant(s_l[['fz', 'Age_num', 'ELN22_Adv', 'AML_MR_bin']])).fit(disp=0)
    m24 = sm.Logit(s_l['NonCR'], sm.add_constant(s_l[['fz', 'Age_num', 'ELN24_Adv', 'AML_MR_bin']])).fit(disp=0)
    rows.append({
        'Feature': f, 'Med_NonCR': round(float(v1.median()), 3), 'Med_CR': round(float(v0.median()), 3),
        'AUROC_NonCR': round(float(auc), 3), 'MW_p': float(p),
        'OR_adjELN22': round(float(np.exp(m22.params['fz'])), 3), 'p_adjELN22': float(m22.pvalues['fz']),
        'OR_adjELN24': round(float(np.exp(m24.params['fz'])), 3), 'p_adjELN24': float(m24.pvalues['fz']),
    })

res_df = pd.DataFrame(rows).sort_values('MW_p')
res_df.to_csv(os.path.join(RES, 'phaseD_rjaml_142_azaven_response_stats.csv'), index=False)
print(res_df.to_string(index=False))

# 4. CR/CRi Rate by DU-HOX State & 4 HOX Quadrants!
print('\n=== REAL-WORLD AZA+VEN CR/CRi RATE BY CELL-STATE HOX & 4 QUADRANTS ===')
for grp_col in ['DU_HOX_state', 'HOX_quad']:
    print(f'\n--- {grp_col} ---')
    for k, sub in merged.groupby(grp_col):
        cr_rate = 100 * (1 - sub['NonCR'].mean())
        print(f'  {k:22s}: N={len(sub):2d} | CR/CRi={int((sub.NonCR==0).sum()):2d}/{len(sub):2d} ({cr_rate:5.1f}%) | Non-CR={100*sub.NonCR.mean():5.1f}% | FAB M4/M5={100*sub.Is_M4_M5.mean():4.1f}%')

# Direct DU-HOX vs Prim-HOX Fisher/Chi2 test inside HOX-high RJAML patients!
hox_hi = merged[merged['HOX_core'] > 0].copy()
du_s = hox_hi[hox_hi['DU_HOX_state'] == 'DU-HOX (HOX+ Mono)']
pr_s = hox_hi[hox_hi['DU_HOX_state'] == 'Prim-HOX (HOX+ Prim)']
tab = [[int(du_s['NonCR'].sum()), int((du_s['NonCR']==0).sum())],
       [int(pr_s['NonCR'].sum()), int((pr_s['NonCR']==0).sum())]]
or_f, p_f = stats.fisher_exact(tab)
print(f'\n>>> WITHIN HOX-HIGH RJAML AZA+VEN (N={len(hox_hi)}): DU-HOX Non-CR={100*du_s.NonCR.mean():.1f}% ({tab[0][0]}/{len(du_s)}) vs Prim-HOX Non-CR={100*pr_s.NonCR.mean():.1f}% ({tab[1][0]}/{len(pr_s)}) | Fisher OR={or_f:.2f}, p={p_f:.4g} <<<')

# Check Cohort 1 (n=110) and Cohort 2 (n=32) separately for internal replication!
for coh in ['cohort1', 'cohort2']:
    sc_c = merged[merged['Cohort'] == coh]
    auc_e = roc_auc_score(sc_c['NonCR'], sc_c['DU_minus_Prim_sc30'])
    auc_f = roc_auc_score(sc_c['NonCR'], sc_c['DU_HOX_full'])
    auc_esc = roc_auc_score(sc_c['NonCR'], sc_c['HMA_Ven_Escape'])
    print(f'  [{coh}, N={len(sc_c)}]: DU_minus_Prim_sc30 AUROC={auc_e:.3f} | DU_HOX_full AUROC={auc_f:.3f} | HMA_Ven_Escape AUROC={auc_esc:.3f}')
