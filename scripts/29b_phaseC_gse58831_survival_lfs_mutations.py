import os
import warnings
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.duration.hazard_regression import PHReg
import statsmodels.api as sm

warnings.filterwarnings('ignore')

BASE = r'd:\onedrive\01-研究\2026-32 AML HOX'
RES = os.path.join(BASE, 'results')

m = pd.read_csv(os.path.join(RES, 'phaseC_gse58831_merged_clinical.csv'))
mds = m[m['Type'] == 'MDS'].copy()
ctrl = m[m['Type'] != 'MDS'].copy()
print(f'GSE58831 merged: Total={len(m)}, MDS={len(mds)}, Controls={len(ctrl)}')

# Rename typo column for clarity
if 'Absoulte_neutrophile_count' in mds.columns:
    mds['ANC'] = pd.to_numeric(mds['Absoulte_neutrophile_count'], errors='coerce')
mds['HB'] = pd.to_numeric(mds['Haemoglobin'], errors='coerce')
mds['PLT'] = pd.to_numeric(mds['Platelet_count'], errors='coerce')
mds['BM_BLASTS'] = pd.to_numeric(mds['BM_blasts_pct'], errors='coerce')
mds['AGE'] = pd.to_numeric(mds['Age'], errors='coerce')
mds['IPSS_num'] = pd.to_numeric(mds['ipss'], errors='coerce')
mds['OS_months'] = pd.to_numeric(mds['Survival_days'], errors='coerce') / 30.4375
mds['OS_event'] = pd.to_numeric(mds['Status'], errors='coerce')
mds['AML_months'] = pd.to_numeric(mds['AML_progression_days'], errors='coerce') / 30.4375
mds['AML_event'] = pd.to_numeric(mds['AML_status'], errors='coerce')
mds['TD'] = pd.to_numeric(mds['Transfusion_dep'], errors='coerce')
mds['PB_cyto'] = pd.to_numeric(mds['PB_cytopenia'], errors='coerce')

# Standardize HOX features inside MDS
hox_cols = [c for c in ['HOXA_score','HOXB_score','HOX_AB_diff','HOXA3','HOXA5','HOXA7','HOXA9','HOXA10','HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','MEIS1','PBX3','HLF','MECOM','BCL2','MCL1','CDA','SAMHD1','KLF1','GATA1','HBB'] if c in mds.columns]
for c in hox_cols:
    x = pd.to_numeric(mds[c], errors='coerce')
    mds[c + '_z'] = (x - x.mean()) / (x.std() if x.std() > 0 else 1.0)

# 1. Partial OLS for ALL 3 Cytopenias (HB, logPLT, logANC) + Transfusion Dependence adjusting for BM_BLASTS + AGE + del(5q)!
print('\n=== 1. MDS CYTOPENIAS (HB, logPLT, logANC, PB_cytopenia, Transfusion_dep) ~ HOX ===')
cyto_rows = []
for y_name, y_col, is_log in [('Hemoglobin', 'HB', False), ('Platelets_log', 'PLT', True), ('ANC_log', 'ANC', True), ('PB_cytopenia_n', 'PB_cyto', False)]:
    for hf in ['HOXA_score','HOXB_score','HOX_AB_diff','HOXA3','HOXA7','HOXA9','HOXA10','HOXB2','HOXB3','HOXB6','MEIS1','HLF','MCL1']:
        if hf not in mds.columns: continue
        y_raw = mds[y_col]
        x_raw = pd.to_numeric(mds[hf], errors='coerce')
        val = y_raw.notna() & x_raw.notna()
        r_uni, p_uni = stats.spearmanr(x_raw[val], y_raw[val]) if val.sum() >= 30 else (np.nan, np.nan)
        # Adjusted for BM_BLASTS + AGE (+ del5q for Plt!)
        sub = pd.DataFrame({
            'Y': np.log1p(np.maximum(y_raw, 0)) if is_log else y_raw,
            'X': mds[hf + '_z'],
            'Blast': mds['BM_BLASTS'],
            'Age': mds['AGE'],
            'del5q': pd.to_numeric(mds['del(5q)'], errors='coerce').fillna(0),
        }).dropna()
        if len(sub) >= 40:
            res = sm.OLS(sub['Y'], sm.add_constant(sub[['X', 'Blast', 'Age', 'del5q']])).fit()
            b_adj, p_adj = float(res.params['X']), float(res.pvalues['X'])
        else:
            b_adj, p_adj = np.nan, np.nan
        cyto_rows.append({
            'Outcome': y_name, 'Feature': hf, 'N_uni': int(val.sum()), 'rho_uni': round(float(r_uni), 3), 'p_uni': float(p_uni),
            'N_adj': len(sub), 'Beta_adj_BlastAgeDel5q': round(b_adj, 3), 'p_adj': p_adj
        })
cyto_df = pd.DataFrame(cyto_rows)
cyto_df.to_csv(os.path.join(RES, 'phaseC_gse58831_cytopenias_adjusted.csv'), index=False)
print(cyto_df[(cyto_df['p_uni'] < 0.05) | (cyto_df['p_adj'] < 0.05)].sort_values(['Outcome', 'p_uni']).to_string(index=False))

# Transfusion dependence check
td_sub = mds.dropna(subset=['TD'])
print(f'\nTransfusion dependence counts (N={len(td_sub)}):', td_sub['TD'].value_counts().to_dict())
for hf in ['HOXA_score','HOXB_score','HOXA9','HOXB2','HOXB6','HLF','MEIS1','GATA1','KLF1']:
    v1 = td_sub[td_sub['TD'] == 1][hf].dropna()
    v0 = td_sub[td_sub['TD'] == 0][hf].dropna()
    if len(v1) >= 10 and len(v0) >= 10:
        _, p = stats.mannwhitneyu(v1, v0)
        if p < 0.15:
            print(f'  TD=1 (n={len(v1)}) vs TD=0 (n={len(v0)}) | {hf:12s}: {v1.median():.2f} vs {v0.median():.2f} (p={p:.4g})')

# 2. MDS Overall Survival (OS) & AML Transformation (LFS) — Univariable & Multivariable Cox!
print('\n=== 2. MDS OVERALL SURVIVAL (OS) & AML TRANSFORMATION (LFS) COX REGRESSION ===')
surv_rows = []
for endp, tcol, ecol in [('MDS_OS', 'OS_months', 'OS_event'), ('MDS_AML_Transformation', 'AML_months', 'AML_event')]:
    sub_all = mds.dropna(subset=[tcol, ecol]).copy()
    sub_all = sub_all[sub_all[tcol] > 0]
    print(f'\n--- {endp}: N={len(sub_all)}, Events={int(sub_all[ecol].sum())} ---')
    for hf in ['HOXA_score','HOXB_score','HOX_AB_diff','HOXA3','HOXA7','HOXA9','HOXA10','HOXB2','HOXB3','HOXB5','HOXB6','MEIS1','PBX3','HLF','MECOM','MCL1','BCL2','KLF1','GATA1']:
        if hf + '_z' not in sub_all.columns: continue
        # Univariable
        s_u = sub_all[[tcol, ecol, hf + '_z']].dropna()
        ru = PHReg(s_u[tcol].values, s_u[[hf + '_z']].values, status=s_u[ecol].values).fit()
        hr_u, p_u = float(np.exp(ru.params[0])), float(ru.pvalues[0])

        # Multivariable adj Age + IPSS
        s_m1 = sub_all[[tcol, ecol, hf + '_z', 'AGE', 'IPSS_num']].dropna()
        if len(s_m1) >= 50 and s_m1[ecol].sum() >= 10:
            rm1 = PHReg(s_m1[tcol].values, s_m1[[hf + '_z', 'AGE', 'IPSS_num']].values, status=s_m1[ecol].values).fit()
            hr_m1, p_m1 = float(np.exp(rm1.params[0])), float(rm1.pvalues[0])
        else:
            hr_m1, p_m1 = np.nan, np.nan

        # Multivariable adj Age + BM_BLASTS + HB + PLT_log + TP53 + RUNX1 + ASXL1 + SF3B1
        sub_all['PLT_log'] = np.log1p(np.maximum(sub_all['PLT'], 0))
        mv_cols = [hf + '_z', 'AGE', 'BM_BLASTS', 'HB', 'PLT_log', 'TP53', 'RUNX1', 'ASXL1', 'SF3B1']
        s_m2 = sub_all[[tcol, ecol] + mv_cols].dropna()
        if len(s_m2) >= 50 and s_m2[ecol].sum() >= 10:
            X2 = s_m2[mv_cols].values.astype(float)
            rm2 = PHReg(s_m2[tcol].values, X2, status=s_m2[ecol].values).fit()
            hr_m2, p_m2 = float(np.exp(rm2.params[0])), float(rm2.pvalues[0])
        else:
            hr_m2, p_m2 = np.nan, np.nan

        surv_rows.append({
            'Endpoint': endp, 'Feature': hf, 'N_uni': len(s_u), 'Ev_uni': int(s_u[ecol].sum()),
            'HR_uni': round(hr_u, 3), 'p_uni': p_u,
            'N_adjIPSS': len(s_m1), 'HR_adjIPSS': round(hr_m1, 3) if np.isfinite(hr_m1) else np.nan, 'p_adjIPSS': p_m1,
            'N_adjFull': len(s_m2), 'HR_adjFull': round(hr_m2, 3) if np.isfinite(hr_m2) else np.nan, 'p_adjFull': p_m2,
        })
        if p_u < 0.08 or p_m1 < 0.08 or p_m2 < 0.08 or hf in ['HOXA_score','HOXB_score','HOXA9','HOXB2','HLF']:
            print(f'  {hf:12s}: Uni HR={hr_u:.3f} (p={p_u:.3g}) | Adj Age+IPSS HR={hr_m1:.3f} (p={p_m1:.3g}) | Adj Full+Mut HR={hr_m2:.3f} (p={p_m2:.3g})')

surv_df = pd.DataFrame(surv_rows)
surv_df.to_csv(os.path.join(RES, 'phaseC_gse58831_mds_survival_lfs_cox.csv'), index=False)

# 3. MDS Driver Mutations & Karyotypes vs HOXA / HOXB / HOXB2 / HOXA9 / HLF!
print('\n=== 3. MDS DRIVER MUTATIONS & KARYOTYPES vs HOXA, HOXB, HOXB2, HOXA9, HLF ===')
mut_list = ['SF3B1','TET2','SRSF2','ASXL1','DNMT3A','RUNX1','U2AF1','TP53','EZH2','IDH2','STAG2','ZRSR2','CBL','BCOR','NRAS','del(5q)','-7/del(7q)','tri(8)','complex']
mut_rows = []
for g in mut_list:
    if g not in mds.columns: continue
    s = pd.to_numeric(mds[g], errors='coerce')
    m1 = mds[s == 1]
    m0 = mds[s == 0]
    if len(m1) < 5: continue
    rec = {'Lesion': g, 'N_mut': len(m1), 'N_wt': len(m0)}
    for hf in ['HOXA_score','HOXB_score','HOX_AB_diff','HOXA9','HOXB2','HOXB6','MEIS1','HLF']:
        if hf in mds.columns:
            _, p = stats.mannwhitneyu(m1[hf].dropna(), m0[hf].dropna())
            rec[f'd_{hf}'] = round(float(m1[hf].median() - m0[hf].median()), 3)
            rec[f'p_{hf}'] = float(p)
    mut_rows.append(rec)
mut_df = pd.DataFrame(mut_rows)
mut_df.to_csv(os.path.join(RES, 'phaseC_gse58831_mds_mutations_hox.csv'), index=False)
for _, r in mut_df.iterrows():
    sigs = []
    for hf in ['HOXA_score','HOXB_score','HOXA9','HOXB2','HLF']:
        if r[f'p_{hf}'] < 0.05:
            sigs.append(f'{hf}:{r[f"d_{hf}"]:+.2f}(p={r[f"p_{hf}"]:.2g})')
    if sigs:
        print(f"  {r['Lesion']:12s} (n={int(r['N_mut']):2d}): " + ' | '.join(sigs))
