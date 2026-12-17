import os
import warnings
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score
import statsmodels.api as sm
from statsmodels.duration.hazard_regression import PHReg

warnings.filterwarnings('ignore')

BASE = r'd:\onedrive\01-研究\2026-32 AML HOX'
RES = os.path.join(BASE, 'results')

ba = pd.read_csv(os.path.join(RES, 'phaseA_beataml2_with_key_drugs.csv'))
fin = pd.read_csv(os.path.join(RES, 'phaseD_finland_venhma_74_merged.csv'))

# -----------------------------------------------------------------------------
# 1. BeatAML 2.0: Head-to-head Venetoclax AUROC & rho comparison
# -----------------------------------------------------------------------------
ven = ba.dropna(subset=['Venetoclax', 'Monocyte-like', 'Promono-like', 'HSC-like', 'DU_HOX_full', 'HMA_Ven_Escape_z']).copy()
# Binary Venetoclax resistance: AUC > median (standard BeatAML binary split) & top-tertile vs bottom-tertile
med_ven = ven['Venetoclax'].median()
ven['Ven_Res_med'] = (ven['Venetoclax'] > med_ven).astype(int)
ven['VG_Mono_Promono'] = 0.5 * (ven['Monocyte-like'] + ven['Promono-like'])
ven['BCL2_MCL1_diff'] = ven['MCL1'] - ven['BCL2']

print(f'=== BEATAML 2.0 HEAD-TO-HEAD VENETOCLAX BENCHMARK (Complete VG+Drug N={len(ven)}, HOX-high N={(ven["HOX_core_z"]>0).sum()}) ===')
h2h_rows = []
for feat, lbl in [
    ('HMA_Ven_Escape_z', 'HMA_Ven_Escape (MCL1+CDA+SAMHD1-BCL2)'),
    ('DU_HOX_full', 'DU_HOX_full (scRNA+Mech)'),
    ('DU_HOX_min', 'DU_HOX_min (10-gene)'),
    ('VG_Mono_vs_Prim', 'van Galen Mono+ProMono vs HSC+Prog'),
    ('Monocyte-like', 'van Galen Monocyte-like'),
    ('Promono-like', 'van Galen Promono-like'),
    ('VG_Mono_Promono', 'van Galen Mono+Promono mean'),
    ('BCL2_MCL1_diff', 'MCL1 - BCL2'),
    ('HOXA9_z', 'Bulk HOXA9'),
]:
    sub_all = ven.dropna(subset=[feat])
    r_all, p_all = stats.spearmanr(sub_all[feat], sub_all['Venetoclax'])
    auc_all = roc_auc_score(sub_all['Ven_Res_med'], sub_all[feat])
    sub_hh = sub_all[sub_all['HOX_core_z'] > 0]
    r_hh, p_hh = stats.spearmanr(sub_hh[feat], sub_hh['Venetoclax'])
    auc_hh = roc_auc_score(sub_hh['Ven_Res_med'], sub_hh[feat])
    h2h_rows.append({
        'Benchmark': 'Head_to_Head_Venetoclax',
        'Feature': lbl,
        'N_All': len(sub_all), 'Rho_All': round(r_all, 3), 'p_All': p_all, 'AUROC_All': round(auc_all, 3),
        'N_HOXhigh': len(sub_hh), 'Rho_HOXhigh': round(r_hh, 3), 'p_HOXhigh': p_hh, 'AUROC_HOXhigh': round(auc_hh, 3),
    })
h2h_df = pd.DataFrame(h2h_rows)
print(h2h_df[['Feature', 'Rho_All', 'AUROC_All', 'Rho_HOXhigh', 'AUROC_HOXhigh']].to_string(index=False))

# -----------------------------------------------------------------------------
# 2. BeatAML 2.0: Multivariable OLS adjusting for VG Monocyte-like + Promono-like + HSC-like + 13 Mutations + ELN2017
# -----------------------------------------------------------------------------
mut_cols = ['MUT_NPM1', 'FLT3_ITD', 'MUT_DNMT3A', 'MUT_TP53', 'MUT_NRAS', 'MUT_KRAS',
            'MUT_PTPN11', 'MUT_IDH1', 'MUT_IDH2', 'MUT_RUNX1', 'MUT_ASXL1', 'MUT_SRSF2',
            'KMT2A_r', 'ELN_Int', 'ELN_Adv']
vg_cols = ['Monocyte-like', 'Promono-like', 'HSC-like']

key_drugs = [
    'Venetoclax', 'Panobinostat', 'Selumetinib (AZD6244)', 'Trametinib (GSK1120212)',
    'SNS-032 (BMS-387032)', 'AT7519', 'Flavopiridol', 'Idelalisib', 'Dasatinib'
]

print('\n=== BEATAML 2.0 MV OLS ADJUSTED FOR VG HIERARCHY (Mono+ProMono+HSC) + 13 MUTATIONS + ELN2017 ===')
mv_rows = []
for drug in key_drugs:
    for scope, pred in [
        ('All_AML', 'DU_HOX_full'),
        ('All_AML', 'HMA_Ven_Escape_z'),
        ('HOX_high', 'DU_HOX_full'),
        ('HOX_high', 'HMA_Ven_Escape_z'),
    ]:
        df_m = ba.copy()
        if scope == 'HOX_high':
            df_m = df_m[df_m['HOX_core_z'] > 0].copy()
        req = [drug, pred] + vg_cols + mut_cols
        df_m = df_m.dropna(subset=req).copy()
        if len(df_m) < 50:
            continue
        # Standardize continuous predictors for comparable beta
        X = df_m[[pred] + vg_cols + mut_cols].copy()
        for c in [pred] + vg_cols:
            X[c] = (X[c] - X[c].mean()) / X[c].std()
        X = sm.add_constant(X)
        y = df_m[drug].values
        fit_full = sm.OLS(y, X).fit()
        # Base model WITHOUT pred (only VG + 13 muts + ELN)
        X_base = X.drop(columns=[pred])
        fit_base = sm.OLS(y, X_base).fit()
        dR2 = fit_full.rsquared - fit_base.rsquared
        mv_rows.append({
            'Drug': drug, 'Scope': scope, 'Predictor': pred, 'N': len(df_m),
            'Beta_adj_VG_Mut_ELN': round(fit_full.params[pred], 2),
            'SE': round(fit_full.bse[pred], 2),
            'p_adj_VG_Mut_ELN': fit_full.pvalues[pred],
            'R2_Base_VG_Mut_ELN': round(fit_base.rsquared, 3),
            'R2_Full': round(fit_full.rsquared, 3),
            'Delta_R2': round(dR2, 3),
            'Mono_like_Beta': round(fit_full.params['Monocyte-like'], 2),
            'Mono_like_p': fit_full.pvalues['Monocyte-like'],
        })
mv_df = pd.DataFrame(mv_rows)
print(mv_df[mv_df['Scope'] == 'HOX_high'][['Drug', 'Predictor', 'N', 'Beta_adj_VG_Mut_ELN', 'p_adj_VG_Mut_ELN', 'R2_Base_VG_Mut_ELN', 'R2_Full', 'Delta_R2']].to_string(index=False))
print('\nAll_AML Venetoclax & Top Rescue:')
print(mv_df[mv_df['Scope'] == 'All_AML'][['Drug', 'Predictor', 'N', 'Beta_adj_VG_Mut_ELN', 'p_adj_VG_Mut_ELN', 'R2_Base_VG_Mut_ELN', 'R2_Full', 'Delta_R2']].to_string(index=False))

# -----------------------------------------------------------------------------
# 3. Finland_VENHMA (N=74): Joint Multivariable OS Cox & C-index comparison
# -----------------------------------------------------------------------------
print('\n=== FINLAND VEN+HMA (N=74, 50 deaths) JOINT MULTIVARIABLE COX & C-INDEX ===')
def calc_cindex(times, events, risk):
    num, den = 0.0, 0.0
    n = len(times)
    for i in range(n):
        if events[i] != 1:
            continue
        for j in range(n):
            if times[j] > times[i]:
                den += 1.0
                if risk[i] > risk[j]:
                    num += 1.0
                elif risk[i] == risk[j]:
                    num += 0.5
    return num / den if den > 0 else np.nan

fin_c = fin.dropna(subset=['OS_mo', 'OS_ev', 'TP53_bin', 'HR_kar', 'NPM1_bin', 'SAMHD1', 'BCL2L1', 'BCL2', 'HLF']).copy()
for c in ['SAMHD1', 'BCL2L1', 'BCL2', 'HLF']:
    fin_c[c + '_z'] = (fin_c[c] - fin_c[c].mean()) / fin_c[c].std()

models = [
    ('Clinical_Base (TP53+HRkar+NPM1)', ['TP53_bin', 'HR_kar', 'NPM1_bin']),
    ('Base + SAMHD1', ['TP53_bin', 'HR_kar', 'NPM1_bin', 'SAMHD1_z']),
    ('Base + SAMHD1 + BCL2L1', ['TP53_bin', 'HR_kar', 'NPM1_bin', 'SAMHD1_z', 'BCL2L1_z']),
    ('Base + SAMHD1 + BCL2L1 + BCL2', ['TP53_bin', 'HR_kar', 'NPM1_bin', 'SAMHD1_z', 'BCL2L1_z', 'BCL2_z']),
]
fin_rows = []
for mname, cols in models:
    res = PHReg(fin_c['OS_mo'].values, fin_c[cols].values, status=fin_c['OS_ev'].values).fit()
    lp = fin_c[cols].values @ res.params
    ci = calc_cindex(fin_c['OS_mo'].values, fin_c['OS_ev'].values, lp)
    ll = res.llf
    print(f'\nModel: {mname} | N={len(fin_c)}, Ev={int(fin_c["OS_ev"].sum())}, C-index={ci:.4f}, LogLik={ll:.2f}')
    for cname, b, p in zip(cols, res.params, res.pvalues):
        print(f'   {cname:12s}: HR={np.exp(b):.3f}, p={p:.4f}')
        fin_rows.append({'Model': mname, 'C_index': round(ci, 4), 'LogLik': round(ll, 2), 'Term': cname, 'HR': round(np.exp(b), 3), 'p_value': p})

# Likelihood ratio test: Base vs Base+SAMHD1 and Base vs Base+SAMHD1+BCL2L1+BCL2
ll_base = [r['LogLik'] for r in fin_rows if r['Model'] == 'Clinical_Base (TP53+HRkar+NPM1)'][0]
ll_sam = [r['LogLik'] for r in fin_rows if r['Model'] == 'Base + SAMHD1'][0]
ll_full = [r['LogLik'] for r in fin_rows if r['Model'] == 'Base + SAMHD1 + BCL2L1 + BCL2'][0]
print(f'\nLRT Base vs Base+SAMHD1: chi2={2*(ll_sam-ll_base):.2f}, p={stats.chi2.sf(2*(ll_sam-ll_base), 1):.4f}')
print(f'LRT Base vs Base+SAMHD1+BCL2L1+BCL2: chi2={2*(ll_full-ll_base):.2f}, p={stats.chi2.sf(2*(ll_full-ll_base), 3):.4f}')

h2h_df.to_csv(os.path.join(RES, 'haematologica_venetoclax_head2head.csv'), index=False)
mv_df.to_csv(os.path.join(RES, 'haematologica_vg_mono_adjusted_drugs.csv'), index=False)
pd.DataFrame(fin_rows).to_csv(os.path.join(RES, 'haematologica_finland_joint_cox_cindex.csv'), index=False)
print('\nSAVED Haematologica reviewer sensitivity audit CSVs!')
