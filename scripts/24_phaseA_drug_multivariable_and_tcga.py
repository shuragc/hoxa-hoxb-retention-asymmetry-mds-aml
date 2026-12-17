import os
import warnings
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.duration.hazard_regression import PHReg

warnings.filterwarnings('ignore')

BASE = r'd:\onedrive\01-研究\2026-32 AML HOX'
RES = os.path.join(BASE, 'results')
DATA = os.path.join(BASE, 'data')

# =============================================================================
# 1. Multivariable Independence of DU-HOX Drug Vulnerabilities (BeatAML 2.0)
# =============================================================================
df = pd.read_csv(os.path.join(RES, 'phaseA_beataml2_with_key_drugs.csv'))
print(f'Loaded phaseA_beataml2_with_key_drugs: {df.shape}')

# Key genetic confounders for Venetoclax / MEK / CDK9 / HDAC / BET sensitivity
mut_covs = [c for c in ['NPM1_mut','FLT3_ITD','DNMT3A_mut','MUT_IDH1','MUT_IDH2','MUT_NRAS','MUT_KRAS','MUT_PTPN11','TP53_mut','MUT_RUNX1','MUT_ASXL1','MUT_SRSF2','KMT2A_r'] if c in df.columns]
for c in mut_covs:
    df[c] = df[c].fillna(0).astype(float)

df['Is_DU_HOX'] = (df['DU_HOX_state'] == 'DU-HOX (HOX+ Mono)').astype(float)
df['Is_Prim_HOX'] = (df['DU_HOX_state'] == 'Prim-HOX (HOX+ Prim)').astype(float)

target_drugs = [c for c in ['Venetoclax', 'Panobinostat', 'Selumetinib (AZD6244)', 'Trametinib (GSK1120212)',
                             'SNS-032 (BMS-387032)', 'AT7519', 'Flavopiridol', 'Rapamycin', 'Idelalisib', 'OTX-015', 'JQ1', 'Dasatinib', 'Cytarabine']
                if c in df.columns]

mv_drug_rows = []
print('\n=== MULTIVARIABLE OLS: DRUG AUC ~ DU_HOX + ALL 13 DRIVER MUTATIONS + ELN_ADV ===')
for dr in target_drugs:
    # Model A: Across ALL tested AML (adjusting for 13 driver mutations + ELN_Adv)
    for feat, scope_name, mask in [
        ('DU_HOX_full', 'All_AML', df[dr].notna()),
        ('DU_HOX_min', 'All_AML', df[dr].notna()),
        ('Is_DU_HOX', 'HOX_high_only (DU vs Prim)', df[dr].notna() & (df['HOX_core_z'] > 0)),
        ('HOX_AB_diff', 'All_AML', df[dr].notna()),
    ]:
        cols = [dr, feat, 'ELN_Adv'] + mut_covs
        sub = df.loc[mask, cols].dropna()
        if len(sub) < 40:
            continue
        X = sm.add_constant(sub[[feat, 'ELN_Adv'] + mut_covs])
        # drop zero variance cols
        keep = [c for c in X.columns if c == 'const' or X[c].std() > 1e-8]
        res = sm.OLS(sub[dr], X[keep]).fit()
        beta = float(res.params[feat])
        se = float(res.bse[feat])
        p = float(res.pvalues[feat])
        r2 = float(res.rsquared)
        mv_drug_rows.append({
            'Drug': dr, 'Scope': scope_name, 'Predictor': feat, 'N': len(sub),
            'Beta_adj': round(beta, 2), 'SE': round(se, 2), 'p_adj': p, 'Model_R2': round(r2, 3)
        })
        if scope_name == 'HOX_high_only (DU vs Prim)' or (feat == 'DU_HOX_full' and p < 0.05):
            print(f'  {dr:24s} | {scope_name:26s} | {feat:11s} (N={len(sub):3d}): Beta_adj={beta:+6.1f} (SE={se:4.1f}), p_adj={p:.3g}, R2={r2:.3f}')

mv_drug_df = pd.DataFrame(mv_drug_rows)
mv_drug_df.to_csv(os.path.join(RES, 'phaseA_drug_multivariable_independence.csv'), index=False)

# =============================================================================
# 2. Check Venetoclax AUC within NPM1-mut, NPM1-WT, FLT3-mut, RAS-WT subgroups!
# =============================================================================
print('\n=== VENETOCLAX RESISTANCE IN DU-HOX vs PRIM-HOX ACROSS GENETIC SUBGROUPS ===')
vdf = df.dropna(subset=['Venetoclax']).copy()
vdf_hox = vdf[vdf['HOX_core_z'] > 0].copy()
vdf_hox['RAS_mut'] = ((vdf_hox['MUT_NRAS'] > 0) | (vdf_hox['MUT_KRAS'] > 0) | (vdf_hox['MUT_PTPN11'] > 0)).astype(int)
sub_checks = [
    ('All HOX-high AML', vdf_hox),
    ('NPM1-mut HOX-high', vdf_hox[vdf_hox['NPM1_mut'] == 1]),
    ('NPM1-WT HOX-high', vdf_hox[vdf_hox['NPM1_mut'] == 0]),
    ('RAS/PTPN11-WT HOX-high', vdf_hox[vdf_hox['RAS_mut'] == 0]),
    ('IDH1/2-WT HOX-high', vdf_hox[(vdf_hox['MUT_IDH1'] == 0) & (vdf_hox['MUT_IDH2'] == 0)]),
    ('FLT3-WT HOX-high', vdf_hox[vdf_hox['FLT3_ITD'] == 0]),
    ('FLT3-mut HOX-high', vdf_hox[vdf_hox['FLT3_ITD'] == 1]),
    ('AML-MRC / Prior-MDS HOX-high', vdf_hox[vdf_hox['AML_MRC'] == 1]),
]
sub_ven_rows = []
for sname, sdf in sub_checks:
    d_du = sdf[sdf['DU_HOX_state'] == 'DU-HOX (HOX+ Mono)']['Venetoclax']
    d_pr = sdf[sdf['DU_HOX_state'] == 'Prim-HOX (HOX+ Prim)']['Venetoclax']
    if len(d_du) >= 5 and len(d_pr) >= 5:
        _, p = stats.mannwhitneyu(d_du, d_pr)
        row = {'Subgroup': sname, 'N_DU': len(d_du), 'Med_DU': round(float(d_du.median()), 1),
               'N_Prim': len(d_pr), 'Med_Prim': round(float(d_pr.median()), 1),
               'Delta_AUC': round(float(d_du.median() - d_pr.median()), 1), 'MW_p': float(p)}
        sub_ven_rows.append(row)
        print(f"  {sname:30s}: DU-HOX={row['Med_DU']:5.1f} (n={row['N_DU']:2d}) vs Prim-HOX={row['Med_Prim']:5.1f} (n={row['N_Prim']:2d}) | dAUC={row['Delta_AUC']:+6.1f} | p={p:.3g}")
pd.DataFrame(sub_ven_rows).to_csv(os.path.join(RES, 'phaseA_venetoclax_du_hox_subgroups.csv'), index=False)

# =============================================================================
# 3. Complete BeatAML2 InitDx Multivariable Cox for Prim-HOX vs DU-HOX + CR
# =============================================================================
ba_dx = pd.read_csv(os.path.join(RES, 'beataml2_initdx_enriched.csv'))
# Re-add DU-HOX state onto ba_dx identically
def zcol_s(s):
    x = pd.to_numeric(s, errors='coerce')
    return (x - x.mean()) / (x.std() if x.std() > 0 else 1.0)
hox_core_g = ['HOXA7_log','HOXA9_log','HOXA10_log','HOXB2_log','HOXB3_log','HOXB6_log']
ba_dx['HOX_core_z'] = zcol_s(pd.DataFrame({g: zcol_s(ba_dx[g]) for g in hox_core_g}).mean(axis=1))
mono_z = zcol_s(pd.DataFrame({g: zcol_s(ba_dx[g]) for g in ['CD14','LYZ','VCAN','S100A8','S100A9']}).mean(axis=1))
prim_z = zcol_s(pd.DataFrame({g: zcol_s(ba_dx[g]) for g in ['CD34','PROM1','ADGRG1','HLF','MECOM']}).mean(axis=1))
ba_dx['Mono_vs_Prim_expr'] = zcol_s(mono_z - prim_z)
ba_dx['Is_Prim_HOX'] = ((ba_dx['HOX_core_z'] > 0) & (ba_dx['Mono_vs_Prim_expr'] <= 0)).astype(float)
ba_dx['Is_DU_HOX'] = ((ba_dx['HOX_core_z'] > 0) & (ba_dx['Mono_vs_Prim_expr'] > 0)).astype(float)

# Check CR failure in Prim-HOX vs DU-HOX and in NPM1-WT HOXA+HOXB+ adjusting for CBF/APL/CEBPA + ELN + Age!
sub_cr = ba_dx[['CR_bin', 'Is_Prim_HOX', 'Is_DU_HOX', 'HOXA9_z_std', 'Age_10y', 'ELN_Int', 'ELN_Adv', 'NPM1_mut', 'TP53_mut', 'CBF_AML', 'APL', 'CEBPA_mut']].dropna()
print(f'\n=== MULTIVARIABLE LOGISTIC REGRESSION FOR INDUCTION CR (N={len(sub_cr)}) ===')
for name, df_c, preds in [
    ('All_InitDx: Prim_HOX vs rest (adj Age+ELN+NPM1+TP53)', sub_cr, ['Is_Prim_HOX', 'Age_10y', 'ELN_Int', 'ELN_Adv', 'NPM1_mut', 'TP53_mut']),
    ('HOX-high only: Prim_HOX vs DU_HOX (adj Age+ELN+NPM1+TP53)', sub_cr[(sub_cr['Is_Prim_HOX']==1)|(sub_cr['Is_DU_HOX']==1)], ['Is_Prim_HOX', 'Age_10y', 'ELN_Int', 'ELN_Adv', 'NPM1_mut', 'TP53_mut']),
    ('NPM1-WT: HOXA9 (adj Age+ELN+TP53+CBF+APL+CEBPA)', sub_cr[sub_cr['NPM1_mut']==0], ['HOXA9_z_std', 'Age_10y', 'ELN_Int', 'ELN_Adv', 'TP53_mut']),
    ('NPM1-WT non-CBF/APL/CEBPA: HOXA9 (adj Age+ELN_Adv+TP53)', sub_cr[(sub_cr['NPM1_mut']==0)&(sub_cr['CBF_AML']==0)&(sub_cr['APL']==0)&(sub_cr['CEBPA_mut']==0)], ['HOXA9_z_std', 'Age_10y', 'ELN_Adv', 'TP53_mut']),
]:
    X = sm.add_constant(df_c[preds])
    m = sm.Logit(df_c['CR_bin'], X).fit(disp=0)
    p0 = preds[0]
    print(f'  {name:58s} (N={len(df_c):3d}): {p0:12s} OR={np.exp(m.params[p0]):.3f}, p={m.pvalues[p0]:.4g}')

# =============================================================================
# 4. TCGA-LAML Multivariable Cox (fixing cytogenetic risk mapping!)
# =============================================================================
tcga = pd.read_csv(os.path.join(RES, 'tcga_laml_processed.csv'))
print('\nTCGA CYTOGENETIC_ABNORMALITY_TYPE counts:', tcga['CYTOGENETIC_ABNORMALITY_TYPE'].fillna('NA').value_counts().head(12).to_dict())
cyto = tcga['CYTOGENETIC_ABNORMALITY_TYPE'].fillna('').astype(str)
tcga['Age_10y'] = pd.to_numeric(tcga['AGE'], errors='coerce') / 10.0
tcga['CBF_APL'] = cyto.str.contains('t\(8;21\)|inv\(16\)|t\(15;17\)|PML|RUNX1|CBFB', case=False).astype(int)
tcga['Complex_HighRisk'] = cyto.str.contains('Complex|-7|-5|del\(5|del\(7|inv\(3\)|11q23|MLL|KMT2A', case=False).astype(int)
tcga['NPM1_mut'] = tcga['MUT_NPM1'].fillna(0).astype(int)
tcga['TP53_mut'] = tcga['MUT_TP53'].fillna(0).astype(int)
tcga['CEBPA_mut'] = tcga['MUT_CEBPA'].fillna(0).astype(int)
tcga['HOXA9_std'] = zcol_s(tcga['HOXA9_z'])
tcga['HOXA_std'] = zcol_s(tcga['HOXA_score'])

print('\n=== TCGA-LAML STEPWISE & MULTIVARIABLE COX (N=149) ===')
for lbl, mask, preds in [
    ('TCGA All: HOXA9 Uni', tcga['OS_months'] > 0, ['HOXA9_std']),
    ('TCGA All: HOXA9 + Age + NPM1', tcga['OS_months'] > 0, ['HOXA9_std', 'Age_10y', 'NPM1_mut']),
    ('TCGA All: HOXA9 + Age + NPM1 + CBF_APL + CEBPA + Complex + TP53', tcga['OS_months'] > 0, ['HOXA9_std', 'Age_10y', 'NPM1_mut', 'CBF_APL', 'CEBPA_mut', 'Complex_HighRisk', 'TP53_mut']),
    ('TCGA NPM1-WT: HOXA9 Uni', (tcga['OS_months'] > 0) & (tcga['NPM1_mut'] == 0), ['HOXA9_std']),
    ('TCGA NPM1-WT: HOXA9 + Age + CBF_APL + CEBPA + Complex + TP53', (tcga['OS_months'] > 0) & (tcga['NPM1_mut'] == 0), ['HOXA9_std', 'Age_10y', 'CBF_APL', 'CEBPA_mut', 'Complex_HighRisk', 'TP53_mut']),
]:
    sub = tcga.loc[mask, ['OS_months', 'OS_event'] + preds].dropna()
    sub = sub[sub['OS_months'] > 0]
    res = PHReg(sub['OS_months'].values, sub[preds].values, status=sub['OS_event'].values).fit()
    print(f'  {lbl:64s} (N={len(sub):3d}): HOXA9 HR={np.exp(res.params[0]):.3f}, p={res.pvalues[0]:.4g}')
