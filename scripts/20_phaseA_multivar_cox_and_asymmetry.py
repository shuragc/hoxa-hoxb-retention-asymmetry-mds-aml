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
DATA = os.path.join(BASE, 'data')

# =============================================================================
# 1. Load BeatAML 2.0 (initdx + unique) & TCGA-LAML + van Galen deconvolution
# =============================================================================
ba = pd.read_csv(os.path.join(RES, 'beataml2_processed_initdx.csv'))
ba_all = pd.read_csv(os.path.join(RES, 'beataml2_processed_unique.csv'))
tcga = pd.read_csv(os.path.join(RES, 'tcga_laml_processed.csv'))
vg = pd.read_excel(os.path.join(DATA, 'beataml', 'beataml2_manuscript_vg_cts.xlsx'))

print(f'BeatAML2 initdx: {ba.shape}, unique: {ba_all.shape}, TCGA: {tcga.shape}, vg_cts: {vg.shape}')
print('vg_cts cols:', list(vg.columns))

# Merge vg_cts onto ba and ba_all
vg_id_col = vg.columns[0]
for df in [ba, ba_all]:
    # match on ba_key or dbgap_rnaseq_sample or sampleId
    key_match = None
    vg_ids = set(vg[vg_id_col].astype(str))
    for cand in ['dbgap_rnaseq_sample', 'ba_key', 'sampleId']:
        if cand in df.columns:
            n_m = df[cand].astype(str).isin(vg_ids).sum()
            if n_m > 100:
                key_match = cand
                break
    print(f'  Matching vg_cts on {key_match}: {df[key_match].astype(str).isin(vg_ids).sum()} matches')

ba = ba.merge(vg, left_on='dbgap_rnaseq_sample', right_on=vg_id_col, how='left')
ba_all = ba_all.merge(vg, left_on='dbgap_rnaseq_sample', right_on=vg_id_col, how='left')

# =============================================================================
# 2. Construct clean clinical, molecular, and treatment covariates in BeatAML2
# =============================================================================
def prep_beataml_covariates(df):
    d = df.copy()
    # Fusions & cytogenetics
    fus = d['consensusAMLFusions'].fillna('').astype(str)
    kar = d['karyotype'].fillna('').astype(str)
    d['KMT2A_r'] = (fus.str.contains('KMT2A|MLL', case=False) | kar.str.contains('11q23', case=False)).astype(int)
    d['CBF_AML'] = (fus.str.contains('RUNX1-RUNX1T1|CBFB-MYH11', case=False)).astype(int)
    d['APL'] = fus.str.contains('PML-RARA', case=False).astype(int)
    d['MECOM_r'] = (fus.str.contains('MECOM|EVI1|GATA2-MECOM', case=False) | kar.str.contains('inv\(3\)|t\(3;3\)', case=False)).astype(int)

    # ELN2017 dummy coding
    eln = d['ELN2017'].fillna('Unknown').astype(str)
    d['ELN_Fav'] = eln.str.contains('Favorable', case=False).astype(int)
    d['ELN_Int'] = eln.str.contains('Intermediate', case=False).astype(int)
    d['ELN_Adv'] = eln.str.contains('Adverse', case=False).astype(int)
    d['ELN_known'] = (d['ELN_Fav'] + d['ELN_Int'] + d['ELN_Adv']) > 0
    d['ELN_cat'] = np.where(d['ELN_Fav']==1, 'Favorable',
                   np.where(d['ELN_Int']==1, 'Intermediate',
                   np.where(d['ELN_Adv']==1, 'Adverse', 'Unknown')))

    # Prior MDS / Secondary / AML-MRC
    dx = d['specificDxAtAcquisition'].fillna('').astype(str)
    d['PriorMDS_bin'] = (d['priorMDS'].astype(str).str.lower().isin(['y', 'yes', 'true', '1'])).astype(int)
    d['AML_MRC'] = (dx.str.contains('myelodysplasia', case=False) | (d['PriorMDS_bin'] == 1) |
                    (d['isTransformed'].astype(str).str.lower().isin(['y', 'yes', 'true', '1']))).astype(int)
    d['DeNovo_bin'] = (d['isDenovo'].astype(str).str.lower().isin(['y', 'yes', 'true', '1'])).astype(int)

    # MDS-related mutation group (ELN2022 myelodysplasia-related genes)
    mds_muts = [c for c in ['MUT_ASXL1','MUT_BCOR','MUT_EZH2','MUT_RUNX1','MUT_SF3B1','MUT_SRSF2','MUT_STAG2','MUT_U2AF1','MUT_ZRSR2'] if c in d.columns]
    d['MUT_MDS_rel'] = (d[mds_muts].fillna(0).sum(axis=1) > 0).astype(int)

    # FLT3-ITD
    d['FLT3_ITD'] = (d['FLT3-ITD'].astype(str).str.lower().str.contains('pos|yes|true|1') | (d['MUT_FLT3'].fillna(0) > 0)).astype(int)
    d['NPM1_mut'] = (d['MUT_NPM1'].fillna(0) > 0).astype(int)
    d['TP53_mut'] = (d['MUT_TP53'].fillna(0) > 0).astype(int)
    d['CEBPA_mut'] = (d['MUT_CEBPA'].fillna(0) > 0).astype(int)
    d['DNMT3A_mut'] = (d['MUT_DNMT3A'].fillna(0) > 0).astype(int)

    # Lab transforms
    d['Age_10y'] = pd.to_numeric(d['ageAtDiagnosis_num'], errors='coerce') / 10.0
    d['log_WBC'] = np.log1p(pd.to_numeric(d['wbcCount_num'], errors='coerce'))
    d['BM_blasts_10'] = pd.to_numeric(d['%.Blasts.in.BM_num'], errors='coerce') / 10.0

    # Treatment classification (Induction / Current / Cumulative)
    tx_ind = d['typeInductionTx'].fillna('').astype(str)
    reg_cur = d['currentRegimen'].fillna('').astype(str)
    reg_cum = d['cumulativeTreatmentRegimens'].fillna('').astype(str)
    tx_all = (reg_cur + ' | ' + reg_cum).str.lower()

    has_hma = tx_all.str.contains('azacitidine|decitabine|guadecitabine', regex=True)
    has_ven = tx_all.str.contains('venetoclax', regex=True)
    is_std_ind = tx_ind.str.contains('Standard Chemotherapy', case=False)

    # Frontline / primary treatment assignment for induction response & OS
    reg_cur_l = reg_cur.str.lower()
    cur_hma = reg_cur_l.str.contains('azacitidine|decitabine|guadecitabine', regex=True)
    cur_ven = reg_cur_l.str.contains('venetoclax', regex=True)
    d['Tx_Group'] = np.where(cur_hma & cur_ven, 'HMA+Ven',
                    np.where(cur_hma & ~cur_ven, 'HMA_only',
                    np.where(is_std_ind, 'Intensive_Chemo',
                    np.where(has_hma & has_ven, 'HMA+Ven',
                    np.where(has_hma, 'HMA_only', 'Other_or_Unknown')))))
    d['Ever_HMA'] = has_hma.astype(int)
    d['Ever_HMA_Ven'] = (has_hma & has_ven).astype(int)

    # Induction response binary (Complete Response vs Refractory/Non-CR)
    resp = d['responseToInductionTx'].fillna('').astype(str)
    d['CR_bin'] = np.where(resp.str.contains('Complete Response', case=False), 1.0,
                  np.where(resp.str.contains('Refractory', case=False), 0.0, np.nan))

    # HOX decoupling indicators
    d['HOX_decoupled'] = d['HOX_subtype'].isin(['HOXA+HOXB-', 'HOXA-HOXB+']).astype(int)
    d['HOX_AposBneg'] = (d['HOX_subtype'] == 'HOXA+HOXB-').astype(int)
    d['HOX_AnegBpos'] = (d['HOX_subtype'] == 'HOXA-HOXB+').astype(int)
    d['HOX_AposBpos'] = (d['HOX_subtype'] == 'HOXA+HOXB+').astype(int)
    d['HOX_abs_asym'] = d['HOX_AB_diff'].abs()

    # Standardized z-scores of key continuous features
    for col in ['HOXA_score', 'HOXB_score', 'HOX_AB_diff', 'HOXA9_z', 'HOXA7_z', 'HOXA10_z', 'HOXB2_z', 'HOXB6_z', 'HOX_abs_asym']:
        if col in d.columns:
            mu, sd = d[col].mean(), d[col].std()
            d[col + '_std'] = (d[col] - mu) / sd if sd > 0 else 0.0
    return d

ba = prep_beataml_covariates(ba)
ba_all = prep_beataml_covariates(ba_all)

print('\nBeatAML2 InitDx Tx_Group counts:', ba['Tx_Group'].value_counts().to_dict())
print('BeatAML2 InitDx ELN_cat counts:', ba['ELN_cat'].value_counts().to_dict())
print('BeatAML2 InitDx CR_bin counts:', ba['CR_bin'].value_counts(dropna=False).to_dict())

# =============================================================================
# 3. Harrell's C-index & Cox Regression Helper
# =============================================================================
def harrell_c_index(time, event, risk_score):
    time = np.asarray(time, dtype=float)
    event = np.asarray(event, dtype=int)
    risk = np.asarray(risk_score, dtype=float)
    n = len(time)
    num, den = 0.0, 0.0
    for i in range(n):
        if event[i] == 1:
            mask = time > time[i]
            if not np.any(mask):
                continue
            r_other = risk[mask]
            num += np.sum(risk[i] > r_other) + 0.5 * np.sum(risk[i] == r_other)
            den += np.sum(mask)
    return num / den if den > 0 else np.nan

def fit_cox(df, predictors, time_col='OS_months', event_col='OS_event', label=''):
    cols = [time_col, event_col] + predictors
    sub = df[cols].dropna().copy()
    sub = sub[sub[time_col] > 0]
    if len(sub) < 25 or sub[event_col].sum() < 10:
        return None
    X = sub[predictors].astype(float)
    # Drop zero-variance predictors
    keep = [c for c in predictors if X[c].std() > 1e-8]
    if not keep:
        return None
    X = X[keep]
    try:
        mod = PHReg(sub[time_col].values, X.values, status=sub[event_col].values, ties='efron')
        res = mod.fit()
        risk = X.values @ res.params
        c_idx = harrell_c_index(sub[time_col].values, sub[event_col].values, risk)
        rows = []
        ci = res.conf_int()
        for i, p in enumerate(keep):
            rows.append({
                'Model': label, 'N': len(sub), 'Events': int(sub[event_col].sum()),
                'C_index': round(c_idx, 4), 'Predictor': p,
                'Beta': round(float(res.params[i]), 4),
                'HR': round(float(np.exp(res.params[i])), 4),
                'CI_low': round(float(np.exp(ci[i, 0])), 4),
                'CI_high': round(float(np.exp(ci[i, 1])), 4),
                'p_value': float(res.pvalues[i]),
                'LogLik': round(float(res.llf), 2)
            })
        return pd.DataFrame(rows)
    except Exception as e:
        print(f'  [Cox err] {label}: {e}')
        return None

# =============================================================================
# 4. Run Comprehensive Multivariable Cox Models (BeatAML 2.0)
# =============================================================================
base_covs = ['Age_10y', 'ELN_Int', 'ELN_Adv', 'NPM1_mut', 'FLT3_ITD', 'TP53_mut', 'KMT2A_r', 'AML_MRC']
base_covs_lab = base_covs + ['log_WBC', 'BM_blasts_10']

cox_tables = []

# Base model alone
ba_eln = ba[ba['ELN_known']].copy()
r_base = fit_cox(ba_eln, base_covs, label='All_InitDx_Base_ELN_Genetics')
if r_base is not None: cox_tables.append(r_base)

# Add HOX predictors to Base clinical+genetic model
for hox_var, tag in [
    (['HOXA9_z_std'], 'All_InitDx_MV_HOXA9'),
    (['HOXA_score_std'], 'All_InitDx_MV_HOXA_score'),
    (['HOXA_score_std', 'HOXB_score_std'], 'All_InitDx_MV_HOXA_plus_HOXB'),
    (['HOX_AB_diff_std'], 'All_InitDx_MV_HOX_AB_diff'),
    (['HOX_decoupled'], 'All_InitDx_MV_HOX_Decoupled'),
    (['HOX_AposBpos', 'HOX_AposBneg', 'HOX_AnegBpos'], 'All_InitDx_MV_HOX_Quadrants'),
    (['HOXA9_z_std'], 'All_InitDx_MV_Lab_HOXA9'),
]:
    covs = base_covs_lab + hox_var if 'Lab' in tag else base_covs + hox_var
    r = fit_cox(ba_eln, covs, label=tag)
    if r is not None: cox_tables.append(r)

# NPM1-WT Multivariable Cox (crucial clinical subpopulation!)
ba_npm1wt = ba_eln[ba_eln['NPM1_mut'] == 0].copy()
wt_covs = ['Age_10y', 'ELN_Int', 'ELN_Adv', 'FLT3_ITD', 'TP53_mut', 'KMT2A_r', 'AML_MRC']
r_wt_base = fit_cox(ba_npm1wt, wt_covs, label='NPM1_WT_Base')
if r_wt_base is not None: cox_tables.append(r_wt_base)
for hox_var, tag in [
    (['HOXA9_z_std'], 'NPM1_WT_MV_HOXA9'),
    (['HOXA_score_std', 'HOXB_score_std'], 'NPM1_WT_MV_HOXA_plus_HOXB'),
    (['HOX_AB_diff_std'], 'NPM1_WT_MV_HOX_AB_diff'),
    (['HOX_decoupled'], 'NPM1_WT_MV_HOX_Decoupled'),
    (['HOX_AposBpos', 'HOX_AposBneg', 'HOX_AnegBpos'], 'NPM1_WT_MV_HOX_Quadrants'),
    (['HOXA9_z_std'], 'NPM1_WT_MV_Lab_HOXA9'),
]:
    covs = wt_covs + ['log_WBC', 'BM_blasts_10'] + hox_var if 'Lab' in tag else wt_covs + hox_var
    r = fit_cox(ba_npm1wt, covs, label=tag)
    if r is not None: cox_tables.append(r)

# ELN2017 Stratified Cox (Favorable, Intermediate, Adverse)
for eln_g in ['Favorable', 'Intermediate', 'Adverse']:
    sub_e = ba[ba['ELN_cat'] == eln_g].copy()
    for hv, nm in [('HOXA9_z_std', 'HOXA9'), ('HOX_AB_diff_std', 'HOX_AB_diff'), ('HOX_decoupled', 'HOX_Decoupled')]:
        r_uni = fit_cox(sub_e, [hv], label=f'ELN_{eln_g}_Uni_{nm}')
        r_adj = fit_cox(sub_e, ['Age_10y', 'NPM1_mut', hv], label=f'ELN_{eln_g}_AdjAgeNPM1_{nm}')
        if r_uni is not None: cox_tables.append(r_uni)
        if r_adj is not None: cox_tables.append(r_adj)

# Treatment-stratified Cox & Treatment × HOX Interaction
for tx_g in ['Intensive_Chemo', 'HMA_only', 'HMA+Ven']:
    sub_t = ba[ba['Tx_Group'] == tx_g].copy()
    for hv, nm in [('HOXA9_z_std', 'HOXA9'), ('HOX_AB_diff_std', 'HOX_AB_diff'), ('HOX_decoupled', 'HOX_Decoupled')]:
        r_uni = fit_cox(sub_t, [hv], label=f'Tx_{tx_g}_Uni_{nm}')
        r_adj = fit_cox(sub_t, ['Age_10y', 'ELN_Adv', 'NPM1_mut', hv], label=f'Tx_{tx_g}_Adj_{nm}')
        if r_uni is not None: cox_tables.append(r_uni)
        if r_adj is not None: cox_tables.append(r_adj)

# Explicit HMA vs Intensive Chemo interaction test
ba_tx2 = ba_eln[ba_eln['Tx_Group'].isin(['Intensive_Chemo', 'HMA_only', 'HMA+Ven'])].copy()
ba_tx2['Is_HMA_based'] = ba_tx2['Tx_Group'].isin(['HMA_only', 'HMA+Ven']).astype(int)
ba_tx2['HOXA9_x_HMA'] = ba_tx2['HOXA9_z_std'] * ba_tx2['Is_HMA_based']
ba_tx2['HOXdiff_x_HMA'] = ba_tx2['HOX_AB_diff_std'] * ba_tx2['Is_HMA_based']
ba_tx2['Decoup_x_HMA'] = ba_tx2['HOX_decoupled'] * ba_tx2['Is_HMA_based']
for inter_col, main_col, tag in [
    ('HOXA9_x_HMA', 'HOXA9_z_std', 'Interaction_HOXA9_x_HMA'),
    ('HOXdiff_x_HMA', 'HOX_AB_diff_std', 'Interaction_HOXdiff_x_HMA'),
    ('Decoup_x_HMA', 'HOX_decoupled', 'Interaction_Decoup_x_HMA'),
]:
    r_int = fit_cox(ba_tx2, ['Age_10y', 'ELN_Int', 'ELN_Adv', 'NPM1_mut', 'TP53_mut', 'Is_HMA_based', main_col, inter_col], label=tag)
    if r_int is not None: cox_tables.append(r_int)

# TCGA-LAML Multivariable Cox validation
print('\nTCGA columns:', [c for c in tcga.columns if any(k in c.lower() for k in ['age','risk','cyto','os','npm1','tp53','flt3','hox','blast','wbc','mut'])])
tcga_c = tcga.copy()
if 'AGE' in tcga_c.columns:
    tcga_c['Age_10y'] = pd.to_numeric(tcga_c['AGE'], errors='coerce') / 10.0
elif 'DIAGNOSIS_AGE' in tcga_c.columns:
    tcga_c['Age_10y'] = pd.to_numeric(tcga_c['DIAGNOSIS_AGE'], errors='coerce') / 10.0

for col in ['HOXA9_z', 'HOXA_score', 'HOXB_score', 'HOX_AB_diff']:
    if col in tcga_c.columns:
        tcga_c[col + '_std'] = (tcga_c[col] - tcga_c[col].mean()) / tcga_c[col].std()

# Identify TCGA risk/mutation cols
cyto_col = next((c for c in tcga_c.columns if 'RISK' in c.upper() or 'CYTO' in c.upper()), None)
if cyto_col:
    rk = tcga_c[cyto_col].fillna('').astype(str)
    tcga_c['Risk_Poor'] = rk.str.contains('Poor|Adverse', case=False).astype(int)
    tcga_c['Risk_Int'] = rk.str.contains('Intermediate', case=False).astype(int)
    tcga_c['Risk_Fav'] = rk.str.contains('Good|Fav', case=False).astype(int)
    tcga_c['Risk_known'] = (tcga_c['Risk_Poor'] + tcga_c['Risk_Int'] + tcga_c['Risk_Fav']) > 0
    tcga_muts = [c for c in ['MUT_NPM1', 'MUT_FLT3', 'MUT_TP53'] if c in tcga_c.columns]
    tcga_base = [c for c in ['Age_10y', 'Risk_Int', 'Risk_Poor'] + tcga_muts if c in tcga_c.columns]
    r_tb = fit_cox(tcga_c[tcga_c['Risk_known']], tcga_base, label='TCGA_Base')
    if r_tb is not None: cox_tables.append(r_tb)
    for hv, tag in [(['HOXA9_z_std'], 'TCGA_MV_HOXA9'), (['HOXA_score_std'], 'TCGA_MV_HOXA_score'), (['HOXA_score_std', 'HOXB_score_std'], 'TCGA_MV_HOXA_plus_HOXB')]:
        if all(x in tcga_c.columns for x in hv):
            r_t = fit_cox(tcga_c[tcga_c['Risk_known']], tcga_base + hv, label=tag)
            if r_t is not None: cox_tables.append(r_t)
    if 'MUT_NPM1' in tcga_c.columns:
        t_wt = tcga_c[(tcga_c['Risk_known']) & (tcga_c['MUT_NPM1'].fillna(0) == 0)].copy()
        t_wt_base = [c for c in tcga_base if c != 'MUT_NPM1']
        r_tw = fit_cox(t_wt, t_wt_base + ['HOXA9_z_std'], label='TCGA_NPM1_WT_MV_HOXA9')
        if r_tw is not None: cox_tables.append(r_tw)

cox_df = pd.concat(cox_tables, ignore_index=True)
cox_df.to_csv(os.path.join(RES, 'phaseA_multivariable_cox.csv'), index=False)

print('\n=== KEY MULTIVARIABLE COX RESULTS ===')
key_models = [
    'All_InitDx_Base_ELN_Genetics', 'All_InitDx_MV_HOXA9', 'All_InitDx_MV_HOXA_plus_HOXB',
    'All_InitDx_MV_HOX_AB_diff', 'All_InitDx_MV_HOX_Decoupled', 'All_InitDx_MV_HOX_Quadrants',
    'All_InitDx_MV_Lab_HOXA9', 'NPM1_WT_Base', 'NPM1_WT_MV_HOXA9', 'NPM1_WT_MV_HOX_AB_diff',
    'NPM1_WT_MV_HOX_Decoupled', 'NPM1_WT_MV_Lab_HOXA9',
    'ELN_Intermediate_AdjAgeNPM1_HOXA9', 'ELN_Adverse_AdjAgeNPM1_HOXA9',
    'Tx_Intensive_Chemo_Adj_HOXA9', 'Tx_HMA_only_Adj_HOXA9', 'Tx_HMA+Ven_Adj_HOXA9',
    'Interaction_HOXA9_x_HMA', 'TCGA_Base', 'TCGA_MV_HOXA9', 'TCGA_NPM1_WT_MV_HOXA9'
]
for km in key_models:
    sub = cox_df[cox_df['Model'] == km]
    if len(sub) == 0:
        continue
    hox_rows = sub[sub['Predictor'].str.contains('HOX|Decoup|Base', case=False)]
    if len(hox_rows) == 0:
        r0 = sub.iloc[0]
        print(f"  {km:36s} | N={r0['N']:3d} Ev={r0['Events']:3d} | C-idx={r0['C_index']:.4f}")
    else:
        for _, r in hox_rows.iterrows():
            print(f"  {km:36s} | N={r['N']:3d} Ev={r['Events']:3d} | C={r['C_index']:.4f} | {r['Predictor']:16s} HR={r['HR']:.3f} ({r['CI_low']:.2f}-{r['CI_high']:.2f}) p={r['p_value']:.4g}")

# =============================================================================
# 5. Induction CR rate by HOX subtype & Treatment
# =============================================================================
print('\n=== INDUCTION CR RATE BY HOX SUBTYPE & NPM1-WT ===')
cr_rows = []
for grp_name, sub_df in [
    ('All_InitDx', ba),
    ('NPM1_WT', ba[ba['NPM1_mut']==0]),
    ('Intensive_Chemo', ba[ba['Tx_Group']=='Intensive_Chemo']),
    ('HMA_based', ba[ba['Tx_Group'].isin(['HMA_only','HMA+Ven'])]),
]:
    s = sub_df.dropna(subset=['CR_bin'])
    for st in ['HOXA-HOXB-', 'HOXA+HOXB+', 'HOXA+HOXB-', 'HOXA-HOXB+']:
        ss = s[s['HOX_subtype']==st]
        if len(ss) > 0:
            cr_rows.append({'Group': grp_name, 'HOX_subtype': st, 'N': len(ss), 'CR_n': int(ss['CR_bin'].sum()), 'CR_pct': round(100*ss['CR_bin'].mean(), 1)})
    # Logistic regression CR ~ HOXA9_z_std + Age + ELN_Adv
    s_l = s[['CR_bin', 'HOXA9_z_std', 'HOX_decoupled', 'Age_10y', 'ELN_Adv', 'NPM1_mut']].dropna()
    if len(s_l) >= 30 and s_l['CR_bin'].nunique() == 2:
        try:
            X = sm.add_constant(s_l[['HOXA9_z_std', 'Age_10y', 'ELN_Adv']])
            m = sm.Logit(s_l['CR_bin'], X).fit(disp=0)
            print(f"  CR Logit [{grp_name}, N={len(s_l)}]: HOXA9 OR={np.exp(m.params['HOXA9_z_std']):.3f}, p={m.pvalues['HOXA9_z_std']:.4g}")
        except Exception:
            pass
cr_df = pd.DataFrame(cr_rows)
cr_df.to_csv(os.path.join(RES, 'phaseA_cr_by_hox.csv'), index=False)
print(cr_df.to_string(index=False))

# =============================================================================
# 6. Simpson's Paradox Audit: Within-Subtype Coupling vs Locus-Selective Asymmetry
# =============================================================================
print('\n=== SIMPSON PARADOX AUDIT & LOCUS-SELECTIVE ASYMMETRY (BeatAML2 Unique n=613) ===')
hoxa_cols = [f'HOXA{i}_log' for i in [1,2,3,4,5,6,7,9,10,11,13] if f'HOXA{i}_log' in ba_all.columns]
hoxb_cols = [f'HOXB{i}_log' for i in [2,3,4,5,6,7,8,9] if f'HOXB{i}_log' in ba_all.columns]

def subtype_asymmetry_stats(sub, name):
    if len(sub) < 12:
        return None
    # inter-cluster pairwise mean spearman
    rhos_inter, rhos_a, rhos_b = [], [], []
    for i, ca in enumerate(hoxa_cols):
        for cb in hoxa_cols[i+1:]:
            r = stats.spearmanr(sub[ca], sub[cb], nan_policy='omit')[0]
            if np.isfinite(r): rhos_a.append(r)
        for cb in hoxb_cols:
            r = stats.spearmanr(sub[ca], sub[cb], nan_policy='omit')[0]
            if np.isfinite(r): rhos_inter.append(r)
    for i, ca in enumerate(hoxb_cols):
        for cb in hoxb_cols[i+1:]:
            r = stats.spearmanr(sub[ca], sub[cb], nan_policy='omit')[0]
            if np.isfinite(r): rhos_b.append(r)
    r_score, p_score = stats.spearmanr(sub['HOXA_score'], sub['HOXB_score'], nan_policy='omit')
    return {
        'Subgroup': name, 'N': len(sub),
        'HOXA_med': round(sub['HOXA_score'].median(), 3),
        'HOXB_med': round(sub['HOXB_score'].median(), 3),
        'Diff_A_minus_B_med': round(sub['HOX_AB_diff'].median(), 3),
        'Diff_SD': round(sub['HOX_AB_diff'].std(), 3),
        'Pct_Asym_gt1': round(100 * (sub['HOX_AB_diff'].abs() > 1.0).mean(), 1),
        'Pct_AposBneg': round(100 * (sub['HOX_subtype'] == 'HOXA+HOXB-').mean(), 1),
        'Pct_AnegBpos': round(100 * (sub['HOX_subtype'] == 'HOXA-HOXB+').mean(), 1),
        'Inter_gene_rho': round(float(np.mean(rhos_inter)), 3),
        'Score_AB_rho': round(float(r_score), 3),
        'Intra_A_rho': round(float(np.mean(rhos_a)), 3),
        'Intra_B_rho': round(float(np.mean(rhos_b)), 3),
    }

subgroups = [
    ('All BeatAML2 (mixed)', ba_all),
    ('NPM1-mut', ba_all[ba_all['NPM1_mut']==1]),
    ('KMT2A-rearranged', ba_all[ba_all['KMT2A_r']==1]),
    ('TP53-mut', ba_all[ba_all['TP53_mut']==1]),
    ('MDS-related mut (RUNX1/ASXL1/SRSF2/STAG2/...)', ba_all[(ba_all['MUT_MDS_rel']==1) & (ba_all['NPM1_mut']==0)]),
    ('Prior-MDS / AML-MRC', ba_all[ba_all['AML_MRC']==1]),
    ('CBF / APL / CEBPA (HOX-low drivers)', ba_all[(ba_all['CBF_AML']==1) | (ba_all['APL']==1) | (ba_all['CEBPA_mut']==1)]),
    ('De Novo NPM1-WT non-CBF/APL/KMT2A', ba_all[(ba_all['DeNovo_bin']==1) & (ba_all['NPM1_mut']==0) & (ba_all['CBF_AML']==0) & (ba_all['APL']==0) & (ba_all['KMT2A_r']==0)]),
]
asym_rows = [x for x in (subtype_asymmetry_stats(s, nm) for nm, s in subgroups) if x is not None]
asym_df = pd.DataFrame(asym_rows)

# Partial correlation of HOXA_score vs HOXB_score controlling for major bimodal drivers
cov_d = ba_all[['HOXA_score', 'HOXB_score', 'NPM1_mut', 'CBF_AML', 'APL', 'CEBPA_mut', 'KMT2A_r', 'TP53_mut', 'MUT_MDS_rel']].dropna()
X_drv = sm.add_constant(cov_d[['NPM1_mut', 'CBF_AML', 'APL', 'CEBPA_mut', 'KMT2A_r', 'TP53_mut', 'MUT_MDS_rel']])
res_a = sm.OLS(cov_d['HOXA_score'], X_drv).fit().resid
res_b = sm.OLS(cov_d['HOXB_score'], X_drv).fit().resid
r_raw = stats.spearmanr(cov_d['HOXA_score'], cov_d['HOXB_score'])[0]
r_part = stats.spearmanr(res_a, res_b)[0]
print(f'Partial correlation audit (N={len(cov_d)}): Raw Score rho = {r_raw:.3f} -> Partial rho (controlling for major drivers) = {r_part:.3f}')
print(asym_df.to_string(index=False))
asym_df.to_csv(os.path.join(RES, 'phaseA_simpson_asymmetry_audit.csv'), index=False)

# Save enriched BeatAML2 table for downstream drug & DU-HOX analysis
ba.to_csv(os.path.join(RES, 'beataml2_initdx_enriched.csv'), index=False)
ba_all.to_csv(os.path.join(RES, 'beataml2_unique_enriched.csv'), index=False)
print('\nSaved phaseA_multivariable_cox.csv, phaseA_cr_by_hox.csv, phaseA_simpson_asymmetry_audit.csv')
