import os
import warnings
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.duration.survfunc import SurvfuncRight, survdiff
from statsmodels.duration.hazard_regression import PHReg
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings('ignore')

ROOT = r'C:\Users\Shura\.gemini\antigravity\scratch\aml_hox_exploration'
CBIO = os.path.join(ROOT, 'data', 'cbioportal')
BEAT = os.path.join(ROOT, 'data', 'beataml')
RES  = os.path.join(ROOT, 'results')
os.makedirs(RES, exist_ok=True)

HOXA = ['HOXA1','HOXA2','HOXA3','HOXA4','HOXA5','HOXA6','HOXA7','HOXA9','HOXA10','HOXA11','HOXA13']
HOXB = ['HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','HOXB7','HOXB8','HOXB9']
HOXA_CORE = ['HOXA3','HOXA4','HOXA5','HOXA6','HOXA7','HOXA9','HOXA10']
HOXB_CORE = ['HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','HOXB7','HOXB8','HOXB9']

# ==============================================================================
# 1. Load & Merge BeatAML 2.0 (cBioPortal Expr + Mut + Full Clinical Excel)
# ==============================================================================
b_expr = pd.read_csv(os.path.join(CBIO, 'aml_ohsu_2022_expr.csv'), index_col=0)
b_mut  = pd.read_csv(os.path.join(CBIO, 'aml_ohsu_2022_mutations.csv'), index_col=0)
b_clin_cb = pd.read_csv(os.path.join(CBIO, 'aml_ohsu_2022_clinical.csv'))
b_clin_xl = pd.read_excel(os.path.join(BEAT, 'beataml_wv1to4_clinical.xlsx'))

# Extract BAxxxx key from cBioPortal sampleId ('aml_ohsu_2022_2000_BA2123' -> 'BA2123R')
b_expr['ba_key'] = [s.split('_')[-1] + 'R' for s in b_expr.index]
b_clin_xl['ba_key'] = b_clin_xl['dbgap_rnaseq_sample'].astype(str)

# Merge expression with full clinical Excel
df_b = b_expr.reset_index().rename(columns={'index': 'sampleId'}).merge(b_clin_xl, on='ba_key', how='inner')
print(f'BeatAML 2.0 matched RNA-seq + Full Clinical Excel: {df_b.shape}', flush=True)

# Merge mutations (indexed by sampleId)
b_mut_pref = b_mut.add_prefix('MUT_').reset_index().rename(columns={'index': 'sampleId'})
df_b = df_b.merge(b_mut_pref, on='sampleId', how='left')

# Inspect scale of BeatAML 2.0 expression
print('BeatAML 2.0 HOXA9 quantiles:', df_b['HOXA9'].quantile([0, 0.25, 0.5, 0.75, 1.0]).round(2).to_dict())
print('BeatAML 2.0 HOXB4 quantiles:', df_b['HOXB4'].quantile([0, 0.25, 0.5, 0.75, 1.0]).round(2).to_dict())

# Compute standardized z-scores & composite HOX scores
# Note: BeatAML 2.0 cBioPortal rna_seq_v2_mrna is already log2-CPM/RPKM-like; verify max/min
is_log_b = df_b['HOXA9'].max() < 30
print('BeatAML 2.0 appears already log-scaled:', is_log_b)

hoxa_avail = [g for g in HOXA_CORE if g in df_b.columns]
hoxb_avail = [g for g in HOXB_CORE if g in df_b.columns]
hoxa_ant = [g for g in ['HOXA1','HOXA2','HOXA3','HOXA4'] if g in df_b.columns]
hoxa_post = [g for g in ['HOXA7','HOXA9','HOXA10','HOXA11'] if g in df_b.columns]

for g in HOXA + HOXB:
    if g in df_b.columns:
        v = df_b[g].astype(float)
        if not is_log_b:
            v = np.log2(np.clip(v, 0, None) + 1.0)
        df_b[g + '_log'] = v
        df_b[g + '_z'] = (v - v.mean()) / (v.std() + 1e-8)

df_b['HOXA_score'] = df_b[[g + '_z' for g in hoxa_avail]].mean(axis=1)
df_b['HOXB_score'] = df_b[[g + '_z' for g in hoxb_avail]].mean(axis=1)
df_b['HOX_AB_mean'] = 0.5 * (df_b['HOXA_score'] + df_b['HOXB_score'])
df_b['HOX_AB_diff'] = df_b['HOXA_score'] - df_b['HOXB_score']  # Positive = HOXA-skewed (e.g. KMT2A)
df_b['HOXA_ant_score'] = df_b[[g + '_z' for g in hoxa_ant]].mean(axis=1)
df_b['HOXA_post_score'] = df_b[[g + '_z' for g in hoxa_post]].mean(axis=1)
df_b['HOXA_collinearity_shift'] = df_b['HOXA_post_score'] - df_b['HOXA_ant_score']

# Define 4 HOXA/HOXB expression quadrants (using median split on HOXA_score and HOXB_score; also check bimodal cutpoint)
a_med = df_b['HOXA_score'].median()
b_med = df_b['HOXB_score'].median()
def assign_quad(row):
    ah = row['HOXA_score'] >= a_med
    bh = row['HOXB_score'] >= b_med
    if ah and bh: return 'HOXA+HOXB+'
    if ah and not bh: return 'HOXA+HOXB-'
    if not ah and bh: return 'HOXA-HOXB+'
    return 'HOXA-HOXB-'
df_b['HOX_subtype'] = df_b.apply(assign_quad, axis=1)

# Clean clinical variables
for col in ['wbcCount', '%.Blasts.in.BM', '%.Blasts.in.PB', 'plateletCount', 'hemoglobin', '%.Neutrophils.in.PB', 'overallSurvival', 'ageAtDiagnosis']:
    df_b[col + '_num'] = pd.to_numeric(df_b[col], errors='coerce')
df_b['ANC_num'] = df_b['wbcCount_num'] * (df_b['%.Neutrophils.in.PB_num'] / 100.0)
df_b['OS_months'] = df_b['overallSurvival_num'] / 30.4375
df_b['OS_event'] = np.where(df_b['vitalStatus'] == 'Dead', 1, np.where(df_b['vitalStatus'] == 'Alive', 0, np.nan))

# Cytopenia flags (standard hematologic thresholds)
df_b['anemia_sev'] = (df_b['hemoglobin_num'] < 8.0).astype(float)
df_b.loc[df_b['hemoglobin_num'].isna(), 'anemia_sev'] = np.nan
df_b['thrombocytopenia_sev'] = (df_b['plateletCount_num'] < 50.0).astype(float)
df_b.loc[df_b['plateletCount_num'].isna(), 'thrombocytopenia_sev'] = np.nan
df_b['neutropenia_sev'] = (df_b['ANC_num'] < 1.0).astype(float)
df_b.loc[df_b['ANC_num'].isna(), 'neutropenia_sev'] = np.nan
df_b['cytopenia_count'] = (
    (df_b['hemoglobin_num'] < 10.0).astype(float) +
    (df_b['plateletCount_num'] < 50.0).astype(float) +
    (df_b['ANC_num'] < 1.0).astype(float)
)
df_b.loc[df_b[['hemoglobin_num','plateletCount_num','ANC_num']].isna().any(axis=1), 'cytopenia_count'] = np.nan

# Deduplicate to 1 specimen per patient (prefer Initial Diagnosis) for clinical/survival analyses
stage_rank = {'Initial Diagnosis': 0, 'Residual': 1, 'Relapse': 2, 'Remission': 3}
df_b['stage_rank'] = df_b['diseaseStageAtSpecimenCollection'].map(stage_rank).fillna(9)
df_b_pat = df_b.sort_values('stage_rank').drop_duplicates('dbgap_subject_id', keep='first').copy()
df_b_init = df_b[df_b['diseaseStageAtSpecimenCollection'] == 'Initial Diagnosis'].drop_duplicates('dbgap_subject_id').copy()
print(f'BeatAML 2.0 unique patients: {len(df_b_pat)}, Initial Diagnosis unique: {len(df_b_init)}')

print('\n--- A. HOXA vs HOXB Subtype Distribution & Genomic Drivers (BeatAML 2.0, n=%d) ---' % len(df_b_pat))
print(df_b_pat['HOX_subtype'].value_counts())
print(f"HOXA vs HOXB Pearson r={df_b_pat['HOXA_score'].corr(df_b_pat['HOXB_score']):.3f}, Spearman rho={df_b_pat['HOXA_score'].corr(df_b_pat['HOXB_score'], method='spearman'):.3f}")

# Driver mutations enrichment across 4 HOX quadrants
drivers_check = ['NPM1','FLT3','DNMT3A','TP53','RUNX1','ASXL1','SRSF2','SF3B1','U2AF1','IDH1','IDH2','TET2','CEBPA','NRAS','KRAS','PTPN11','BCOR','STAG2','WT1']
mut_summary = []
for drv in drivers_check:
    col = 'MUT_' + drv
    if col not in df_b_pat.columns: continue
    sub = df_b_pat.dropna(subset=[col])
    if sub[col].sum() < 5: continue
    grp_rates = sub.groupby('HOX_subtype')[col].mean() * 100
    r_a, p_a = stats.mannwhitneyu(sub.loc[sub[col]==1, 'HOXA_score'], sub.loc[sub[col]==0, 'HOXA_score'])
    r_b, p_b = stats.mannwhitneyu(sub.loc[sub[col]==1, 'HOXB_score'], sub.loc[sub[col]==0, 'HOXB_score'])
    da = sub.loc[sub[col]==1, 'HOXA_score'].median() - sub.loc[sub[col]==0, 'HOXA_score'].median()
    db = sub.loc[sub[col]==1, 'HOXB_score'].median() - sub.loc[sub[col]==0, 'HOXB_score'].median()
    mut_summary.append({
        'Gene': drv, 'N_mut': int(sub[col].sum()),
        'dHOXA_med': round(da, 3), 'p_HOXA': p_a,
        'dHOXB_med': round(db, 3), 'p_HOXB': p_b,
        'dDiff_AminusB': round(sub.loc[sub[col]==1, 'HOX_AB_diff'].median() - sub.loc[sub[col]==0, 'HOX_AB_diff'].median(), 3),
        'Pct_A+B+': round(grp_rates.get('HOXA+HOXB+', 0), 1),
        'Pct_A+B-': round(grp_rates.get('HOXA+HOXB-', 0), 1),
        'Pct_A-B+': round(grp_rates.get('HOXA-HOXB+', 0), 1),
        'Pct_A-B-': round(grp_rates.get('HOXA-HOXB-', 0), 1),
    })
df_mut_sum = pd.DataFrame(mut_summary).sort_values('p_HOXA')
print(df_mut_sum.to_string(index=False))
df_mut_sum.to_csv(os.path.join(RES, 'beataml2_hox_mutations.csv'), index=False)

# Fusions (KMT2A, CBFB-MYH11, RUNX1-RUNX1T1, PML-RARA, etc.)
print('\n--- A2. Fusions & WHO/Specific Diagnoses vs HOXA/HOXB (BeatAML 2.0) ---')
if 'consensusAMLFusions' in df_b_pat.columns:
    fus_counts = df_b_pat['consensusAMLFusions'].value_counts()
    top_fus = fus_counts[fus_counts >= 5].index.tolist()
    fus_rows = []
    for f in top_fus:
        s = df_b_pat[df_b_pat['consensusAMLFusions'] == f]
        fus_rows.append({'Fusion': f, 'N': len(s), 'HOXA_med': round(s['HOXA_score'].median(), 3), 'HOXB_med': round(s['HOXB_score'].median(), 3), 'HOXA_minus_B': round(s['HOX_AB_diff'].median(), 3)})
    print(pd.DataFrame(fus_rows).to_string(index=False))

# Prior MDS / Transformed AML / De novo / MDS-MPN
print('\n--- A3. Disease Origin (De novo vs Prior-MDS/Transformed vs MDS) ---')
def classify_origin(r):
    dx = str(r.get('dxAtSpecimenAcquisition', ''))
    if 'MYELODYSPLASTIC SYNDROMES' in dx: return 'MDS'
    if 'MYELODYSPLASTIC/MYELOPROLIFERATIVE' in dx: return 'MDS/MPN'
    if str(r.get('priorMDS', '')) == 'y' or str(r.get('isTransformed', '')) == 'TRUE': return 'Secondary/PriorMDS_AML'
    if str(r.get('isDenovo', '')) == 'TRUE': return 'DeNovo_AML'
    return 'Other_AML'
df_b_pat['Origin'] = df_b_pat.apply(classify_origin, axis=1)
orig_tbl = df_b_pat.groupby('Origin')[['HOXA_score','HOXB_score','HOX_AB_diff','HOXA9_log','HOXB4_log','MEIS1']].agg(['count','median','mean'])
print(orig_tbl.round(3))

# ==============================================================================
# B. Cytopenias & Hematologic Parameters (BeatAML 2.0)
# ==============================================================================
print('\n--- B. HOXA/HOXB vs Cytopenias & Blood Counts (BeatAML 2.0, Initial Diagnosis & All Unique) ---')
blood_cols = ['hemoglobin_num', 'plateletCount_num', 'ANC_num', 'wbcCount_num', '%.Blasts.in.BM_num', '%.Blasts.in.PB_num', 'cytopenia_count']
score_cols = ['HOXA_score', 'HOXB_score', 'HOX_AB_mean', 'HOX_AB_diff', 'HOXA_collinearity_shift', 'HOXA9_log', 'HOXA10_log', 'HOXB4_log', 'HOXB6_log', 'MEIS1']

cyto_rows = []
for cohort_lbl, sub_df in [('AllUnique', df_b_pat), ('InitDx', df_b_init)]:
    for sc in score_cols:
        if sc not in sub_df.columns: continue
        for bc in blood_cols:
            valid = sub_df[[sc, bc]].dropna()
            if len(valid) < 30: continue
            rho, p = stats.spearmanr(valid[sc], valid[bc])
            cyto_rows.append({'Cohort': cohort_lbl, 'Feature': sc, 'BloodParam': bc, 'N': len(valid), 'Spearman_rho': round(rho, 4), 'p_val': p})
df_cyto = pd.DataFrame(cyto_rows)
df_cyto['FDR'] = multipletests(df_cyto['p_val'], method='fdr_bh')[1]
print(df_cyto[df_cyto['Cohort'] == 'InitDx'].sort_values('p_val').head(25).to_string(index=False))
df_cyto.to_csv(os.path.join(RES, 'beataml2_hox_cytopenias.csv'), index=False)

# Blood counts across 4 HOX quadrants (Initial Diagnosis)
print('\n--- B2. Blood Counts by 4 HOX Subtypes (Initial Diagnosis) ---')
q_blood = df_b_init.groupby('HOX_subtype')[['hemoglobin_num','plateletCount_num','ANC_num','wbcCount_num','%.Blasts.in.BM_num','cytopenia_count']].median().round(2)
q_counts = df_b_init['HOX_subtype'].value_counts()
q_blood['N'] = q_counts
for bc in ['hemoglobin_num','plateletCount_num','ANC_num','wbcCount_num','%.Blasts.in.BM_num','cytopenia_count']:
    groups = [g[bc].dropna().values for _, g in df_b_init.groupby('HOX_subtype')]
    kw_stat, kw_p = stats.kruskal(*groups)
    print(f'  Kruskal-Wallis {bc}: H={kw_stat:.2f}, p={kw_p:.2e}')
print(q_blood)

# Blast-adjusted partial regression (OLS of blood counts on HOXA/HOXB + BM Blasts + Age)
print('\n--- B3. Blast-Adjusted Linear Models (Blood Param ~ HOXA + HOXB + BM_Blasts + Age) ---')
import statsmodels.api as sm
for bc, use_log in [('hemoglobin_num', False), ('plateletCount_num', True), ('ANC_num', True), ('wbcCount_num', True)]:
    sub = df_b_init[[bc, 'HOXA_score', 'HOXB_score', '%.Blasts.in.BM_num', 'ageAtDiagnosis_num']].dropna()
    y = np.log1p(np.clip(sub[bc], 0, None)) if use_log else sub[bc]
    X = sm.add_constant(sub[['HOXA_score', 'HOXB_score', '%.Blasts.in.BM_num', 'ageAtDiagnosis_num']])
    fit = sm.OLS(y, X).fit()
    print(f"  {bc} (log={use_log}, n={len(sub)}): beta_HOXA={fit.params['HOXA_score']:.3f} (p={fit.pvalues['HOXA_score']:.3g}), beta_HOXB={fit.params['HOXB_score']:.3f} (p={fit.pvalues['HOXB_score']:.3g}), beta_Blast={fit.params['%.Blasts.in.BM_num']:.4f} (p={fit.pvalues['%.Blasts.in.BM_num']:.3g})")

# ==============================================================================
# C. Clinical Outcomes (Overall Survival, ELN2017, Induction Response)
# ==============================================================================
print('\n--- C. Survival Analysis (BeatAML 2.0 Initial Diagnosis & All Unique) ---')
surv_rows = []
for lbl, sub_df in [('BeatAML2_AllUnique', df_b_pat), ('BeatAML2_InitDx', df_b_init)]:
    s_df = sub_df.dropna(subset=['OS_months', 'OS_event']).copy()
    s_df = s_df[s_df['OS_months'] > 0]
    for feat in ['HOXA_score', 'HOXB_score', 'HOX_AB_mean', 'HOX_AB_diff', 'HOXA9_log', 'HOXA10_log', 'HOXB4_log', 'HOXB6_log', 'MEIS1']:
        if feat not in s_df.columns: continue
        d = s_df[[feat, 'OS_months', 'OS_event']].dropna()
        # Standardize feature for comparable HR per 1-SD
        x = (d[feat] - d[feat].mean()) / (d[feat].std() + 1e-8)
        res = PHReg(d['OS_months'].values, x.values.reshape(-1, 1), status=d['OS_event'].values).fit()
        hr = float(np.exp(res.params[0]))
        ci_l, ci_u = np.exp(res.conf_int()[0])
        p = float(res.pvalues[0])
        surv_rows.append({'Cohort': lbl, 'Feature': feat, 'N': len(d), 'Events': int(d['OS_event'].sum()), 'HR_per_SD': round(hr, 3), 'CI95': f'{ci_l:.2f}-{ci_u:.2f}', 'p_val': p})
    # Log-rank across 4 HOX subtypes
    stat_lr, p_lr = survdiff(s_df['OS_months'].values, s_df['OS_event'].values, s_df['HOX_subtype'].values)
    print(f'  {lbl} 4-Quadrant Log-Rank: chi2={stat_lr:.2f}, p={p_lr:.3e}')
    for q in ['HOXA+HOXB+', 'HOXA+HOXB-', 'HOXA-HOXB+', 'HOXA-HOXB-']:
        qs = s_df[s_df['HOX_subtype'] == q]
        sf = SurvfuncRight(qs['OS_months'].values, qs['OS_event'].values)
        med = sf.quantile(0.5)
        print(f'    {q} (n={len(qs)}, events={int(qs["OS_event"].sum())}): median OS = {med:.1f} mo')

df_surv = pd.DataFrame(surv_rows)
print(df_surv.to_string(index=False))

# Multivariable Cox adjusting for Age, ELN2017 Adverse, TP53, NPM1
print('\n--- C2. Multivariable Cox (BeatAML 2.0 InitDx: HOXA + HOXB + Age + ELN_Adverse + TP53 + NPM1) ---')
mv = df_b_init.dropna(subset=['OS_months','OS_event','ageAtDiagnosis_num','HOXA_score','HOXB_score']).copy()
mv = mv[mv['OS_months'] > 0]
mv['ELN_Adverse'] = (mv['ELN2017'] == 'Adverse').astype(float)
mv['TP53_mut'] = mv['MUT_TP53'].fillna(0).astype(float)
mv['NPM1_mut'] = mv['MUT_NPM1'].fillna(0).astype(float)
cols_mv = ['HOXA_score', 'HOXB_score', 'ageAtDiagnosis_num', 'ELN_Adverse', 'TP53_mut', 'NPM1_mut']
X_mv = mv[cols_mv].copy()
X_mv['ageAtDiagnosis_num'] = (X_mv['ageAtDiagnosis_num'] - X_mv['ageAtDiagnosis_num'].mean()) / 10.0  # per 10 yrs
res_mv = PHReg(mv['OS_months'].values, X_mv.values, status=mv['OS_event'].values).fit()
for nm, b, p, ci in zip(cols_mv, res_mv.params, res_mv.pvalues, res_mv.conf_int()):
    print(f'  {nm:20s}: HR={np.exp(b):.3f} ({np.exp(ci[0]):.2f}-{np.exp(ci[1]):.2f}), p={p:.3e}')

# ==============================================================================
# D. HMA-Treated Patients Inside BeatAML 2.0 + BCL2/MCL1/HMA-Metabolism Axes
# ==============================================================================
print('\n--- D. HMA-Treated Subgroup in BeatAML 2.0 (Azacitidine / Decitabine) ---')
hma_mask = df_b_pat['cumulativeTreatmentRegimens'].astype(str).str.contains('azacitidine|decitabine', case=False, na=False)
curr_hma = df_b_pat['currentRegimen'].astype(str).str.contains('azacitidine|decitabine', case=False, na=False)
print(f'  Unique RNA-seq patients with HMA in cumulativeRegimens: {hma_mask.sum()}, currentRegimen: {curr_hma.sum()}')

for tag, mask in [('Cumul_HMA', hma_mask), ('Current_HMA', curr_hma)]:
    sub = df_b_pat[mask].copy()
    # CR vs Refractory
    cr = sub[sub['responseToInductionTx'].astype(str).str.contains('Complete Response', case=False, na=False)]
    ref = sub[sub['responseToInductionTx'].astype(str).str.contains('Refractory', case=False, na=False)]
    print(f'\n  [{tag}] CR n={len(cr)} vs Refractory n={len(ref)}:')
    if len(cr) >= 5 and len(ref) >= 5:
        for feat in ['HOXA_score','HOXB_score','HOX_AB_diff','HOXA9_log','HOXB4_log','MEIS1','BCL2','MCL1','UCK1','UCK2','DCK','CDA','SAMHD1']:
            if feat not in sub.columns: continue
            u, p = stats.mannwhitneyu(cr[feat].dropna(), ref[feat].dropna())
            print(f'    {feat:14s}: CR med={cr[feat].median():.2f} vs Ref med={ref[feat].median():.2f} (p={p:.3e})')
    # OS within HMA-treated patients
    s_hma = sub.dropna(subset=['OS_months','OS_event'])
    s_hma = s_hma[s_hma['OS_months'] > 0]
    if len(s_hma) >= 20:
        stat_lr, p_lr = survdiff(s_hma['OS_months'].values, s_hma['OS_event'].values, s_hma['HOX_subtype'].values)
        print(f'  [{tag}] Survival within HMA-treated (n={len(s_hma)}, events={int(s_hma["OS_event"].sum())}): 4-quad log-rank p={p_lr:.3e}')
        for feat in ['HOXA_score', 'HOXB_score', 'HOX_AB_diff']:
            x = (s_hma[feat] - s_hma[feat].mean()) / s_hma[feat].std()
            r_c = PHReg(s_hma['OS_months'].values, x.values.reshape(-1,1), status=s_hma['OS_event'].values).fit()
            print(f'    Cox {feat}: HR={np.exp(r_c.params[0]):.3f}, p={r_c.pvalues[0]:.3e}')

# Correlations with BCL2/MCL1/Venetoclax & HMA-metabolism & Lineage markers
print('\n--- D2. Correlations of HOXA/HOXB with Apoptosis, HMA-Metabolism & Lineage Markers (BeatAML 2.0) ---')
bio_genes = ['BCL2','MCL1','BCL2L1','UCK1','UCK2','DCK','CDA','SAMHD1','CD34','ADGRG1','HLF','MECOM','MPO','CD14','S100A9','GATA1','MEIS1','PBX3']
corr_rows = []
for g in bio_genes:
    if g not in df_b_pat.columns: continue
    ra, pa = stats.spearmanr(df_b_pat['HOXA_score'], df_b_pat[g], nan_policy='omit')
    rb, pb = stats.spearmanr(df_b_pat['HOXB_score'], df_b_pat[g], nan_policy='omit')
    rd, pd_ = stats.spearmanr(df_b_pat['HOX_AB_diff'], df_b_pat[g], nan_policy='omit')
    corr_rows.append({'Gene': g, 'rho_HOXA': round(ra,3), 'p_HOXA': f'{pa:.1e}', 'rho_HOXB': round(rb,3), 'p_HOXB': f'{pb:.1e}', 'rho_AminusB': round(rd,3), 'p_AminusB': f'{pd_:.1e}'})
df_bio = pd.DataFrame(corr_rows)
print(df_bio.to_string(index=False))
df_bio.to_csv(os.path.join(RES, 'beataml2_hox_biology_corrs.csv'), index=False)

# ==============================================================================
# E. Independent Validation in TCGA-LAML (n=173)
# ==============================================================================
print('\n=== E. Independent Validation: TCGA-LAML (n=173) ===')
t_expr = pd.read_csv(os.path.join(CBIO, 'laml_tcga_pan_can_atlas_2018_expr.csv'), index_col=0)
t_clin1 = pd.read_csv(os.path.join(CBIO, 'laml_tcga_pan_can_atlas_2018_clinical.csv'))
t_clin2 = pd.read_csv(os.path.join(CBIO, 'laml_tcga_clinical.csv'))
t_mut = pd.read_csv(os.path.join(CBIO, 'laml_tcga_pan_can_atlas_2018_mutations.csv'), index_col=0)

df_t = t_expr.reset_index().rename(columns={'index':'sampleId'}).merge(t_clin1, on='sampleId', how='left')
extra_cols = [c for c in t_clin2.columns if c not in df_t.columns or c == 'sampleId']
df_t = df_t.merge(t_clin2[extra_cols], on='sampleId', how='left')
df_t = df_t.merge(t_mut.add_prefix('MUT_').reset_index().rename(columns={'index':'sampleId'}), on='sampleId', how='left')

print('TCGA extra clinical cols:', [c for c in t_clin2.columns if any(k in c.lower() for k in ['blast','wbc','fab','risk','cyto','os','age','plat','hemo'])])

for g in HOXA_CORE + HOXB_CORE:
    if g in df_t.columns:
        v = np.log2(np.clip(df_t[g].astype(float), 0, None) + 1.0)
        df_t[g + '_log'] = v
        df_t[g + '_z'] = (v - v.mean()) / (v.std() + 1e-8)

df_t['HOXA_score'] = df_t[[g + '_z' for g in HOXA_CORE if g in df_t.columns]].mean(axis=1)
df_t['HOXB_score'] = df_t[[g + '_z' for g in HOXB_CORE if g in df_t.columns]].mean(axis=1)
df_t['HOX_AB_mean'] = 0.5 * (df_t['HOXA_score'] + df_t['HOXB_score'])
df_t['HOX_AB_diff'] = df_t['HOXA_score'] - df_t['HOXB_score']

ta_m, tb_m = df_t['HOXA_score'].median(), df_t['HOXB_score'].median()
df_t['HOX_subtype'] = np.where((df_t['HOXA_score']>=ta_m)&(df_t['HOXB_score']>=tb_m), 'HOXA+HOXB+',
                      np.where((df_t['HOXA_score']>=ta_m)&(df_t['HOXB_score']<tb_m), 'HOXA+HOXB-',
                      np.where((df_t['HOXA_score']<ta_m)&(df_t['HOXB_score']>=tb_m), 'HOXA-HOXB+', 'HOXA-HOXB-')))

df_t['OS_months'] = pd.to_numeric(df_t['OS_MONTHS'], errors='coerce')
df_t['OS_event'] = df_t['OS_STATUS'].astype(str).str.startswith('1').astype(float)
df_t.loc[df_t['OS_STATUS'].isna(), 'OS_event'] = np.nan

ts = df_t.dropna(subset=['OS_months','OS_event'])
ts = ts[ts['OS_months'] > 0]
print(f"TCGA-LAML valid survival n={len(ts)}, events={int(ts['OS_event'].sum())}")
print(f"TCGA HOXA vs HOXB Spearman rho={df_t['HOXA_score'].corr(df_t['HOXB_score'], method='spearman'):.3f}")
stat_lr, p_lr = survdiff(ts['OS_months'].values, ts['OS_event'].values, ts['HOX_subtype'].values)
print(f'TCGA 4-Quadrant Log-Rank: chi2={stat_lr:.2f}, p={p_lr:.3e}')
for feat in ['HOXA_score', 'HOXB_score', 'HOX_AB_mean', 'HOX_AB_diff']:
    x = (ts[feat] - ts[feat].mean()) / ts[feat].std()
    rc = PHReg(ts['OS_months'].values, x.values.reshape(-1,1), status=ts['OS_event'].values).fit()
    print(f'  TCGA Cox {feat:14s}: HR={np.exp(rc.params[0]):.3f}, p={rc.pvalues[0]:.3e}')

# Save processed master tables for plotting
df_b_pat.to_csv(os.path.join(RES, 'beataml2_processed_unique.csv'), index=False)
df_b_init.to_csv(os.path.join(RES, 'beataml2_processed_initdx.csv'), index=False)
df_t.to_csv(os.path.join(RES, 'tcga_laml_processed.csv'), index=False)
print('\nDONE BeatAML 2.0 + TCGA-LAML preliminary analysis!', flush=True)
