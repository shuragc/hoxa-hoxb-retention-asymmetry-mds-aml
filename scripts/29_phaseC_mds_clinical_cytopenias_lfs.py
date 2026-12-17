import os
import warnings
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.duration.hazard_regression import PHReg
import statsmodels.api as sm

warnings.filterwarnings('ignore')

BASE = r'd:\onedrive\01-研究\2026-32 AML HOX'
DATA = os.path.join(BASE, 'data')
RES = os.path.join(BASE, 'results')

# 1. Parse Gerstung 2015 Supplementary Data 1 (find exact header row)
xl_path = os.path.join(DATA, 'geo', 'GSE58831', '41467_2015_BFncomms6901_MOESM123_ESM.xlsx')
raw = pd.read_excel(xl_path, header=None)
hdr_row = None
for i in range(15):
    vals = [str(x).strip() for x in raw.iloc[i].tolist()]
    if any(v in ['PDID', 'ArrayID', 'GEOID', 'Sample', 'WHO_category', 'HB', 'PLT', 'ANC'] for v in vals) or sum(v != 'nan' for v in vals) > 15:
        if any(k in ' '.join(vals).upper() for k in ['PDID', 'HB', 'PLT', 'AGE', 'GENDER', 'OS', 'WHO']):
            hdr_row = i
            break
print(f'Detected header row: {hdr_row}')
clin = pd.read_excel(xl_path, header=hdr_row)
print(f'Gerstung clinical table shape: {clin.shape}')
print('Columns:', list(clin.columns))
print(clin.head(4).to_string())

# 2. Load GSE58831 processed HOX expression table
g58 = pd.read_csv(os.path.join(RES, 'gse58831_mds_cd34_processed.csv'))
print(f'\nGSE58831 processed shape: {g58.shape}')
print('GSE58831 cols:', list(g58.columns)[:25])
print('GSE58831 head IDs:', g58.iloc[:5, :4].to_string())

# Find best join key between clin and g58
best_k_clin, best_k_g58, best_n = None, None, 0
for cc in clin.columns[:12]:
    s_c = set(clin[cc].dropna().astype(str).str.strip())
    for gc in g58.columns[:8]:
        s_g = set(g58[gc].dropna().astype(str).str.strip())
        ov = len(s_c & s_g)
        if ov > best_n:
            best_n, best_k_clin, best_k_g58 = ov, cc, gc
print(f'\nBest join key: clin[{best_k_clin}] <-> g58[{best_k_g58}] (overlap={best_n})')

if best_n < 100:
    # Try matching stripped prefix/suffix (e.g. MDS009 vs PD...)
    for cc in clin.columns[:12]:
        s_c = set(clin[cc].dropna().astype(str).str.strip().str.upper())
        for gc in g58.columns[:8]:
            s_g = set(g58[gc].dropna().astype(str).str.strip().str.upper())
            ov = len(s_c & s_g)
            if ov > best_n:
                best_n, best_k_clin, best_k_g58 = ov, cc, gc
    print(f'Case-insensitive best join: clin[{best_k_clin}] <-> g58[{best_k_g58}] (overlap={best_n})')

clin['_join'] = clin[best_k_clin].astype(str).str.strip().str.upper()
g58['_join'] = g58[best_k_g58].astype(str).str.strip().str.upper()
m = g58.merge(clin, on='_join', how='inner', suffixes=('', '_clin'))
print(f'Merged GSE58831 + Gerstung clinical: {m.shape}')

# Save merged table immediately for downstream analysis
m.to_csv(os.path.join(RES, 'phaseC_gse58831_merged_clinical.csv'), index=False)

# Identify MDS patients only
mds = m[~m['disease'].astype(str).str.contains('healthy|normal|ctrl', case=False, na=False)].copy() if 'disease' in m.columns else m.copy()
if len(mds) > 165:
    # check WHO or status column
    for c in ['status', 'Group', 'Disease', 'WHO', 'WHO_category', 'Diagnosis']:
        if c in m.columns:
            print(f'  {c}:', m[c].value_counts(dropna=False).head(10).to_dict())
print(f'MDS patients in merged table: {len(mds)}')

# Standardize HOX features in MDS
hox_feats = [c for c in ['HOXA_score','HOXB_score','HOX_AB_diff','HOXA3','HOXA5','HOXA7','HOXA9','HOXA10','HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','MEIS1','PBX3','HLF','MECOM','KLF1','GATA1','HBB','CDA','SAMHD1','BCL2','MCL1'] if c in mds.columns]

# Auto-detect clinical blood count, blast, survival, AML transformation columns
num_clin_cols = []
for c in clin.columns:
    if c == best_k_clin: continue
    s = pd.to_numeric(mds[c], errors='coerce') if c in mds.columns else pd.Series(dtype=float)
    if s.notna().sum() >= 50 and s.nunique() >= 5:
        num_clin_cols.append(c)
print('\nNumeric clinical variables detected:', num_clin_cols)

# 3. Correlate HOX genes/scores with real clinical blood counts (HB, PLT, ANC, WBC, BM_BLASTS, RS, AGE)!
blood_rows = []
print('\n=== GSE58831 REAL MDS CLINICAL BLOOD COUNTS & BLASTS vs HOX EXPRESSION ===')
for clin_c in num_clin_cols:
    y = pd.to_numeric(mds[clin_c], errors='coerce')
    for hf in hox_feats:
        x = pd.to_numeric(mds[hf], errors='coerce')
        valid = x.notna() & y.notna()
        if valid.sum() < 40: continue
        r, p = stats.spearmanr(x[valid], y[valid])
        blood_rows.append({'Clinical_Var': clin_c, 'HOX_Feature': hf, 'N': int(valid.sum()), 'Spearman_rho': round(float(r), 3), 'p_value': float(p)})

blood_df = pd.DataFrame(blood_rows)
blood_df.to_csv(os.path.join(RES, 'phaseC_gse58831_mds_blood_corrs.csv'), index=False)

for clin_c in num_clin_cols:
    sub = blood_df[(blood_df['Clinical_Var'] == clin_c) & (blood_df['p_value'] < 0.05)].sort_values('p_value')
    if len(sub) > 0:
        print(f'\n--- {clin_c} (N={sub["N"].iloc[0]}) significant HOX correlates (p<0.05) ---')
        print(sub[['HOX_Feature','Spearman_rho','p_value']].head(10).to_string(index=False))

# 4. Partial correlations of HOX with HB / PLT / ANC controlling for BM_BLASTS & AGE!
blast_col = next((c for c in num_clin_cols if 'blast' in c.lower()), None)
age_col = next((c for c in num_clin_cols if c.lower() in ['age', 'age_at_dx', 'age_dx']), None)
hb_col = next((c for c in num_clin_cols if c.lower() in ['hb', 'hgb', 'hemoglobin']), None)
plt_col = next((c for c in num_clin_cols if 'plt' in c.lower() or 'plat' in c.lower()), None)
anc_col = next((c for c in num_clin_cols if c.lower() in ['anc', 'neut', 'neutrophils', 'pmn']), None)
print(f'\nKey clinical cols identified: HB={hb_col}, PLT={plt_col}, ANC={anc_col}, BLAST={blast_col}, AGE={age_col}')

if blast_col and age_col:
    print('\n=== PARTIAL OLS: MDS CYTOPENIAS (HB/PLT/ANC) ~ HOX + BM_BLASTS + AGE ===')
    for cy_c in [c for c in [hb_col, plt_col, anc_col] if c]:
        for hf in ['HOXA_score', 'HOXB_score', 'HOXA9', 'HOXA10', 'HOXB2', 'HOXB6', 'MEIS1', 'HLF']:
            if hf not in mds.columns: continue
            sub = pd.DataFrame({
                'Y': pd.to_numeric(mds[cy_c], errors='coerce'),
                'X': pd.to_numeric(mds[hf], errors='coerce'),
                'Blast': pd.to_numeric(mds[blast_col], errors='coerce'),
                'Age': pd.to_numeric(mds[age_col], errors='coerce'),
            }).dropna()
            if len(sub) < 50: continue
            sub['X_z'] = (sub['X'] - sub['X'].mean()) / sub['X'].std()
            if cy_c in [plt_col, anc_col]:
                sub['Y_use'] = np.log1p(np.maximum(sub['Y'], 0))
            else:
                sub['Y_use'] = sub['Y']
            res = sm.OLS(sub['Y_use'], sm.add_constant(sub[['X_z', 'Blast', 'Age']])).fit()
            if res.pvalues['X_z'] < 0.10:
                print(f'  {cy_c:10s} ~ {hf:12s} (adj Blast+Age, N={len(sub):3d}): Beta={res.params["X_z"]:+.3f}, p={res.pvalues["X_z"]:.4g}')

# 5. MDS Survival (OS & AML-Transformation / LFS) Cox Regression!
surv_cols = [c for c in clin.columns if any(k in c.lower() for k in ['os', 'surv', 'aml', 'lfs', 'efs', 'time', 'status', 'dead', 'death', 'prog', 'ipss'])]
print('\nSurvival / progression / IPSS columns in Gerstung table:', surv_cols)
for sc_c in surv_cols:
    if sc_c in mds.columns:
        print(f'  {sc_c}: sample vals = {mds[sc_c].dropna().head(5).tolist()}')
