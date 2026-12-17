import os, warnings
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.duration.hazard_regression import PHReg
from sklearn.metrics import roc_auc_score

warnings.filterwarnings('ignore')
BASE = r'd:\onedrive\01-研究\2026-32 AML HOX'
RES = os.path.join(BASE, 'results')

m = pd.read_csv(os.path.join(RES, 'phaseC_gse58831_merged_clinical.csv'))
mds = m[m['Type'] == 'MDS'].copy()

# Inspect AML_status & AML_progression_days carefully!
print('AML_status value_counts:', mds['AML_status'].value_counts(dropna=False).to_dict())
print('Status (OS) value_counts:', mds['Status'].value_counts(dropna=False).to_dict())
print('WHO_category value_counts:', mds['WHO_category'].value_counts(dropna=False).to_dict())

# Proper AML Transformation (Time-to-AML, censoring non-progressors at Survival_days) & LFS (AML or Death)
mds['Surv_d'] = pd.to_numeric(mds['Survival_days'], errors='coerce')
mds['AML_d'] = pd.to_numeric(mds['AML_progression_days'], errors='coerce')
mds['OS_ev'] = pd.to_numeric(mds['Status'], errors='coerce')
mds['AML_ev'] = pd.to_numeric(mds['AML_status'], errors='coerce').fillna(0.0)
# Only count valid survival follow-up patients (Surv_d > 0)
valid_fu = mds[mds['Surv_d'] > 0].copy()
# For AML progressors with positive AML_d use AML_d, else Surv_d
valid_fu['T_AML_mo'] = np.where((valid_fu['AML_ev'] == 1) & (valid_fu['AML_d'] > 0), valid_fu['AML_d'], valid_fu['Surv_d']) / 30.4375
valid_fu['LFS_ev'] = ((valid_fu['AML_ev'] == 1) | (valid_fu['OS_ev'] == 1)).astype(float)
valid_fu['AGE'] = pd.to_numeric(valid_fu['Age'], errors='coerce')
valid_fu['IPSS_num'] = pd.to_numeric(valid_fu['ipss'], errors='coerce')
valid_fu['BM_BLASTS'] = pd.to_numeric(valid_fu['BM_blasts_pct'], errors='coerce')

print(f'Valid follow-up MDS: N={len(valid_fu)}, Deaths={int(valid_fu["OS_ev"].sum())}, AML_transformations={int(valid_fu["AML_ev"].sum())}, LFS_events={int(valid_fu["LFS_ev"].sum())}')

feats = ['HOXA_score','HOXB_score','HOX_AB_diff','HOXA3','HOXA7','HOXA9','HOXA10','HOXB2','HOXB3','HOXB5','HOXB6','MEIS1','PBX3','HLF','MECOM','MCL1','BCL2','KLF1','GATA1','HBB']
for f in feats:
    if f in valid_fu.columns:
        x = pd.to_numeric(valid_fu[f], errors='coerce')
        valid_fu[f + '_z'] = (x - x.mean()) / x.std()

rows = []
print('\n=== GSE58831 MDS AML TRANSFORMATION (Time-to-AML, n=%d, %d events) & LFS ===' % (len(valid_fu), int(valid_fu['AML_ev'].sum())))
for endp, ecol in [('AML_Transformation', 'AML_ev'), ('LFS_AML_or_Death', 'LFS_ev')]:
    print(f'\n--- {endp} ---')
    for f in feats:
        if f + '_z' not in valid_fu.columns: continue
        sub = valid_fu[['T_AML_mo', ecol, f + '_z', 'AGE', 'IPSS_num']].dropna()
        ru = PHReg(sub['T_AML_mo'].values, sub[[f + '_z']].values, status=sub[ecol].values).fit()
        hr_u, p_u = float(np.exp(ru.params[0])), float(ru.pvalues[0])
        rm = PHReg(sub['T_AML_mo'].values, sub[[f + '_z', 'AGE', 'IPSS_num']].values, status=sub[ecol].values).fit()
        hr_m, p_m = float(np.exp(rm.params[0])), float(rm.pvalues[0])
        auc = roc_auc_score(sub[ecol], sub[f + '_z'])
        rows.append({'Endpoint': endp, 'Feature': f, 'N': len(sub), 'Events': int(sub[ecol].sum()),
                     'HR_uni': round(hr_u, 3), 'p_uni': p_u, 'HR_adjAgeIPSS': round(hr_m, 3), 'p_adjAgeIPSS': p_m, 'AUROC': round(auc, 3)})
        if p_u < 0.10 or p_m < 0.10 or f in ['HOXA_score','HOXB_score','HOXA9','HOXB2','HOXB6','HLF']:
            print(f'  {f:12s}: Uni HR={hr_u:.3f} (p={p_u:.3g}, AUC={auc:.3f}) | Adj Age+IPSS HR={hr_m:.3f} (p={p_m:.3g})')

pd.DataFrame(rows).to_csv(os.path.join(RES, 'phaseC_gse58831_aml_transformation_lfs.csv'), index=False)

# Also check HOX across WHO categories in GSE58831!
print('\n=== GSE58831 HOX BY WHO CATEGORY ===')
who_cols = [c for c in ['HOXA_score','HOXB_score','HOXA9','HOXB2','HOXB3','HOXB6','MEIS1','HLF','KLF1','GATA1','MCL1'] if c in mds.columns]
print(mds.groupby('WHO_category')[who_cols].median().round(2).to_string())
