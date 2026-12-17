import os
import warnings
import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings('ignore')

BASE = r'd:\onedrive\01-研究\2026-32 AML HOX'
RES = os.path.join(BASE, 'results')
fimm_dir = r'D:\onedrive\03-仓储\09_大件\FIMM_AML_Malani2022'

f_lib = pd.read_excel(os.path.join(fimm_dir, '非测序数据', 'File_2_Drug_library_515D.xlsx'))
f_sdss = pd.read_excel(os.path.join(fimm_dir, '非测序数据', 'File_3.1_Drug_response_sDSS_164S_17Healthy.xlsx'))
fimm = pd.read_csv(os.path.join(RES, 'phaseD_fimm_515drugs_du_hox_replication.csv'))

# Map FIMM Drug_ID -> Drug_name & Mechanism/Target from File_2_Drug_library_515D.xlsx
print('FIMM lib cols:', list(f_lib.columns))
id_to_name = dict(zip(f_sdss['Drug_ID'].astype(str), f_sdss['Drug_name'].astype(str)))
id_to_mech = {}
if 'FIMM_ID' in f_lib.columns or 'Drug_ID' in f_lib.columns:
    idc = 'Drug_ID' if 'Drug_ID' in f_lib.columns else 'FIMM_ID'
    mc = next((c for c in f_lib.columns if 'mech' in c.lower() or 'target' in c.lower() or 'class' in c.lower()), None)
    if mc:
        id_to_mech = dict(zip(f_lib[idc].astype(str), f_lib[mc].astype(str)))

fimm['Drug_ID'] = fimm['Drug'].astype(str)
fimm['Drug_name'] = fimm['Drug_ID'].map(id_to_name).fillna(fimm['Drug_ID'])
fimm['Mechanism'] = fimm['Drug_ID'].map(id_to_mech).fillna('')
fimm.to_csv(os.path.join(RES, 'phaseD_fimm_515drugs_du_hox_named.csv'), index=False)

print('\n=== FIMM (N=132 PRIMARY AML) TOP 25 MOST DIVERGENT DRUGS: DU-HOX vs PRIM-HOX ===')
print('  [Positive d_sDSS = DU-HOX MORE SENSITIVE; Negative d_sDSS = DU-HOX MORE RESISTANT]')
print(fimm.dropna(subset=['p_DU_vs_Prim']).sort_values('p_DU_vs_Prim')[['Drug_name','Mechanism','N','Med_sDSS_DU_HOX','Med_sDSS_Prim_HOX','d_sDSS_DU_minus_Prim','p_DU_vs_Prim','q_DU_vs_Prim','rho_DU_HOX_full']].head(25).to_string(index=False))

print('\n=== FIMM KEY MECHANISTIC REPLICATION PANEL ===')
kws = ['venetoclax','navitoclax','s63845','azd5991','a-1210477','azacitidine','decitabine','panobinostat','vorinostat','belinostat','trametinib','selumetinib','cobimetinib','binimetinib','pimasertib','alvocidib','flavopiridol','dinaciclib','sns-032','at7519','otx015','otx-015','birabresib','jq1','dasatinib','idelalisib','rapamycin','sirolimus','everolimus','temsirolimus','sorafenib','quizartinib','gilteritinib','midostaurin','pinometostat','cytarabine','idarubicin','daunorubicin','bortezomib']
rep = fimm[fimm['Drug_name'].str.lower().apply(lambda x: any(k in x for k in kws))].sort_values('d_sDSS_DU_minus_Prim')
print(rep[['Drug_name','Mechanism','N','Med_sDSS_DU_HOX','Med_sDSS_Prim_HOX','d_sDSS_DU_minus_Prim','p_DU_vs_Prim','rho_DU_HOX_full','rho_DU_minus_Prim_sc30']].to_string(index=False))

# =============================================================================
# Cross-Cohort Concordance: BeatAML 2.0 (N=471) vs FIMM (N=132) Overlapping Drugs!
# =============================================================================
ba_d = pd.read_csv(os.path.join(RES, 'phaseA_beataml2_drug_scan_all.csv'))
def norm_d(s):
    s = str(s).lower().split('(')[0].strip().replace('-', '').replace(' ', '')
    return s

ba_d['dkey'] = ba_d['Drug'].apply(norm_d)
fimm['dkey'] = fimm['Drug_name'].apply(norm_d)
ov = ba_d.merge(fimm, on='dkey', how='inner', suffixes=('_BA', '_FIMM'))
ov = ov.dropna(subset=['rho_DU_HOX_full_BA', 'rho_DU_HOX_full_FIMM']).drop_duplicates(subset=['dkey'])
# Note: BeatAML AUC higher = RESISTANT; FIMM sDSS higher = SENSITIVE -> so exact replication means NEGATIVE correlation between BA_rho and FIMM_rho (or POSITIVE between -BA_rho and FIMM_rho)!
ov['BA_Sens_rho'] = -ov['rho_DU_HOX_full_BA']
ov['FIMM_Sens_rho'] = ov['rho_DU_HOX_full_FIMM']
r_conc, p_conc = stats.spearmanr(ov['BA_Sens_rho'], ov['FIMM_Sens_rho'])
r_p, p_p = stats.pearsonr(ov['BA_Sens_rho'], ov['FIMM_Sens_rho'])
print(f'\n>>> CROSS-COHORT EX VIVO DRUG REPLICATION CONCORDANCE (BeatAML 2.0 vs FIMM, N={len(ov)} shared drugs): <<<')
print(f'    Spearman r = +{r_conc:.3f} (p = {p_conc:.3g}) | Pearson r = +{r_p:.3f} (p = {p_p:.3g})!')
ov.to_csv(os.path.join(RES, 'phaseD_beataml_vs_fimm_drug_concordance.csv'), index=False)

# Print shared top concordant drugs (both cohorts agree on direction!)
ov['Concord_Score'] = ov['BA_Sens_rho'] * ov['FIMM_Sens_rho']
print('\nTop 18 Concordant Shared Drugs (Both BeatAML 2.0 & FIMM agree!):')
print(ov.sort_values('Concord_Score', ascending=False)[['Drug_name','BA_Sens_rho','FIMM_Sens_rho','dAUC_DU_vs_PrimHOX','d_sDSS_DU_minus_Prim','p_DU_vs_PrimHOX','p_DU_vs_Prim']].head(18).to_string(index=False))
