import os
import re
import glob
import warnings
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats
import statsmodels.formula.api as smf

warnings.filterwarnings('ignore')

BASE = r'd:\onedrive\01-研究\2026-32 AML HOX'
G180_DIR = os.path.join(BASE, 'data', 'scrna', 'GSE180298')
RES = os.path.join(BASE, 'results')

TARGET_GENES = sorted(set([
    'HOXA1','HOXA2','HOXA3','HOXA4','HOXA5','HOXA6','HOXA7','HOXA9','HOXA10','HOXA11','HOXA13',
    'HOXB1','HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','HOXB7','HOXB8','HOXB9','HOXB13',
    'HOTAIRM1','HOTTIP','HOXA-AS2','HOXA-AS3','HOXB-AS1','HOXB-AS3',
    'MEIS1','MEIS2','PBX1','PBX2','PBX3','HLF','MECOM','CD34','PROM1','ADGRG1','AVP','CRHBP',
    'GATA2','MPO','ELANE','AZU1','PRTN3','LYZ','CD14','S100A8','S100A9','VCAN','FCN1','CD36',
    'GATA1','KLF1','HBB','HBA1','ITGA2B','PF4','DNTT','CD79A','CD3D','NKG7',
    'BCL2','MCL1','BCL2L1','UCK1','UCK2','DCK','CDA','SAMHD1','NPM1','DNMT3A','DNMT3B','EZH2','KMT2A','MEN1','CTCF'
]))
TARGET_SET = set(TARGET_GENES)
HOXA_G = ['HOXA1','HOXA2','HOXA3','HOXA4','HOXA5','HOXA6','HOXA7','HOXA9','HOXA10','HOXA11','HOXA13']
HOXB_G = ['HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','HOXB7','HOXB8','HOXB9']

# Load author metadata (all 12 donors: 5 Young, 3 Elderly, 4 MDS -> 116,955 cells!)
meta_list = []
for fn, cond in [('GSE180298_young_metadata.txt.gz', 'Young_Healthy'),
                 ('GSE180298_elderly_metadata.txt.gz', 'Elderly_Healthy'),
                 ('GSE180298_mds_metadata.txt.gz', 'MDS')]:
    m = pd.read_csv(os.path.join(G180_DIR, fn), sep='\t')
    m = m.reset_index().rename(columns={'index': 'CellKey'})
    m['MetaCond'] = cond
    meta_list.append(m)
meta_all = pd.concat(meta_list, ignore_index=True)
print(f'Author metadata total: {len(meta_all):,} cells')

# Parse all completed .h5 files
h5_files = sorted(glob.glob(os.path.join(G180_DIR, '*_filtered_feature_bc_matrix.h5')))
print(f'Found {len(h5_files)} completed GSE180298 donor h5 files:')

dfs = []
for p in h5_files:
    fn = os.path.basename(p)
    sid = fn.replace('_filtered_feature_bc_matrix.h5', '').split('_', 1)[1]
    cond = 'MDS' if 'mds' in sid else ('Elderly_Healthy' if 'elderly' in sid else 'Young_Healthy')
    with h5py.File(p, 'r') as f:
        grp = f[list(f.keys())[0]]
        mat = sp.csc_matrix((grp['data'][:], grp['indices'][:], grp['indptr'][:]), shape=grp['shape'][:])
        barcodes = [x.decode('utf-8') for x in grp['barcodes'][:]]
        if 'gene_names' in grp:
            feat_names = [x.decode('utf-8') for x in grp['gene_names'][:]]
        else:
            feat_names = [x.decode('utf-8') for x in grp['features']['name'][:]]
    total_umi = np.asarray(mat.sum(axis=0)).ravel().astype(np.float64)
    denom = np.where(total_umi > 0, total_umi, 1.0)
    g2i = {}
    for i_g, g in enumerate(feat_names):
        if g in TARGET_SET:
            g2i.setdefault(g, []).append(i_g)
    cell_keys = [b.split('-')[0] + '_' + sid for b in barcodes]
    d = {'CellKey': cell_keys, 'Donor': sid, 'Condition': cond, 'TotalUMI': total_umi}
    for g in TARGET_GENES:
        if g in g2i:
            arr = np.asarray(mat[g2i[g], :].sum(axis=0)).ravel().astype(np.float64)
            d[g] = np.log1p(arr / denom * 10000.0)
        else:
            d[g] = 0.0
    df_s = pd.DataFrame(d).merge(meta_all[['CellKey','UMAP1','UMAP2','CellType']], on='CellKey', how='inner')
    print(f'  {sid:10s} ({cond:15s}): {len(df_s):6,d} annotated cells')
    dfs.append(df_s)

sc = pd.concat(dfs, ignore_index=True)
sc['HOXA_mean'] = sc[[g for g in HOXA_G if g in sc.columns]].mean(axis=1)
sc['HOXB_mean'] = sc[[g for g in HOXB_G if g in sc.columns]].mean(axis=1)
sc['HOXA_pos'] = (sc['HOXA_mean'] > 0).astype(int)
sc['HOXB_pos'] = (sc['HOXB_mean'] > 0).astype(int)
sc['HOXB2_pos'] = (sc['HOXB2'] > 0).astype(int)

out_sc = os.path.join(BASE, 'data', 'scrna', 'gse180298_full_hox_sc.csv.gz')
sc.to_csv(out_sc, index=False, compression='gzip')
print(f'\nSAVED FULL GSE180298 CD34+ HSPC TABLE: {len(sc):,} annotated cells across {sc["Donor"].nunique()} donors!')
print('Donors per condition:', sc.groupby('Condition')['Donor'].nunique().to_dict())

# Harmonize CellType labels into clean hematopoietic hierarchy
def map_ct(c):
    s = str(c)
    if s == 'HSC': return 'HSC'
    if s == 'LMPP': return 'LMPP'
    if s == 'GMP': return 'GMP'
    if 'Granulocyte' in s: return 'GMP_Granulocytes'
    if s == 'MEP': return 'MEP'
    if 'Early Erythroid' in s or 'Erythroid_early' in s or s == 'EarlyErythroid': return 'Erythroid_early'
    if 'Late Erythroid' in s or 'Erythroid_late' in s or s == 'LateErythroid': return 'Erythroid_late'
    if 'Megakaryocyte' in s or s == 'MK' or s == 'Mk': return 'Megakaryocytes'
    if 'Monocyte' in s: return 'Monocytes'
    if 'DC' in s or 'pDC' in s: return 'pDC'
    return s

print('Raw CellType counts:', sc['CellType'].value_counts().head(15).to_dict())
sc['Lineage'] = sc['CellType'].apply(map_ct)

# =============================================================================
# 1. PER-DONOR SENSITIVITY TABLE (Verify NO single MDS donor dominates!)
# =============================================================================
print('\n=== 1. PER-DONOR HOX & HLF SUMMARY ACROSS ALL 12 DONORS ===')
donor_sum = sc.groupby(['Condition', 'Donor']).agg(
    N_cells=('HOXA_mean', 'size'),
    HOXA_pct=('HOXA_pos', lambda x: round(100*x.mean(), 1)),
    HOXB_pct=('HOXB_pos', lambda x: round(100*x.mean(), 1)),
    HOXB2_pct=('HOXB2_pos', lambda x: round(100*x.mean(), 1)),
    HOXA9=('HOXA9', lambda x: round(x.mean(), 3)),
    HOXB2=('HOXB2', lambda x: round(x.mean(), 3)),
    HOXB_AS3=('HOXB-AS3', lambda x: round(x.mean(), 3)),
    HLF=('HLF', lambda x: round(x.mean(), 3)),
    GATA1=('GATA1', lambda x: round(x.mean(), 3)),
    KLF1=('KLF1', lambda x: round(x.mean(), 3)),
).reset_index()
donor_sum.to_csv(os.path.join(RES, 'phaseB_gse180298_per_donor_summary.csv'), index=False)
print(donor_sum.to_string(index=False))

# =============================================================================
# 2. RIGOROUS DONOR-LEVEL PSEUDOBULK + LINEAR MIXED-EFFECTS MODEL (MDS vs Elderly vs Young)
# =============================================================================
pb = sc.groupby(['Condition', 'Donor', 'Lineage']).agg(
    N_cells=('HOXA_mean', 'size'),
    HOXA_pct=('HOXA_pos', lambda x: 100*x.mean()),
    HOXB_pct=('HOXB_pos', lambda x: 100*x.mean()),
    HOXB2_pct=('HOXB2_pos', lambda x: 100*x.mean()),
    HOXA_mean=('HOXA_mean', 'mean'),
    HOXB_mean=('HOXB_mean', 'mean'),
    HOXA9=('HOXA9', 'mean'),
    HOXB2=('HOXB2', 'mean'),
    HOXB4=('HOXB4', 'mean'),
    HOXB_AS3=('HOXB-AS3', 'mean'),
    MEIS1=('MEIS1', 'mean'),
    HLF=('HLF', 'mean'),
    GATA1=('GATA1', 'mean'),
    KLF1=('KLF1', 'mean'),
).reset_index()
pb.to_csv(os.path.join(RES, 'phaseB_gse180298_full_donor_pseudobulk.csv'), index=False)

lineages = ['HSC','LMPP','GMP','GMP_Granulocytes','MEP','Erythroid_early','Erythroid_late','Megakaryocytes','Monocytes','pDC']
# Filter to lineages actually present
lineages = [l for l in lineages if (sc['Lineage'] == l).sum() >= 100]

print('\n=== 2. FULL 12-DONOR PSEUDOBULK + MIXED-EFFECTS (MDS vs Age-Matched Elderly vs Young) ===')
stat_rows = []
for lin in lineages:
    sub_pb = pb[(pb['Lineage'] == lin) & (pb['N_cells'] >= 15)]
    y_pb = sub_pb[sub_pb['Condition'] == 'Young_Healthy']
    e_pb = sub_pb[sub_pb['Condition'] == 'Elderly_Healthy']
    m_pb = sub_pb[sub_pb['Condition'] == 'MDS']

    # Donor-level Welch t-test / Mann-Whitney U (MDS vs Elderly, MDS vs All Healthy, Elderly vs Young)
    def pb_test(a, b):
        if len(a) >= 2 and len(b) >= 2:
            p_mw = stats.mannwhitneyu(a, b)[1]
            p_t = stats.ttest_ind(a, b, equal_var=False)[1]
            return float(p_mw), float(p_t)
        return np.nan, np.nan

    p_mw_ha, p_t_ha = pb_test(m_pb['HOXA_pct'], e_pb['HOXA_pct'])
    p_mw_hb, p_t_hb = pb_test(m_pb['HOXB_pct'], e_pb['HOXB_pct'])
    p_mw_b2, p_t_b2 = pb_test(m_pb['HOXB2'], e_pb['HOXB2'])
    p_mw_b2_allH, p_t_b2_allH = pb_test(m_pb['HOXB2'], sub_pb[sub_pb['Condition'] != 'MDS']['HOXB2'])
    p_mw_hlf, p_t_hlf = pb_test(m_pb['HLF'], e_pb['HLF'])

    # Cell-level LMM with Donor random intercept (MDS vs Elderly)
    sub_me = sc[(sc['Lineage'] == lin) & (sc['Condition'].isin(['MDS', 'Elderly_Healthy']))].copy()
    sub_me['IsMDS'] = (sub_me['Condition'] == 'MDS').astype(float)
    lmm_res = {}
    for col in ['HOXA_mean', 'HOXB_mean', 'HOXB2', 'HLF']:
        try:
            fit = smf.mixedlm(f'{col} ~ IsMDS', sub_me, groups=sub_me['Donor']).fit(reml=False)
            lmm_res[col] = (float(fit.params['IsMDS']), float(fit.pvalues['IsMDS']))
        except Exception:
            lmm_res[col] = (np.nan, np.nan)

    # Also cell-level LMM MDS vs All Healthy (Young+Elderly) for pure MDS-specific HOXB2
    sub_all = sc[sc['Lineage'] == lin].copy()
    sub_all['IsMDS'] = (sub_all['Condition'] == 'MDS').astype(float)
    try:
        fit_b2_all = smf.mixedlm('HOXB2 ~ IsMDS', sub_all, groups=sub_all['Donor']).fit(reml=False)
        lmm_b2_all_p = float(fit_b2_all.pvalues['IsMDS'])
    except Exception:
        lmm_b2_all_p = np.nan

    row = {
        'Lineage': lin,
        'N_donors_Y_E_M': f'{len(y_pb)}/{len(e_pb)}/{len(m_pb)}',
        'N_cells_Y_E_M': f'{int(y_pb["N_cells"].sum())}/{int(e_pb["N_cells"].sum())}/{int(m_pb["N_cells"].sum())}',
        'HOXA_pct_Y': round(float(y_pb['HOXA_pct'].mean()), 1) if len(y_pb) else np.nan,
        'HOXA_pct_E': round(float(e_pb['HOXA_pct'].mean()), 1) if len(e_pb) else np.nan,
        'HOXA_pct_M': round(float(m_pb['HOXA_pct'].mean()), 1) if len(m_pb) else np.nan,
        'PB_t_p_HOXA_MvE': p_t_ha, 'LMM_p_HOXA_MvE': lmm_res['HOXA_mean'][1],
        'HOXB_pct_Y': round(float(y_pb['HOXB_pct'].mean()), 1) if len(y_pb) else np.nan,
        'HOXB_pct_E': round(float(e_pb['HOXB_pct'].mean()), 1) if len(e_pb) else np.nan,
        'HOXB_pct_M': round(float(m_pb['HOXB_pct'].mean()), 1) if len(m_pb) else np.nan,
        'PB_t_p_HOXB_MvE': p_t_hb, 'LMM_p_HOXB_MvE': lmm_res['HOXB_mean'][1],
        'HOXB2_Y': round(float(y_pb['HOXB2'].mean()), 3) if len(y_pb) else np.nan,
        'HOXB2_E': round(float(e_pb['HOXB2'].mean()), 3) if len(e_pb) else np.nan,
        'HOXB2_M': round(float(m_pb['HOXB2'].mean()), 3) if len(m_pb) else np.nan,
        'PB_t_p_HOXB2_MvE': p_t_b2, 'PB_t_p_HOXB2_MvAllH': p_t_b2_allH,
        'LMM_p_HOXB2_MvE': lmm_res['HOXB2'][1], 'LMM_p_HOXB2_MvAllH': lmm_b2_all_p,
        'HLF_E': round(float(e_pb['HLF'].mean()), 3) if len(e_pb) else np.nan,
        'HLF_M': round(float(m_pb['HLF'].mean()), 3) if len(m_pb) else np.nan,
        'LMM_p_HLF_MvE': lmm_res['HLF'][1],
    }
    stat_rows.append(row)

st_df = pd.DataFrame(stat_rows)
st_df.to_csv(os.path.join(RES, 'phaseB_gse180298_full12_pseudobulk_lmm.csv'), index=False)
print(st_df[['Lineage','N_donors_Y_E_M','HOXA_pct_Y','HOXA_pct_E','HOXA_pct_M','LMM_p_HOXA_MvE','HOXB_pct_Y','HOXB_pct_E','HOXB_pct_M','LMM_p_HOXB_MvE','HOXB2_Y','HOXB2_E','HOXB2_M','LMM_p_HOXB2_MvAllH']].to_string(index=False))

# =============================================================================
# 3. ERYTHROID / MEGAKARYOCYTIC TRAJECTORY IN MDS vs ELDERLY (HOXB2/HOXA vs GATA1/KLF1!)
# =============================================================================
print('\n=== 3. ERYTHROID BRANCH CHECK: HOX+ vs HOX- CELLS INSIDE MDS MEP/ERYTHROID ===')
ery_mds = sc[(sc['Condition'] == 'MDS') & (sc['Lineage'].isin(['MEP', 'Erythroid_early', 'Erythroid_late']))].copy()
for g_check in ['GATA1', 'KLF1', 'HBB', 'CD34', 'HLF', 'MCL1', 'BCL2']:
    v_pos = ery_mds[ery_mds['HOXA_pos'] == 1][g_check]
    v_neg = ery_mds[ery_mds['HOXA_pos'] == 0][g_check]
    _, p = stats.mannwhitneyu(v_pos, v_neg)
    print(f'  MDS MEP/Ery {g_check:6s}: HOXA+={v_pos.mean():.3f} vs HOXA-={v_neg.mean():.3f} (p={p:.3g})')
for g_check in ['GATA1', 'KLF1', 'HBB', 'CD34', 'MCL1', 'BCL2']:
    v_pos = ery_mds[ery_mds['HOXB_pos'] == 1][g_check]
    v_neg = ery_mds[ery_mds['HOXB_pos'] == 0][g_check]
    _, p = stats.mannwhitneyu(v_pos, v_neg)
    print(f'  MDS MEP/Ery {g_check:6s}: HOXB+={v_pos.mean():.3f} vs HOXB-={v_neg.mean():.3f} (p={p:.3g})')
