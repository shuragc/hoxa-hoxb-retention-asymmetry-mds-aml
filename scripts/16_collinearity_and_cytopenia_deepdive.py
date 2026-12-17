import os, warnings
import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings('ignore')
ROOT = r'C:\Users\Shura\.gemini\antigravity\scratch\aml_hox_exploration'
RES = os.path.join(ROOT, 'results')

HOXA_CORE = ['HOXA3','HOXA4','HOXA5','HOXA6','HOXA7','HOXA9','HOXA10']
HOXB_CORE = ['HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','HOXB7','HOXB8','HOXB9']

# ==============================================================================
# 1. Cross-Disease HOXA-HOXB Coupling / Collinearity Analysis
#    (Normal CD34+ -> Low-Risk MDS -> High-Risk MDS -> De Novo AML -> AML-MRC -> TP53 -> KMT2A)
# ==============================================================================
print('=== 1. HOXA-HOXB Intra- & Inter-Cluster Coupling Across Disease Progression ===')

def cluster_coupling(df, label):
    ha = [g for g in HOXA_CORE if g in df.columns and df[g].std() > 1e-6]
    hb = [g for g in HOXB_CORE if g in df.columns and df[g].std() > 1e-6]
    if len(df) < 8 or len(ha) < 4 or len(hb) < 4:
        return None
    ca = df[ha].corr(method='spearman').values
    cb = df[hb].corr(method='spearman').values
    cab = df[ha + hb].corr(method='spearman').iloc[:len(ha), len(ha):].values
    return {
        'Cohort_Group': label, 'N': len(df),
        'Intra_HOXA_rho': round(float(np.nanmean(ca[np.triu_indices(len(ha), 1)])), 3),
        'Intra_HOXB_rho': round(float(np.nanmean(cb[np.triu_indices(len(hb), 1)])), 3),
        'Inter_HOXA_HOXB_rho': round(float(np.nanmean(cab)), 3),
        'HOXA9_vs_HOXB4_rho': round(float(df['HOXA9'].corr(df['HOXB4'], method='spearman')), 3) if ('HOXA9' in df.columns and 'HOXB4' in df.columns) else np.nan,
        'HOXA9_vs_MEIS1_rho': round(float(df['HOXA9'].corr(df['MEIS1'], method='spearman')), 3) if ('HOXA9' in df.columns and 'MEIS1' in df.columns) else np.nan,
    }

df19 = pd.read_csv(os.path.join(RES, 'gse19429_mds_progression.csv'))
df58 = pd.read_csv(os.path.join(RES, 'gse58831_mds_cd34_processed.csv'))
df114 = pd.read_csv(os.path.join(RES, 'gse114922_mds_cd34_processed.csv'))
df_b = pd.read_csv(os.path.join(RES, 'beataml2_processed_unique.csv'))
df_t = pd.read_csv(os.path.join(RES, 'tcga_laml_processed.csv'))
df42 = pd.read_csv(os.path.join(RES, 'gse42519_normal_hierarchy.csv'))

coup_rows = []
for lbl, sub in [
    ('GSE42519: Normal Myeloid Hierarchy', df42),
    ('GSE19429: Healthy CD34+', df19[df19['Stage']=='0_Healthy']),
    ('GSE19429: Low-Risk MDS (RA/RARS)', df19[df19['RiskTier']=='1_LowRisk_MDS(RA/RARS)']),
    ('GSE19429: High-Risk MDS (RAEB1/2)', df19[df19['RiskTier']=='2_HighRisk_MDS(RAEB1/2)']),
    ('GSE58831: Healthy CD34+', df58[df58['Disease']=='Healthy_CD34']),
    ('GSE58831: MDS CD34+', df58[df58['Disease']=='MDS_CD34']),
    ('GSE114922: MDS CD34+ (RNA-seq)', df114[df114['disease status']=='Myelodysplastic Syndrome']),
    ('BeatAML2: All AML', df_b),
    ('BeatAML2: De Novo AML', df_b[df_b['isDenovo'].astype(str)=='TRUE']),
    ('BeatAML2: NPM1-mut AML', df_b[df_b['MUT_NPM1']==1]),
    ('BeatAML2: AML-MRC / Prior-MDS', df_b[(df_b['priorMDS']=='y') | df_b['specificDxAtAcquisition'].astype(str).str.contains('myelodysplasia', case=False)]),
    ('BeatAML2: TP53-mut AML', df_b[df_b['MUT_TP53']==1]),
    ('BeatAML2: KMT2A-rearranged AML', df_b[df_b['consensusAMLFusions'].astype(str).str.contains('KMT2A', case=False)]),
    ('TCGA-LAML: All AML', df_t),
]:
    r = cluster_coupling(sub, lbl)
    if r: coup_rows.append(r)

df_coup = pd.DataFrame(coup_rows)
print(df_coup.to_string(index=False))
df_coup.to_csv(os.path.join(RES, 'cross_cohort_hox_coupling.csv'), index=False)

# ==============================================================================
# 2. Gene-by-Gene HOXA/B Correlations with Erythroid/Myeloid Suppression & Cytopenias
# ==============================================================================
print('\n=== 2. MDS CD34+ (GSE19429, n=183 MDS): HOXA/B vs Erythroid (GATA1/KLF1/HBB), Stem (HLF/MECOM), Myeloid (MPO/CD14) ===')
mds19 = df19[df19['Stage'] != '0_Healthy'].copy()
lin_genes = [g for g in ['GATA1','KLF1','HBB','HLF','MECOM','CD34','MPO','CD14','S100A9','BCL2','MCL1','UCK1','UCK2','CDA','SAMHD1'] if g in mds19.columns]
lin_rows = []
for g in lin_genes:
    ra, pa = stats.spearmanr(mds19['HOXA_score'], mds19[g], nan_policy='omit')
    rb, pb = stats.spearmanr(mds19['HOXB_score'], mds19[g], nan_policy='omit')
    rd, pd_ = stats.spearmanr(mds19['HOX_AB_diff'], mds19[g], nan_policy='omit')
    lin_rows.append({'Gene': g, 'MDS_rho_HOXA': round(ra,3), 'p_HOXA': f'{pa:.1e}', 'MDS_rho_HOXB': round(rb,3), 'p_HOXB': f'{pb:.1e}', 'MDS_rho_AminusB': round(rd,3)})
df_lin = pd.DataFrame(lin_rows)
print(df_lin.to_string(index=False))
df_lin.to_csv(os.path.join(RES, 'gse19429_mds_hox_lineage_corrs.csv'), index=False)

print('\n=== 3. BeatAML 2.0 (InitDx n=448): Every Individual HOXA/HOXB Gene vs Blood Counts ===')
df_bi = pd.read_csv(os.path.join(RES, 'beataml2_processed_initdx.csv'))
blood_params = [('hemoglobin_num','Hb'), ('plateletCount_num','Plt'), ('ANC_num','ANC'), ('wbcCount_num','WBC'), ('%.Blasts.in.BM_num','BM_Blasts')]
gene_blood_rows = []
for g in ['HOXA1','HOXA2','HOXA3','HOXA4','HOXA5','HOXA6','HOXA7','HOXA9','HOXA10','HOXA11','HOXA13','HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','HOXB7','HOXB8','HOXB9','MEIS1','PBX3']:
    if g not in df_bi.columns: continue
    row = {'Gene': g}
    for bc, short in blood_params:
        v = df_bi[[g, bc]].dropna()
        rho, p = stats.spearmanr(v[g], v[bc])
        row[short + '_rho'] = round(rho, 3)
        row[short + '_p'] = p
    gene_blood_rows.append(row)
df_gb = pd.DataFrame(gene_blood_rows)
print(df_gb[['Gene','Hb_rho','Plt_rho','ANC_rho','WBC_rho','BM_Blasts_rho']].to_string(index=False))
df_gb.to_csv(os.path.join(RES, 'beataml2_gene_level_blood_corrs.csv'), index=False)

# Print significant Hb/Plt/ANC individual HOX gene hits
print('\n  Significant individual HOX genes for Hb / Plt / ANC (p < 0.05):')
for short in ['Hb', 'Plt', 'ANC']:
    hits = df_gb[df_gb[short + '_p'] < 0.05].sort_values(short + '_p')
    for _, r in hits.iterrows():
        print(f"    {short:4s} ~ {r['Gene']:7s}: rho={r[short+'_rho']:+.3f} (p={r[short+'_p']:.3e})")

# ==============================================================================
# 4. GSE19429 Cytogenetics Exact Tests (del5q vs Normal vs -7/del7q vs Healthy)
# ==============================================================================
print('\n=== 4. GSE19429 Cytogenetic Comparison ===')
def map_cyto(v):
    s = str(v).lower()
    if s == '' or s == 'nan': return 'Healthy'
    if 'monosomy7' in s or 'del7q' in s or 'del(7q)' in s: return 'Chr7_abn'
    if s == 'del5q': return 'Isolated_del5q'
    if 'del5q' in s: return 'del5q_complex'
    if 'trisomy8' in s: return 'Trisomy8'
    if s == 'normal': return 'Normal_Karyo'
    return 'Other'
df19['Cyto'] = df19['genome/variation'].apply(map_cyto)
d5 = df19[df19['Cyto']=='Isolated_del5q']
nk = df19[df19['Cyto']=='Normal_Karyo']
c7 = df19[df19['Cyto']=='Chr7_abn']
hl = df19[df19['Cyto']=='Healthy']
for g in ['HOXA_mean','HOXB_mean','HOXA9','HOXA10','HOXB2','HOXB3','MEIS1','GATA1','HBB','HLF']:
    if g not in df19.columns: continue
    _, p_5n = stats.mannwhitneyu(d5[g].dropna(), nk[g].dropna())
    _, p_5h = stats.mannwhitneyu(d5[g].dropna(), hl[g].dropna())
    _, p_7n = stats.mannwhitneyu(c7[g].dropna(), nk[g].dropna())
    print(f'  {g:10s}: H={hl[g].median():5.2f} | NK={nk[g].median():5.2f} | del5q={d5[g].median():5.2f} (vs NK p={p_5n:.3f}, vs H p={p_5h:.3e}) | chr7={c7[g].median():5.2f} (vs NK p={p_7n:.3f})')
