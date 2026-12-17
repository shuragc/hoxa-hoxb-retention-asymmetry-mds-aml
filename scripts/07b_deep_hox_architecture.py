import os, warnings
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.duration.hazard_regression import PHReg
from statsmodels.duration.survfunc import survdiff

warnings.filterwarnings('ignore')
ROOT = r'C:\Users\Shura\.gemini\antigravity\scratch\aml_hox_exploration'
RES = os.path.join(ROOT, 'results')

df_b = pd.read_csv(os.path.join(RES, 'beataml2_processed_unique.csv'))
df_bi = pd.read_csv(os.path.join(RES, 'beataml2_processed_initdx.csv'))
df_t = pd.read_csv(os.path.join(RES, 'tcga_laml_processed.csv'))

HOXA = ['HOXA1','HOXA2','HOXA3','HOXA4','HOXA5','HOXA6','HOXA7','HOXA9','HOXA10','HOXA11','HOXA13']
HOXB = ['HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','HOXB7','HOXB8','HOXB9']

print('=== 1. Individual HOXA/HOXB Gene Survival (BeatAML 2.0 InitDx n=444 & TCGA-LAML n=149) ===')
rows = []
sb = df_bi.dropna(subset=['OS_months','OS_event']); sb = sb[sb['OS_months']>0]
st = df_t.dropna(subset=['OS_months','OS_event']); st = st[st['OS_months']>0]
for g in HOXA + HOXB + ['MEIS1','PBX3']:
    rb_hr = rb_p = rt_hr = rt_p = np.nan
    if g in sb.columns and sb[g].std() > 0:
        x = (sb[g] - sb[g].mean()) / sb[g].std()
        r = PHReg(sb['OS_months'].values, x.values.reshape(-1,1), status=sb['OS_event'].values).fit()
        rb_hr, rb_p = np.exp(r.params[0]), r.pvalues[0]
    if g in st.columns and st[g].std() > 0:
        v = np.log2(np.clip(st[g].astype(float), 0, None) + 1.0)
        x = (v - v.mean()) / (v.std() + 1e-8)
        r = PHReg(st['OS_months'].values, x.values.reshape(-1,1), status=st['OS_event'].values).fit()
        rt_hr, rt_p = np.exp(r.params[0]), r.pvalues[0]
    rows.append({'Gene': g, 'BeatAML_HR': round(rb_hr,3), 'BeatAML_p': rb_p, 'TCGA_HR': round(rt_hr,3), 'TCGA_p': rt_p})
df_g_surv = pd.DataFrame(rows)
print(df_g_surv.to_string(index=False))
df_g_surv.to_csv(os.path.join(RES, 'hox_gene_level_survival.csv'), index=False)

print('\n=== 2. Stratified Survival in BeatAML 2.0 (NPM1-WT, ELN-Intermediate, PriorMDS/Secondary AML) ===')
for name, mask in [
    ('NPM1-WT InitDx', (sb['MUT_NPM1'].fillna(0) == 0)),
    ('NPM1-MUT InitDx', (sb['MUT_NPM1'].fillna(0) == 1)),
    ('ELN2017 Adverse', (sb['ELN2017'] == 'Adverse')),
    ('ELN2017 Intermediate', (sb['ELN2017'] == 'Intermediate')),
    ('ELN2017 Favorable', (sb['ELN2017'] == 'Favorable')),
    ('Secondary/PriorMDS AML', (sb['priorMDS'] == 'y') | (sb['isTransformed'].astype(str) == 'TRUE')),
    ('De novo AML', (sb['isDenovo'].astype(str) == 'TRUE')),
]:
    sub = sb[mask]
    if len(sub) < 25: continue
    out_s = f'  {name:24s} (n={len(sub):3d}, ev={int(sub["OS_event"].sum()):3d}):'
    for feat in ['HOXA_score', 'HOXB_score', 'HOX_AB_diff', 'HOXA9_log']:
        x = (sub[feat] - sub[feat].mean()) / (sub[feat].std() + 1e-8)
        r = PHReg(sub['OS_months'].values, x.values.reshape(-1,1), status=sub['OS_event'].values).fit()
        out_s += f' {feat}={np.exp(r.params[0]):.2f}(p={r.pvalues[0]:.3f})'
    print(out_s)

print('\n=== 3. HOXA-HOXB+ (HOXB-skewed) & HOXA+HOXB- (HOXA-skewed) Composition ===')
for q in ['HOXA+HOXB+', 'HOXA+HOXB-', 'HOXA-HOXB+', 'HOXA-HOXB-']:
    sub = df_b[df_b['HOX_subtype'] == q]
    top_dx = sub['specificDxAtAcquisition'].value_counts().head(4).to_dict()
    top_fus = sub['consensusAMLFusions'].dropna().value_counts().head(4).to_dict()
    p_mds = (sub['priorMDS'] == 'y').mean() * 100
    p_mrc = sub['specificDxAtAcquisition'].astype(str).str.contains('myelodysplasia', case=False).mean() * 100
    print(f'  {q} (n={len(sub)}): priorMDS={p_mds:.1f}%, AML-MRC={p_mrc:.1f}%')
    print(f'    Top Dx: {top_dx}')
    print(f'    Top Fusions: {top_fus}')

print('\n=== 4. Cytopenias in Prior-MDS / AML-MRC vs De Novo AML (BeatAML 2.0) ===')
mrc_mask = (df_bi['priorMDS'] == 'y') | (df_bi['specificDxAtAcquisition'].astype(str).str.contains('myelodysplasia', case=False))
for grp, m in [('AML-MRC / PriorMDS', mrc_mask), ('DeNovo non-MRC', ~mrc_mask)]:
    sub = df_bi[m]
    print(f'\n  [{grp}] n={len(sub)}:')
    for bc in ['hemoglobin_num', 'plateletCount_num', 'ANC_num', 'wbcCount_num', '%.Blasts.in.BM_num']:
        for feat in ['HOXA_score', 'HOXB_score', 'HOX_AB_diff', 'HOXA9_log', 'HOXB6_log']:
            v = sub[[feat, bc]].dropna()
            if len(v) < 20: continue
            rho, p = stats.spearmanr(v[feat], v[bc])
            if p < 0.05:
                print(f'    {feat:12s} vs {bc:18s}: rho={rho:+.3f}, p={p:.3e} (n={len(v)})')

print('\n=== 5. TCGA-LAML Blood/Blast/Platelet & FAB Correlations ===')
for col in ['PLATELET_COUNT_PRERESECTION', 'BLAST_COUNT']:
    if col in df_t.columns:
        df_t[col + '_num'] = pd.to_numeric(df_t[col], errors='coerce')
        for feat in ['HOXA_score', 'HOXB_score', 'HOX_AB_diff', 'HOXA9_log']:
            v = df_t[[feat, col + '_num']].dropna()
            if len(v) >= 20:
                rho, p = stats.spearmanr(v[feat], v[col + '_num'])
                print(f'  TCGA {feat:12s} vs {col:28s}: rho={rho:+.3f}, p={p:.3e} (n={len(v)})')
if 'FAB' in df_t.columns:
    print('\n  TCGA FAB subtypes median HOXA/HOXB:')
    print(df_t.groupby('FAB')[['HOXA_score','HOXB_score','HOX_AB_diff']].agg(['count','median']).round(3))

print('\n=== 6. Intra-cluster & Inter-cluster Correlation Disruption (Collinearity Check) ===')
# Compare HOXA-HOXB coupling in NPM1+ vs KMT2A/TP53 vs AML-MRC
hoxa_c = ['HOXA3','HOXA4','HOXA5','HOXA6','HOXA7','HOXA9','HOXA10']
hoxb_c = ['HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','HOXB7','HOXB8','HOXB9']
for grp, sub in [
    ('All BeatAML', df_b),
    ('NPM1-mut', df_b[df_b['MUT_NPM1']==1]),
    ('AML-MRC / PriorMDS', df_b[(df_b['priorMDS']=='y') | df_b['specificDxAtAcquisition'].astype(str).str.contains('myelodysplasia', case=False)]),
    ('TP53-mut', df_b[df_b['MUT_TP53']==1]),
    ('KMT2A-rearranged', df_b[df_b['consensusAMLFusions'].astype(str).str.contains('KMT2A', case=False)]),
    ('CBF (inv16/t8;21)', df_b[df_b['consensusAMLFusions'].astype(str).str.contains('CBFB|RUNX1T1', case=False)]),
]:
    if len(sub) < 10: continue
    ca = sub[hoxa_c].corr(method='spearman').values
    cb = sub[hoxb_c].corr(method='spearman').values
    cab = sub[hoxa_c + hoxb_c].corr(method='spearman').iloc[:len(hoxa_c), len(hoxa_c):].values
    intra_a = np.nanmean(ca[np.triu_indices(len(hoxa_c), 1)])
    intra_b = np.nanmean(cb[np.triu_indices(len(hoxb_c), 1)])
    inter_ab = np.nanmean(cab)
    print(f'  {grp:22s} (n={len(sub):3d}): intra-HOXA rho={intra_a:.3f}, intra-HOXB rho={intra_b:.3f}, inter-HOXA/B rho={inter_ab:.3f}')
