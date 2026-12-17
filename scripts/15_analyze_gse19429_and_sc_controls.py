import gzip, io, json, os, warnings
import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings('ignore')
ROOT = r'C:\Users\Shura\.gemini\antigravity\scratch\aml_hox_exploration'
RES = os.path.join(ROOT, 'results')
maps = json.load(open(os.path.join(ROOT, 'data', 'gene_id_maps.json')))
gpl570 = maps['gpl570_to_sym']

HOXA_CORE = ['HOXA3','HOXA4','HOXA5','HOXA6','HOXA7','HOXA9','HOXA10']
HOXB_CORE = ['HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','HOXB7','HOXB8','HOXB9']

# ==============================================================================
# 1. Parse & Analyze GSE19429 (Healthy n=17 -> RARS -> RA -> RAEB1 -> RAEB2)
# ==============================================================================
print('=== 1. GSE19429 (200 CD34+ HSPCs: Healthy vs RA/RARS vs RAEB1/RAEB2 + Karyotype) ===', flush=True)
p19 = os.path.join(ROOT, 'data', 'geo', 'GSE19429', 'GSE19429_series_matrix.txt.gz')
meta = {}
in_tbl = False
char_idx = 0
keep = set(gpl570.keys())
hdr = None
rows = []
with gzip.open(p19, 'rt', encoding='utf-8', errors='replace') as f:
    for line in f:
        line = line.rstrip('\n')
        if line.startswith('!Sample_geo_accession'):
            meta['gsm'] = [x.strip('"') for x in line.split('\t')[1:]]
        elif line.startswith('!Sample_title'):
            meta['title'] = [x.strip('"') for x in line.split('\t')[1:]]
        elif line.startswith('!Sample_characteristics_ch1'):
            vals = [x.strip('"') for x in line.split('\t')[1:]]
            ne = [v for v in vals if ':' in v]
            key = ne[0].split(':')[0].strip() if ne else f'char_{char_idx}'
            if key in meta: key = f'{key}_{char_idx}'
            char_idx += 1
            meta[key] = [v.split(':', 1)[1].strip() if ':' in v else v for v in vals]
        elif line.startswith('!series_matrix_table_begin'):
            in_tbl = True; continue
        elif line.startswith('!series_matrix_table_end'):
            break
        elif in_tbl:
            if hdr is None: hdr = [x.strip('"') for x in line.split('\t')]
            else:
                tab = line.find('\t')
                if line[:tab].strip('"') in keep:
                    rows.append(line)

m19 = pd.DataFrame(meta)
raw19 = pd.read_csv(io.StringIO('\t'.join(hdr) + '\n' + '\n'.join(rows)), sep='\t')
id_c = raw19.columns[0]
raw19[id_c] = raw19[id_c].astype(str).str.strip('"')
raw19['sym'] = raw19[id_c].map(gpl570)
sc = [c for c in raw19.columns if c not in (id_c, 'sym')]
raw19[sc] = raw19[sc].apply(pd.to_numeric, errors='coerce')
raw19['mean_e'] = raw19[sc].mean(axis=1)
best = raw19.sort_values('mean_e', ascending=False).drop_duplicates('sym').set_index('sym')[sc].T
best.index.name = 'gsm'
if best.max().max() > 30:
    best = np.log2(np.clip(best, 1.0, None))
df19 = m19.merge(best.reset_index(), on='gsm', how='inner')

ha = [g for g in HOXA_CORE if g in df19.columns]
hb = [g for g in HOXB_CORE if g in df19.columns]
df19['HOXA_mean'] = df19[ha].mean(axis=1)
df19['HOXB_mean'] = df19[hb].mean(axis=1)
df19['HOXA_score'] = df19[ha].apply(lambda x: (x - x.mean()) / (x.std() + 1e-8)).mean(axis=1)
df19['HOXB_score'] = df19[hb].apply(lambda x: (x - x.mean()) / (x.std() + 1e-8)).mean(axis=1)
df19['HOX_AB_diff'] = df19['HOXA_score'] - df19['HOXB_score']

# Harmonize MDS progression stage
def map_stage(r):
    if 'healthy' in str(r.get('disease status','')).lower(): return '0_Healthy'
    st = str(r.get('disease subtype','')).lower()
    if 'rars' in st: return '1_MDS_RARS'
    if 'raeb2' in st: return '4_MDS_RAEB2'
    if 'raeb1' in st: return '3_MDS_RAEB1'
    if '(ra)' in st or 'refractory anemia' in st: return '2_MDS_RA'
    return 'Other'

df19['Stage'] = df19.apply(map_stage, axis=1)
df19['RiskTier'] = df19['Stage'].map({
    '0_Healthy': '0_Healthy',
    '1_MDS_RARS': '1_LowRisk_MDS(RA/RARS)',
    '2_MDS_RA': '1_LowRisk_MDS(RA/RARS)',
    '3_MDS_RAEB1': '2_HighRisk_MDS(RAEB1/2)',
    '4_MDS_RAEB2': '2_HighRisk_MDS(RAEB1/2)',
})
df19.to_csv(os.path.join(RES, 'gse19429_mds_progression.csv'), index=False)

show = ['HOXA_mean','HOXB_mean','HOX_AB_diff','HOXA3','HOXA5','HOXA7','HOXA9','HOXA10','HOXB2','HOXB3','HOXB4','HOXB6','MEIS1','PBX3','HLF','BCL2','MCL1']
print('\n--- 1A. GSE19429 Stepwise MDS Progression (Healthy -> RARS -> RA -> RAEB1 -> RAEB2) ---')
tbl_st = df19.groupby('Stage')[show].median().round(2)
tbl_st.insert(0, 'N', df19.groupby('Stage').size())
print(tbl_st.to_string())

# Exact tests: High-Risk MDS (RAEB1/2) vs Low-Risk MDS (RA/RARS) vs Healthy
print('\n--- 1B. Statistical Tests: Healthy (n=17) vs LowRisk MDS (n=103) vs HighRisk MDS (n=80) ---')
g0 = df19[df19['RiskTier']=='0_Healthy']
g1 = df19[df19['RiskTier']=='1_LowRisk_MDS(RA/RARS)']
g2 = df19[df19['RiskTier']=='2_HighRisk_MDS(RAEB1/2)']
for g in show:
    _, p_kw = stats.kruskal(g0[g].dropna(), g1[g].dropna(), g2[g].dropna())
    _, p_hl = stats.mannwhitneyu(g2[g].dropna(), g1[g].dropna())
    _, p_h0 = stats.mannwhitneyu(g2[g].dropna(), g0[g].dropna())
    print(f'  {g:12s}: H={g0[g].median():5.2f} | LR={g1[g].median():5.2f} | HR={g2[g].median():5.2f} | KW p={p_kw:.2e} | HR vs LR p={p_hl:.2e} | HR vs H p={p_h0:.2e}')

# Cytogenetics: Normal vs del(5q) vs -7/del(7q) vs +8
print('\n--- 1C. GSE19429 Cytogenetics (chr7p15 HOXA locus in -7/del7q vs del5q vs +8 vs Normal) ---')
if 'genome/variation' in df19.columns:
    def map_cyto(v):
        s = str(v).lower()
        if s == '' or s == 'nan': return 'Healthy'
        if 'monosomy7' in s or 'del7q' in s or 'del(7q)' in s: return 'Chr7_abn(-7/del7q)'
        if s == 'del5q': return 'Isolated_del5q'
        if 'del5q' in s: return 'del5q_plus_other'
        if 'trisomy8' in s: return 'Trisomy8'
        if s == 'normal': return 'Normal_Karyo'
        return 'Other_Karyo'
    df19['CytoGroup'] = df19['genome/variation'].apply(map_cyto)
    c_tbl = df19.groupby('CytoGroup')[['HOXA_mean','HOXB_mean','HOX_AB_diff','HOXA9','HOXA10','HOXB2','HOXB3','HOXB4','MEIS1']].median().round(2)
    c_tbl.insert(0, 'N', df19.groupby('CytoGroup').size())
    print(c_tbl.to_string())

# ==============================================================================
# 2. GSE116256 Cell-Intrinsic vs Microenvironmental Control
# ==============================================================================
print('\n=== 2. GSE116256 Cell-Intrinsic Control (Healthy BM vs AML Residual Normal vs AML Malignant) ===')
df_sc = pd.read_csv(os.path.join(ROOT, 'data', 'scrna', 'gse116256_hox_sc.csv.gz'))
df_sc['HOXA_mean'] = df_sc[HOXA_CORE].mean(axis=1)
df_sc['HOXB_mean'] = df_sc[HOXB_CORE].mean(axis=1)
df_sc['HOXA_any'] = (df_sc[HOXA_CORE].max(axis=1) > 0).astype(float)
df_sc['HOXB_any'] = (df_sc[HOXB_CORE].max(axis=1) > 0).astype(float)
df_sc['Origin'] = np.where(df_sc['Condition']=='Healthy_BM', 'Healthy_BM',
                  np.where(df_sc['PredictionRefined']=='malignant', 'AML_Malignant',
                  np.where(df_sc['PredictionRefined']=='normal', 'AML_ResidualNormal', 'Unclear')))
df_sc['BaseH'] = df_sc['CellType'].astype(str).str.replace('-like', '', regex=False)

ctrl_rows = []
for st in ['HSC','Prog','GMP','ProMono','Mono','cDC']:
    h  = df_sc[(df_sc['Origin']=='Healthy_BM') & (df_sc['BaseH']==st)]
    rn = df_sc[(df_sc['Origin']=='AML_ResidualNormal') & (df_sc['BaseH']==st)]
    m  = df_sc[(df_sc['Origin']=='AML_Malignant') & (df_sc['BaseH']==st)]
    p_mr_a = stats.mannwhitneyu(m['HOXA_mean'], rn['HOXA_mean']).pvalue if len(rn)>=10 else np.nan
    p_mr_b = stats.mannwhitneyu(m['HOXB_mean'], rn['HOXB_mean']).pvalue if len(rn)>=10 else np.nan
    ctrl_rows.append({
        'State': st, 'N_H': len(h), 'N_RN': len(rn), 'N_Mal': len(m),
        'HOXA_pct_H': round(h['HOXA_any'].mean()*100, 1),
        'HOXA_pct_RN': round(rn['HOXA_any'].mean()*100, 1) if len(rn)>0 else np.nan,
        'HOXA_pct_Mal': round(m['HOXA_any'].mean()*100, 1),
        'HOXB_pct_H': round(h['HOXB_any'].mean()*100, 1),
        'HOXB_pct_RN': round(rn['HOXB_any'].mean()*100, 1) if len(rn)>0 else np.nan,
        'HOXB_pct_Mal': round(m['HOXB_any'].mean()*100, 1),
        'p_Mal_vs_RN_HOXA': f'{p_mr_a:.2e}' if not np.isnan(p_mr_a) else 'NA',
        'p_Mal_vs_RN_HOXB': f'{p_mr_b:.2e}' if not np.isnan(p_mr_b) else 'NA',
    })
df_ctrl = pd.DataFrame(ctrl_rows)
print(df_ctrl.to_string(index=False))
df_ctrl.to_csv(os.path.join(RES, 'gse116256_intrinsic_control.csv'), index=False)
