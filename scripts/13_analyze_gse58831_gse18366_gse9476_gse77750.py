import gzip, io, json, os, re, warnings
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score
from statsmodels.duration.hazard_regression import PHReg
from statsmodels.duration.survfunc import survdiff

warnings.filterwarnings('ignore')
ROOT = r'C:\Users\Shura\.gemini\antigravity\scratch\aml_hox_exploration'
RES = os.path.join(ROOT, 'results')
maps = json.load(open(os.path.join(ROOT, 'data', 'gene_id_maps.json')))
gpl570 = maps['gpl570_to_sym']

HOXA_CORE = ['HOXA3','HOXA4','HOXA5','HOXA6','HOXA7','HOXA9','HOXA10']
HOXB_CORE = ['HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','HOXB7','HOXB8','HOXB9']

def parse_matrix_fast(gz_path, probe_map=None):
    meta = {}
    in_tbl = False
    char_idx = 0
    keep_probes = set(probe_map.keys()) if probe_map else None
    header = None
    kept_rows = []
    with gzip.open(gz_path, 'rt', encoding='utf-8', errors='replace') as f:
        for line in f:
            line = line.rstrip('\n')
            if line.startswith('!Sample_geo_accession'):
                meta['gsm'] = [x.strip('"') for x in line.split('\t')[1:]]
            elif line.startswith('!Sample_title'):
                meta['title'] = [x.strip('"') for x in line.split('\t')[1:]]
            elif line.startswith('!Sample_source_name_ch1'):
                meta['source'] = [x.strip('"') for x in line.split('\t')[1:]]
            elif line.startswith('!Sample_characteristics_ch1'):
                vals = [x.strip('"') for x in line.split('\t')[1:]]
                ne = [v for v in vals if ':' in v]
                key = ne[0].split(':')[0].strip() if ne else f'char_{char_idx}'
                if key in meta: key = f'{key}_{char_idx}'
                char_idx += 1
                meta[key] = [v.split(':', 1)[1].strip() if ':' in v else v for v in vals]
            elif line.startswith('!series_matrix_table_begin'):
                in_tbl = True
                continue
            elif line.startswith('!series_matrix_table_end'):
                break
            elif in_tbl:
                if header is None:
                    header = [x.strip('"') for x in line.split('\t')]
                else:
                    tab = line.find('\t')
                    pid = line[:tab].strip('"')
                    if keep_probes is None or pid in keep_probes:
                        kept_rows.append(line)
    m = pd.DataFrame(meta)
    if not kept_rows:
        return m, pd.DataFrame()
    df = pd.read_csv(io.StringIO('\t'.join(header) + '\n' + '\n'.join(kept_rows)), sep='\t')
    id_c = df.columns[0]
    df[id_c] = df[id_c].astype(str).str.strip('"')
    if probe_map:
        df['sym'] = df[id_c].map(probe_map)
        sc = [c for c in df.columns if c not in (id_c, 'sym')]
        df[sc] = df[sc].apply(pd.to_numeric, errors='coerce')
        df['mean_e'] = df[sc].mean(axis=1)
        best = df.sort_values('mean_e', ascending=False).drop_duplicates('sym').set_index('sym')[sc].T
        best.index.name = 'gsm'
        if best.max().max() > 30:
            best = np.log2(np.clip(best, 1.0, None))
        return m.merge(best.reset_index(), on='gsm', how='inner'), best
    return m, df

# ==============================================================================
# 1. GSE58831 (159 MDS CD34+ + 17 Healthy CD34+, GPL570 — WHO, Blasts, Cytopenias?)
# ==============================================================================
print('=== 1. GSE58831 (159 MDS CD34+ + 17 Healthy CD34+, GPL570) ===', flush=True)
df58, _ = parse_matrix_fast(os.path.join(ROOT, 'data', 'geo', 'GSE58831', 'GSE58831_series_matrix.txt.gz'), gpl570)
print('GSE58831 shape:', df58.shape)
meta_cols58 = [c for c in df58.columns if c not in set(gpl570.values())]
print('Meta cols:', meta_cols58)
for c in meta_cols58:
    if c not in ('gsm','title'):
        print(f'  {c}:', df58[c].value_counts().head(8).to_dict())

ha58 = [g for g in HOXA_CORE if g in df58.columns]
hb58 = [g for g in HOXB_CORE if g in df58.columns]
df58['HOXA_mean'] = df58[ha58].mean(axis=1)
df58['HOXB_mean'] = df58[hb58].mean(axis=1)
df58['HOXA_score'] = df58[ha58].apply(lambda x: (x - x.mean()) / (x.std() + 1e-8)).mean(axis=1)
df58['HOXB_score'] = df58[hb58].apply(lambda x: (x - x.mean()) / (x.std() + 1e-8)).mean(axis=1)
df58['HOX_AB_diff'] = df58['HOXA_score'] - df58['HOXB_score']

# Classify Healthy vs MDS & MDS WHO subtypes
grp_col = [c for c in meta_cols58 if any(k in c.lower() for k in ['disease', 'status', 'subtype', 'fab', 'who', 'diagnosis', 'group'])]
print('Candidate subtype cols:', grp_col)
# Identify Healthy vs MDS
is_healthy = df58.apply(lambda r: any('healthy' in str(r[c]).lower() or 'normal' in str(r[c]).lower() or 'control' in str(r[c]).lower() for c in meta_cols58), axis=1)
df58['Disease'] = np.where(is_healthy, 'Healthy_CD34', 'MDS_CD34')
print('Disease counts:', df58['Disease'].value_counts().to_dict())

h58 = df58[df58['Disease'] == 'Healthy_CD34']
m58 = df58[df58['Disease'] == 'MDS_CD34']
print(f'\n--- 1A. GSE58831 MDS CD34+ (n={len(m58)}) vs Healthy CD34+ (n={len(h58)}) ---')
for g in ['HOXA_mean','HOXB_mean','HOX_AB_diff','HOXA3','HOXA4','HOXA5','HOXA7','HOXA9','HOXA10','HOXB2','HOXB3','HOXB4','HOXB6','MEIS1','PBX3','HLF','MECOM','CD34','BCL2','MCL1','CDA','SAMHD1']:
    if g not in df58.columns: continue
    u, p = stats.mannwhitneyu(m58[g].dropna(), h58[g].dropna())
    print(f'  {g:12s}: Healthy={h58[g].median():5.2f} vs MDS={m58[g].median():5.2f} (diff={m58[g].median()-h58[g].median():+5.2f}, p={p:.3e})')

# Check if WHO subtype (RA, RARS, RCMD, RAEB1, RAEB2) or numeric blood counts/survival are in meta_cols58
for c in meta_cols58:
    if c in ('gsm','title','source','Disease'): continue
    num = pd.to_numeric(m58[c], errors='coerce')
    if num.notna().sum() >= 30:
        ra, pa = stats.spearmanr(m58['HOXA_score'], num, nan_policy='omit')
        rb, pb = stats.spearmanr(m58['HOXB_score'], num, nan_policy='omit')
        r9, p9 = stats.spearmanr(m58['HOXA9'], num, nan_policy='omit')
        print(f'  [MDS Numeric {c}] n={num.notna().sum()}: rho_HOXA={ra:+.3f}(p={pa:.2e}), rho_HOXB={rb:+.3f}(p={pb:.2e}), rho_HOXA9={r9:+.3f}(p={p9:.2e})')

# Check WHO/FAB subtype progression (Healthy -> Low-risk MDS RA/RARS/RCMD -> High-risk MDS RAEB1/RAEB2)
for c in meta_cols58:
    if df58[c].astype(str).str.contains('RAEB', case=False).sum() >= 10:
        print(f'\n--- 1B. GSE58831 by MDS WHO Subtype ({c}) ---')
        print(df58.groupby(c)[['HOXA_mean','HOXB_mean','HOXA5','HOXA7','HOXA9','HOXA10','HOXB3','HOXB4','HOXB6','MEIS1']].agg(['count','median']).round(2).to_string())
        break

df58.to_csv(os.path.join(RES, 'gse58831_mds_cd34_processed.csv'), index=False)

# ==============================================================================
# 2. GSE18366 (Normal vs MDS vs AML CD34+, n=41)
# ==============================================================================
print('\n=== 2. GSE18366 (CD34+ Normal vs MDS vs AML, n=41) ===', flush=True)
m18, df18_raw = parse_matrix_fast(os.path.join(ROOT, 'data', 'geo', 'GSE18366', 'GSE18366_series_matrix.txt.gz'), None)
print('GSE18366 meta:', m18.shape, 'cols:', list(m18.columns))
for c in m18.columns:
    if c not in ('gsm','title'):
        print(f'  {c}:', m18[c].value_counts().head(8).to_dict())
print('  titles[:8]:', m18['title'].head(8).tolist())
print('  probe examples:', df18_raw.iloc[:5, 0].tolist())

# ==============================================================================
# 3. GSE9476 (Normal BM / Normal CD34+ vs AML, GPL96, n=64)
# ==============================================================================
print('\n=== 3. GSE9476 (Normal BM / Normal CD34+ vs AML, GPL96, n=64) ===', flush=True)
df94, _ = parse_matrix_fast(os.path.join(ROOT, 'data', 'geo', 'GSE9476', 'GSE9476_series_matrix.txt.gz'), gpl570)
print('GSE9476 matched (GPL96 probes shared with GPL570):', df94.shape)
meta_cols94 = [c for c in df94.columns if c not in set(gpl570.values())]
for c in meta_cols94:
    if c not in ('gsm','title'):
        print(f'  {c}:', df94[c].value_counts().head(8).to_dict())
ha94 = [g for g in HOXA_CORE if g in df94.columns]
hb94 = [g for g in HOXB_CORE if g in df94.columns]
print('  HOXA found:', ha94, 'HOXB found:', hb94)
if ha94 and hb94:
    df94['HOXA_mean'] = df94[ha94].mean(axis=1)
    df94['HOXB_mean'] = df94[hb94].mean(axis=1)
    src_col = [c for c in meta_cols94 if 'source' in c.lower() or 'cell' in c.lower() or 'tissue' in c.lower() or 'disease' in c.lower()][0]
    print(df94.groupby(src_col)[['HOXA_mean','HOXB_mean'] + [g for g in ['HOXA5','HOXA7','HOXA9','HOXA10','HOXB2','HOXB3','HOXB4','HOXB6','MEIS1'] if g in df94.columns]].agg(['count','median']).round(2).to_string())
    df94.to_csv(os.path.join(RES, 'gse9476_normal_aml_processed.csv'), index=False)

# ==============================================================================
# 4. Exact Stats for GSE77750 (Normal vs MDS vs AML-MRC AND AZA Responder vs PD)
# ==============================================================================
print('\n=== 4. GSE77750 Exact Statistical Tests (Normal->MDS->AML-MRC & AZA PD vs Resp) ===')
df77 = pd.read_csv(os.path.join(RES, 'gse77750_full_processed.csv'))
h77 = df77[df77['Disease']=='Healthy']
m77 = df77[df77['Disease']=='MDS']
a77 = df77[df77['Disease']=='AML_MRC']
print('Normal (n=10) vs MDS (n=19) vs AML-MRC (n=10):')
for g in ['HOXA_mean','HOXB_mean','HOXA5','HOXA7','HOXA9','HOXA10','HOXB2','HOXB3','HOXB4','HOXB6','MEIS1']:
    if g not in df77.columns: continue
    kw, p_kw = stats.kruskal(h77[g].dropna(), m77[g].dropna(), a77[g].dropna())
    _, p_ah = stats.mannwhitneyu(a77[g].dropna(), h77[g].dropna())
    _, p_am = stats.mannwhitneyu(a77[g].dropna(), m77[g].dropna())
    print(f'  {g:10s}: H={h77[g].median():5.2f} -> MDS={m77[g].median():5.2f} -> AML-MRC={a77[g].median():5.2f} | KW p={p_kw:.3e} | AML vs H p={p_ah:.3e} | AML vs MDS p={p_am:.3e}')

pd77 = df77[df77['AZA_Outcome']=='AZA_NonResponder_PD']
rp77 = df77[df77['AZA_Outcome']=='AZA_Responder']
sub77 = pd.concat([pd77, rp77])
y77 = (sub77['AZA_Outcome'] == 'AZA_NonResponder_PD').astype(int)
print(f'\nAZA Progressed/NonResponder (n={len(pd77)}) vs AZA Responder (n={len(rp77)}):')
for g in ['HOXA_mean','HOXB_mean','HOXA_score','HOXB_score','HOX_AB_diff','HOXA5','HOXA9','HOXB2','HOXB3','HOXB4','HOXB6','MEIS1','BCL2','MCL1','CDA']:
    if g not in sub77.columns: continue
    _, p = stats.mannwhitneyu(pd77[g].dropna(), rp77[g].dropna())
    auc = roc_auc_score(y77, sub77[g])
    print(f'  {g:12s}: PD={pd77[g].median():5.2f} vs Resp={rp77[g].median():5.2f} (diff={pd77[g].median()-rp77[g].median():+5.2f}) | AUC(PD)={auc:.3f} | p={p:.3e}')
