import gzip, io, json, os, re, warnings
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score

warnings.filterwarnings('ignore')
ROOT = r'C:\Users\Shura\.gemini\antigravity\scratch\aml_hox_exploration'
RES = os.path.join(ROOT, 'results')
maps = json.load(open(os.path.join(ROOT, 'data', 'gene_id_maps.json')))
ensg2sym = maps['ensg_to_sym']
gpl570_2sym = maps['gpl570_to_sym']

HOXA_CORE = ['HOXA3','HOXA4','HOXA5','HOXA6','HOXA7','HOXA9','HOXA10']
HOXB_CORE = ['HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','HOXB7','HOXB8','HOXB9']
TARGET = sorted(set([
    'HOXA1','HOXA2','HOXA3','HOXA4','HOXA5','HOXA6','HOXA7','HOXA9','HOXA10','HOXA11','HOXA13',
    'HOXB1','HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','HOXB7','HOXB8','HOXB9','HOXB13',
    'MEIS1','PBX3','HLF','MECOM','CD34','MPO','CD14','S100A9','GATA1','BCL2','MCL1','BCL2L1','UCK1','UCK2','DCK','CDA','SAMHD1'
]))

def parse_series_matrix(gz_path, probe_map=None):
    meta = {}
    expr_lines = []
    in_tbl = False
    char_idx = 0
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
                # infer key from non-empty entries
                non_empty = [v for v in vals if ':' in v]
                key = non_empty[0].split(':')[0].strip() if non_empty else f'char_{char_idx}'
                if key in meta: key = f'{key}_{char_idx}'
                char_idx += 1
                meta[key] = [v.split(':', 1)[1].strip() if ':' in v else v for v in vals]
            elif line.startswith('!series_matrix_table_begin'):
                in_tbl = True
                continue
            elif line.startswith('!series_matrix_table_end'):
                break
            elif in_tbl:
                expr_lines.append(line)
    m = pd.DataFrame(meta)
    df = pd.read_csv(io.StringIO('\n'.join(expr_lines)), sep='\t')
    df.columns = [c.strip('"') for c in df.columns]
    id_c = df.columns[0]
    df[id_c] = df[id_c].astype(str).str.strip('"')
    if probe_map is not None:
        df['sym'] = df[id_c].map(probe_map)
        sub = df.dropna(subset=['sym']).copy()
        sc = [c for c in sub.columns if c not in (id_c, 'sym')]
        sub[sc] = sub[sc].apply(pd.to_numeric, errors='coerce')
        sub['mean_e'] = sub[sc].mean(axis=1)
        best = sub.sort_values('mean_e', ascending=False).drop_duplicates('sym').set_index('sym')[sc].T
        best.index.name = 'gsm'
        # log2 if linear scale
        if best.max().max() > 30:
            best = np.log2(np.clip(best, 1.0, None))
        return m.merge(best.reset_index(), on='gsm', how='inner')
    return m, df

# ==============================================================================
# 1. GSE114922 (RNA-seq: Healthy vs MDS across CD34+, Mono, Gran, Ery + Splicing Mut)
# ==============================================================================
print('=== 1. GSE114922 (RNA-seq: Healthy vs MDS CD34+ & Sorted Precursors + Splicing Mut) ===')
p114 = os.path.join(ROOT, 'data', 'geo', 'GSE114922', 'GSE114922_Count_table.txt.gz')
raw114 = pd.read_csv(p114, sep=None, engine='python')
print('Raw shape:', raw114.shape, 'cols[:8]:', list(raw114.columns)[:8])
id114 = raw114.columns[0]
if raw114[id114].astype(str).str.startswith('ENSG').mean() > 0.3:
    raw114['sym'] = raw114[id114].astype(str).str.split('.').str[0].map(ensg2sym)
else:
    raw114['sym'] = raw114[id114].astype(str)
sc114 = [c for c in raw114.columns if c not in (id114, 'sym') and pd.api.types.is_numeric_dtype(raw114[c])]
lib114 = raw114[sc114].sum(axis=0)
sub114 = raw114[raw114['sym'].isin(TARGET)].groupby('sym')[sc114].sum()
cpm114 = np.log2(sub114.div(lib114, axis=1) * 1e6 + 1.0).T
cpm114.index.name = 'sample_key'

# Parse GSE114922 SOFT
txt114 = open(os.path.join(ROOT, 'data', 'geo', 'GSE114922', 'GSE114922_gsm_meta.soft.txt'), encoding='utf-8', errors='replace').read()
m114_rows = []
for b in txt114.split('^SAMPLE = ')[1:]:
    gsm = b.splitlines()[0].strip()
    t = re.findall(r'!Sample_title = (.*)', b)[0].strip()
    desc = re.findall(r'!Sample_description = (.*)', b)
    ch = dict(m.split(':',1) for m in re.findall(r'!Sample_characteristics_ch1 = (.*)', b) if ':' in m)
    ch = {k.strip(): v.strip() for k,v in ch.items()}
    ch['gsm'] = gsm; ch['title'] = t; ch['desc'] = desc[0].strip() if desc else ''
    m114_rows.append(ch)
m114 = pd.DataFrame(m114_rows)
# Match sample_key to desc or title or patient id
if m114['desc'].isin(cpm114.index).sum() > 20:
    m114['sample_key'] = m114['desc']
elif m114['title'].isin(cpm114.index).sum() > 20:
    m114['sample_key'] = m114['title']
else:
    print('  Matching fallback: cpm index[:8]=', list(cpm114.index[:8]), 'desc[:8]=', m114['desc'].head(8).tolist())
    m114['sample_key'] = m114['desc']
df114 = m114.merge(cpm114.reset_index(), on='sample_key', how='inner')
print('GSE114922 matched:', df114.shape)
print(pd.crosstab(df114['cell type'], df114['disease status']))

ha = [g for g in HOXA_CORE if g in df114.columns]
hb = [g for g in HOXB_CORE if g in df114.columns]
df114['HOXA_mean'] = df114[ha].mean(axis=1)
df114['HOXB_mean'] = df114[hb].mean(axis=1)
df114['HOXA_score'] = df114[ha].apply(lambda x: (x - x.mean()) / (x.std() + 1e-8)).mean(axis=1)
df114['HOXB_score'] = df114[hb].apply(lambda x: (x - x.mean()) / (x.std() + 1e-8)).mean(axis=1)
df114['HOX_AB_diff'] = df114['HOXA_score'] - df114['HOXB_score']
df114.to_csv(os.path.join(RES, 'gse114922_mds_cd34_processed.csv'), index=False)

# Compare Healthy vs MDS inside CD34+ HSPCs
cd34 = df114[df114['cell type'].str.contains('CD34', na=False)].copy()
h_cd34 = cd34[cd34['disease status'] == 'Healthy']
m_cd34 = cd34[cd34['disease status'] == 'Myelodysplastic Syndrome']
print(f'\n--- 1A. GSE114922 CD34+ HSPCs: MDS (n={len(m_cd34)}) vs Healthy (n={len(h_cd34)}) ---')
for g in ['HOXA_mean','HOXB_mean','HOX_AB_diff','HOXA3','HOXA5','HOXA7','HOXA9','HOXA10','HOXB2','HOXB3','HOXB4','HOXB6','HOXB8','MEIS1','PBX3','CDA','SAMHD1']:
    if g not in cd34.columns: continue
    u, p = stats.mannwhitneyu(m_cd34[g].dropna(), h_cd34[g].dropna())
    print(f'  {g:12s}: Healthy={h_cd34[g].median():5.2f} vs MDS={m_cd34[g].median():5.2f} (diff={m_cd34[g].median()-h_cd34[g].median():+5.2f}, p={p:.3e})')

# Compare MDS Splicing Mutations (SF3B1, SRSF2, U2AF1) vs WT & Healthy
print('\n--- 1B. GSE114922 CD34+ by Splicing Mutation (Healthy vs MDS-WT vs SF3B1 vs SRSF2 vs U2AF1) ---')
def spl_grp(r):
    if r['disease status'] == 'Healthy': return 'Healthy'
    if r.get('sf3b1 mutational status') == 'MUT': return 'MDS_SF3B1'
    if r.get('srsf2 mutational status') == 'MUT': return 'MDS_SRSF2'
    if r.get('u2af1 mutational status') == 'MUT': return 'MDS_U2AF1'
    return 'MDS_SplicingWT'
cd34['SplGroup'] = cd34.apply(spl_grp, axis=1)
print(cd34.groupby('SplGroup')[['HOXA_mean','HOXB_mean','HOXA9','HOXA10','HOXB4','HOXB6','MEIS1']].agg(['count','median']).round(2).to_string())

# ==============================================================================
# 2. GSE42519 (BloodSpot Normal Human Myeloid Hierarchy, GPL570)
# ==============================================================================
print('\n=== 2. GSE42519 (Normal Human Myeloid Differentiation Hierarchy, GPL570) ===')
p42 = os.path.join(ROOT, 'data', 'geo', 'GSE42519', 'GSE42519_series_matrix.txt.gz')
df42 = parse_series_matrix(p42, gpl570_2sym)
print('GSE42519 merged:', df42.shape, 'cols[:8]:', list(df42.columns)[:8])
ct_col42 = [c for c in df42.columns if 'cell' in c.lower() or 'population' in c.lower() or 'type' in c.lower() or 'source' in c.lower()][0]
print('Populations:', df42[ct_col42].value_counts().to_dict())
ha42 = [g for g in HOXA_CORE if g in df42.columns]
hb42 = [g for g in HOXB_CORE if g in df42.columns]
df42['HOXA_mean'] = df42[ha42].mean(axis=1)
df42['HOXB_mean'] = df42[hb42].mean(axis=1)
df42.to_csv(os.path.join(RES, 'gse42519_normal_hierarchy.csv'), index=False)
show42 = [g for g in ['HOXA_mean','HOXB_mean','HOXA5','HOXA7','HOXA9','HOXA10','HOXB2','HOXB3','HOXB4','HOXB6','MEIS1'] if g in df42.columns]
print(df42.groupby(ct_col42)[show42].median().round(2).to_string())

# ==============================================================================
# 3. GSE77750 (Healthy vs MDS vs AML-MRC AND Azacitidine Response, GPL10558)
# ==============================================================================
p10558 = os.path.join(ROOT, 'data', 'geo', 'GPL10558_annot.json')
if os.path.exists(p10558):
    print('\n=== 3. GSE77750 (Healthy vs MDS vs AML-MRC + Azacitidine Response!) ===')
    p2s77 = json.load(open(p10558))
    p2s77_filt = {k: v for k, v in p2s77.items() if v in set(TARGET)}
    df77 = parse_series_matrix(os.path.join(ROOT, 'data', 'geo', 'GSE77750', 'GSE77750_series_matrix.txt.gz'), p2s77_filt)
    print('GSE77750 titles value_counts:', df77['title'].str.replace(r'\d+', '', regex=True).str.strip().value_counts().to_dict())
    def grp77_dx(r):
        if 'healthy' in str(r.get('gender','')).lower() or 'control' in str(r.get('title','')).lower() or 'healthy' in str(r.get('title','')).lower():
            return 'Healthy'
        dx = str(r.get('diagnosis',''))
        if 'AML' in dx: return 'AML_MRC'
        if 'CMML' in dx: return 'CMML'
        return 'MDS'
    def grp77_resp(r):
        t = str(r.get('title','')).lower()
        if 'control' in t or 'healthy' in t or 'normal' in t: return 'Healthy'
        if 'progressed' in t or 'non' in t or 'fail' in t or 'sd' in t or 'stable' in t:
            if 'progressed' in t: return 'AZA_NonResponder_PD'
            return 'AZA_Stable'
        if 'respon' in t or 'cr' in t or 'pr' in t or 'hi' in t or 'remiss' in t:
            return 'AZA_Responder'
        return t[:20]
    df77['Disease'] = df77.apply(grp77_dx, axis=1)
    df77['AZA_Outcome'] = df77.apply(grp77_resp, axis=1)
    print('Disease x AZA_Outcome:\n', pd.crosstab(df77['Disease'], df77['AZA_Outcome']))
    ha77 = [g for g in HOXA_CORE if g in df77.columns]
    hb77 = [g for g in HOXB_CORE if g in df77.columns]
    df77['HOXA_mean'] = df77[ha77].mean(axis=1)
    df77['HOXB_mean'] = df77[hb77].mean(axis=1)
    df77['HOXA_score'] = df77[ha77].apply(lambda x: (x - x.mean()) / (x.std() + 1e-8)).mean(axis=1)
    df77['HOXB_score'] = df77[hb77].apply(lambda x: (x - x.mean()) / (x.std() + 1e-8)).mean(axis=1)
    df77['HOX_AB_diff'] = df77['HOXA_score'] - df77['HOXB_score']
    df77.to_csv(os.path.join(RES, 'gse77750_full_processed.csv'), index=False)
    print('\n--- 3A. GSE77750 Normal vs MDS vs AML-MRC ---')
    show77 = [g for g in ['HOXA_mean','HOXB_mean','HOXA5','HOXA7','HOXA9','HOXA10','HOXB2','HOXB3','HOXB4','HOXB6','MEIS1','BCL2','MCL1','CDA','SAMHD1'] if g in df77.columns]
    print(df77.groupby('Disease')[show77].median().round(2).to_string())
    print('\n--- 3B. GSE77750 by AZA Outcome ---')
    print(df77.groupby('AZA_Outcome')[show77].median().round(2).to_string())
