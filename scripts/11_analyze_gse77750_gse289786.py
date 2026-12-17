import gzip, json, os, re, urllib.request, warnings
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score

warnings.filterwarnings('ignore')
ROOT = r'C:\Users\Shura\.gemini\antigravity\scratch\aml_hox_exploration'
RES = os.path.join(ROOT, 'results')
maps = json.load(open(os.path.join(ROOT, 'data', 'gene_id_maps.json')))
ensg2sym = maps['ensg_to_sym']

HOXA_CORE = ['HOXA3','HOXA4','HOXA5','HOXA6','HOXA7','HOXA9','HOXA10']
HOXB_CORE = ['HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','HOXB7','HOXB8','HOXB9']
TARGET = sorted(set([
    'HOXA1','HOXA2','HOXA3','HOXA4','HOXA5','HOXA6','HOXA7','HOXA9','HOXA10','HOXA11','HOXA13',
    'HOXB1','HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','HOXB7','HOXB8','HOXB9','HOXB13',
    'MEIS1','PBX3','HLF','MECOM','CD34','MPO','CD14','S100A9','BCL2','MCL1','BCL2L1','UCK1','UCK2','DCK','CDA','SAMHD1'
]))

# ==============================================================================
# 1. GSE77750 (MDS/AML Azacitidine Responder vs Non-Responder, GPL10558)
# ==============================================================================
print('=== 1. GSE77750 (MDS/AML Azacitidine Responder vs Non-Responder) ===', flush=True)
p77 = os.path.join(ROOT, 'data', 'geo', 'GSE77750', 'GSE77750_series_matrix.txt.gz')
meta77 = {}
expr_lines = []
in_table = False
with gzip.open(p77, 'rt', encoding='utf-8', errors='replace') as f:
    for line in f:
        line = line.rstrip('\n')
        if line.startswith('!Sample_geo_accession'):
            meta77['gsm'] = [x.strip('"') for x in line.split('\t')[1:]]
        elif line.startswith('!Sample_title'):
            meta77['title'] = [x.strip('"') for x in line.split('\t')[1:]]
        elif line.startswith('!Sample_characteristics_ch1'):
            vals = [x.strip('"') for x in line.split('\t')[1:]]
            key = vals[0].split(':')[0].strip() if ':' in vals[0] else f'char_{len(meta77)}'
            meta77[key] = [v.split(':', 1)[1].strip() if ':' in v else v for v in vals]
        elif line.startswith('!series_matrix_table_begin'):
            in_table = True
            continue
        elif line.startswith('!series_matrix_table_end'):
            break
        elif in_table:
            expr_lines.append(line)

m77 = pd.DataFrame(meta77)
print('GSE77750 meta shape:', m77.shape, 'cols:', list(m77.columns))
for c in m77.columns:
    if c not in ('gsm','title'):
        print(f'  {c}:', m77[c].value_counts().head(8).to_dict())
print('  titles[:6]:', m77['title'].head(6).tolist())

import io
df77_raw = pd.read_csv(io.StringIO('\n'.join(expr_lines)), sep='\t')
df77_raw.columns = [c.strip('"') for c in df77_raw.columns]
id_col77 = df77_raw.columns[0]
df77_raw[id_col77] = df77_raw[id_col77].astype(str).str.strip('"')
print('GSE77750 expr shape:', df77_raw.shape, 'probe examples:', df77_raw[id_col77].head(5).tolist())

# Map Illumina GPL10558 probes via GEO GPL10558 annot or MyGene.info
gpl10558_p = os.path.join(ROOT, 'data', 'geo', 'GPL10558_annot.json')
if os.path.exists(gpl10558_p):
    p2s_10558 = json.load(open(gpl10558_p))
else:
    # Fetch GPL10558 annot from GEO FTP (~12MB) or query MyGene.info with Illumina probe IDs?
    # Actually MyGene.info supports reporter.Illumina_HumanHT_12_V4! Let's check with a tiny test!
    body = ('q=' + ','.join(TARGET) + '&scopes=symbol&species=human&fields=symbol,reporter').encode()
    req = urllib.request.Request('https://mygene.info/v3/query', data=body, headers={'Content-Type':'application/x-www-form-urlencoded','User-Agent':'Mozilla/5.0'})
    with urllib.request.urlopen(req, timeout=30) as r:
        res_mg = json.loads(r.read().decode())
    p2s_10558 = {}
    for item in res_mg:
        sym = item.get('symbol')
        rep = item.get('reporter', {})
        if not sym or not isinstance(rep, dict): continue
        for rk, rv in rep.items():
            vals = [rv] if isinstance(rv, str) else (rv if isinstance(rv, list) else [])
            for p in vals:
                if str(p).startswith('ILMN_'):
                    p2s_10558[str(p)] = sym
    json.dump(p2s_10558, open(gpl10558_p, 'w'), indent=2)
print('Mapped ILMN probes for target genes:', len(p2s_10558), 'unique genes:', len(set(p2s_10558.values())))

df77_raw['sym'] = df77_raw[id_col77].map(p2s_10558)
df77_sub = df77_raw.dropna(subset=['sym']).copy()
s_cols77 = [c for c in df77_sub.columns if c not in (id_col77, 'sym')]
# Collapse multiple probes per gene by highest mean expression (standard for microarray)
df77_sub['mean_e'] = df77_sub[s_cols77].mean(axis=1)
df77_best = df77_sub.sort_values('mean_e', ascending=False).drop_duplicates('sym').set_index('sym')[s_cols77].T
df77_best.index.name = 'gsm'
df77 = m77.merge(df77_best.reset_index(), on='gsm', how='inner')
print('GSE77750 merged:', df77.shape, 'HOXA/B found:', sorted([g for g in df77.columns if g.startswith(('HOXA','HOXB'))]))

# Check if GSE77750 is log2 scaled
if 'HOXA9' in df77.columns:
    print('GSE77750 HOXA9 range:', df77['HOXA9'].min(), df77['HOXA9'].max())
    if df77['HOXA9'].max() > 30:
        for g in TARGET:
            if g in df77.columns:
                df77[g] = np.log2(np.clip(df77[g].astype(float), 1.0, None))

ha77 = [g for g in HOXA_CORE if g in df77.columns]
hb77 = [g for g in HOXB_CORE if g in df77.columns]
df77['HOXA_score'] = df77[ha77].apply(lambda x: (x - x.mean()) / (x.std() + 1e-8)).mean(axis=1)
df77['HOXB_score'] = df77[hb77].apply(lambda x: (x - x.mean()) / (x.std() + 1e-8)).mean(axis=1)
df77['HOX_AB_diff'] = df77['HOXA_score'] - df77['HOXB_score']
df77.to_csv(os.path.join(RES, 'gse77750_aza_processed.csv'), index=False)

# Find response column in m77
resp_cols = [c for c in m77.columns if any(k in c.lower() for k in ['resp', 'group', 'status', 'outcome', 'aza'])]
print('Response candidate cols in GSE77750:', resp_cols)
for rc in resp_cols:
    vals = df77[rc].astype(str)
    print(f'  Values in {rc}:', vals.value_counts().to_dict())
    r_mask = vals.str.contains('^resp|sensitive|CR|PR|HI|yes', case=False, regex=True) & ~vals.str.contains('non|no|resist|fail|refract', case=False, regex=True)
    nr_mask = vals.str.contains('non|resist|fail|refract|^no$', case=False, regex=True)
    if r_mask.sum() >= 5 and nr_mask.sum() >= 5:
        sub77 = df77[r_mask | nr_mask].copy()
        sub77['is_resp'] = r_mask[r_mask | nr_mask].astype(int)
        print(f'\n--- GSE77750 AZA Responder (n={sub77["is_resp"].sum()}) vs Non-Responder (n={(1-sub77["is_resp"]).sum()}) ---')
        for g in ['HOXA_score','HOXB_score','HOX_AB_diff','HOXA5','HOXA7','HOXA9','HOXA10','HOXB2','HOXB3','HOXB4','HOXB6','MEIS1','PBX3','BCL2','MCL1','UCK1','UCK2','CDA','SAMHD1']:
            if g not in sub77.columns: continue
            vr = sub77.loc[sub77['is_resp']==1, g].dropna()
            vn = sub77.loc[sub77['is_resp']==0, g].dropna()
            u, p = stats.mannwhitneyu(vr, vn)
            auc = roc_auc_score(sub77['is_resp'], sub77[g])
            print(f'  {g:12s}: Resp={vr.median():+5.2f} vs NonResp={vn.median():+5.2f} | diff={vr.median()-vn.median():+5.2f} | AUC={auc:.3f} | p={p:.3e}')

# ==============================================================================
# 2. GSE289786 (142 AML Patients Treated with Azacitidine + Venetoclax, 2025)
# ==============================================================================
print('\n=== 2. GSE289786 (2025: 142 AML Patients Treated with Azacitidine + Venetoclax) ===', flush=True)
txt289 = open(os.path.join(ROOT, 'data', 'geo', 'GSE289786', 'GSE289786_gsm_meta.soft.txt'), encoding='utf-8', errors='replace').read()
blocks289 = txt289.split('^SAMPLE = ')[1:]
meta289 = []
for b in blocks289:
    gsm = b.splitlines()[0].strip()
    t = re.findall(r'!Sample_title = (.*)', b)[0].strip()
    desc = '; '.join(x.strip() for x in re.findall(r'!Sample_description = (.*)', b))
    ch = {}
    for m in re.findall(r'!Sample_characteristics_ch1 = (.*)', b):
        if ':' in m:
            k, v = m.split(':', 1)
            k = k.strip()
            if k in ch: ch[k] += '; ' + v.strip()
            else: ch[k] = v.strip()
    ch['gsm'] = gsm; ch['title'] = t; ch['desc'] = desc
    meta289.append(ch)
m289 = pd.DataFrame(meta289)
print('GSE289786 meta shape:', m289.shape, 'cols:', list(m289.columns))
print('First 3 rows:\n', m289.head(3).to_string())
for c in m289.columns:
    if c not in ('gsm','title'):
        print(f'  {c}:', m289[c].value_counts().head(8).to_dict())

p289 = os.path.join(ROOT, 'data', 'geo', 'GSE289786', 'GSE289786_RJAML_AzaVen_Cohort1_110_Cohort2_32_RawCount.txt.gz')
raw289 = pd.read_csv(p289, sep=None, engine='python')
print('GSE289786 raw shape:', raw289.shape, 'cols[:8]:', list(raw289.columns)[:8])
print('First col head:', raw289.iloc[:5, 0].tolist())
id289 = raw289.columns[0]
if raw289[id289].astype(str).str.startswith('ENSG').mean() > 0.3:
    raw289['sym'] = raw289[id289].astype(str).str.split('.').str[0].map(ensg2sym)
else:
    raw289['sym'] = raw289[id289].astype(str)
scols289 = [c for c in raw289.columns if c not in (id289, 'sym') and pd.api.types.is_numeric_dtype(raw289[c])]
lib289 = raw289[scols289].sum(axis=0)
sub289 = raw289[raw289['sym'].isin(TARGET)].groupby('sym')[scols289].sum()
cpm289 = np.log2(sub289.div(lib289, axis=1) * 1e6 + 1.0).T
cpm289.index.name = 'title'
df289 = m289.merge(cpm289.reset_index(), on='title', how='inner')
print('GSE289786 merged:', df289.shape)
ha289 = [g for g in HOXA_CORE if g in df289.columns]
hb289 = [g for g in HOXB_CORE if g in df289.columns]
df289['HOXA_score'] = df289[ha289].apply(lambda x: (x - x.mean()) / (x.std() + 1e-8)).mean(axis=1)
df289['HOXB_score'] = df289[hb289].apply(lambda x: (x - x.mean()) / (x.std() + 1e-8)).mean(axis=1)
df289['HOX_AB_diff'] = df289['HOXA_score'] - df289['HOXB_score']
df289.to_csv(os.path.join(RES, 'gse289786_azaven_processed.csv'), index=False)

# Compare Secondary AML vs De novo AML in GSE289786 (n=142)!!
if 'genotype' in df289.columns:
    sec = df289[df289['genotype'].str.contains('Yes', case=False, na=False)]
    dn  = df289[df289['genotype'].str.contains('No', case=False, na=False)]
    print(f'\n--- GSE289786 Secondary AML (n={len(sec)}) vs De Novo AML (n={len(dn)}) ---')
    for g in ['HOXA_score','HOXB_score','HOX_AB_diff','HOXA9','HOXA10','HOXB4','HOXB6','MEIS1','BCL2','MCL1','CDA','SAMHD1','CD14']:
        if g not in df289.columns: continue
        u, p = stats.mannwhitneyu(sec[g].dropna(), dn[g].dropna())
        print(f'  {g:12s}: Secondary={sec[g].median():+5.2f} vs DeNovo={dn[g].median():+5.2f} | diff={sec[g].median()-dn[g].median():+5.2f} | p={p:.3e}')
