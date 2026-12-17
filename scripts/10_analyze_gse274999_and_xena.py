import json, os, re, warnings
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score

warnings.filterwarnings('ignore')
ROOT = r'C:\Users\Shura\.gemini\antigravity\scratch\aml_hox_exploration'
RES = os.path.join(ROOT, 'results')
os.makedirs(RES, exist_ok=True)
maps = json.load(open(os.path.join(ROOT, 'data', 'gene_id_maps.json')))
ensg2sym = maps['ensg_to_sym']

HOXA_CORE = ['HOXA3','HOXA4','HOXA5','HOXA6','HOXA7','HOXA9','HOXA10']
HOXB_CORE = ['HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','HOXB7','HOXB8','HOXB9']
HOXA_ALL = ['HOXA1','HOXA2','HOXA3','HOXA4','HOXA5','HOXA6','HOXA7','HOXA9','HOXA10','HOXA11','HOXA13']
HOXB_ALL = ['HOXB1','HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','HOXB7','HOXB8','HOXB9','HOXB13']

# ==============================================================================
# 1. GSE274999: MDS/AML/CMML CD34+ HSPC Azacitidine Responder vs Non-Responder
# ==============================================================================
print('=== 1. GSE274999 (2025: MDS/AML/CMML CD34+ HSPCs + Azacitidine Response) ===')
p274 = os.path.join(ROOT, 'data', 'geo', 'GSE274999', 'GSE274999_oralAZA-STAR-counts.txt.gz')
raw274 = pd.read_csv(p274, sep=None, engine='python')
print('Raw shape:', raw274.shape, 'cols[:8]:', list(raw274.columns)[:8])
print('First col head:', raw274.iloc[:5, 0].tolist())

id_col = raw274.columns[0]
first_vals = raw274[id_col].astype(str)
if first_vals.str.startswith('ENSG').mean() > 0.3:
    raw274['sym'] = first_vals.str.split('.').str[0].map(ensg2sym)
else:
    raw274['sym'] = first_vals

# Parse SOFT metadata
txt = open(os.path.join(ROOT, 'data', 'geo', 'GSE274999', 'GSE274999_gsm_meta.soft.txt'), encoding='utf-8', errors='replace').read()
meta_rows = []
for b in txt.split('^SAMPLE = ')[1:]:
    gsm = b.splitlines()[0].strip()
    t = re.findall(r'!Sample_title = (.*)', b)[0].strip()
    ch = {}
    for m in re.findall(r'!Sample_characteristics_ch1 = (.*)', b):
        if ':' in m:
            k, v = m.split(':', 1)
            ch[k.strip()] = v.strip()
    desc = re.findall(r'!Sample_description = (.*)', b)
    ch['gsm'] = gsm
    ch['title'] = t
    ch['key'] = t.replace('[RNA-Seq]', '').strip()
    ch['desc_id'] = desc[0].strip() if desc else ''
    meta_rows.append(ch)
m274 = pd.DataFrame(meta_rows)
print('Metadata desc_id[:8]:', m274['desc_id'].head(8).tolist())

# Match columns to metadata desc_id (exclude Length!)
s_cols = [c for c in raw274.columns if c not in ('Geneid','Chr','Start','End','Strand','Length','sym') and pd.api.types.is_numeric_dtype(raw274[c])]
print('Numeric sample cols:', len(s_cols), 'examples:', s_cols[:8])
m274['matched_col'] = m274['desc_id'].where(m274['desc_id'].isin(s_cols))
print('Matched samples:', m274['matched_col'].notna().sum(), '/', len(m274))

lib = raw274[s_cols].sum(axis=0)
TARGET = sorted(set(HOXA_ALL + HOXB_ALL + ['MEIS1','PBX3','HLF','MECOM','CD34','MPO','CD14','S100A9','BCL2','MCL1','BCL2L1','UCK1','UCK2','DCK','CDA','SAMHD1']))
sub = raw274[raw274['sym'].isin(TARGET)].groupby('sym')[s_cols].sum()
cpm = np.log2(sub.div(lib, axis=1) * 1e6 + 1.0).T
cpm.index.name = 'matched_col'
df274 = m274.dropna(subset=['matched_col']).merge(cpm.reset_index(), on='matched_col', how='inner')
df274['patient'] = df274['key'].str.split('_').str[0]

# Compute HOXA and HOXB scores
ha = [g for g in HOXA_CORE if g in df274.columns]
hb = [g for g in HOXB_CORE if g in df274.columns]
df274['HOXA_mean'] = df274[ha].mean(axis=1)
df274['HOXB_mean'] = df274[hb].mean(axis=1)
df274['HOXA_score'] = df274[ha].apply(lambda x: (x - x.mean()) / (x.std() + 1e-8)).mean(axis=1)
df274['HOXB_score'] = df274[hb].apply(lambda x: (x - x.mean()) / (x.std() + 1e-8)).mean(axis=1)
df274['HOX_AB_diff'] = df274['HOXA_score'] - df274['HOXB_score']
df274.to_csv(os.path.join(RES, 'gse274999_aza_processed.csv'), index=False)

print('\n--- 1A. GSE274999 Crosstabs (Disease x Group x Treatment) ---')
print(pd.crosstab([df274['disease'], df274['treatment']], df274['group']))

print('\n--- 1B. Baseline (Diagnosis, pre-AZA) Responder vs Non-Responder (n=%d) ---' % (df274['treatment'] == 'Diagnosis').sum())
diag = df274[df274['treatment'] == 'Diagnosis'].copy()
y_d = (diag['group'] == 'responder').astype(int)
for g in ['HOXA_score','HOXB_score','HOX_AB_diff','HOXA_mean','HOXB_mean','HOXA5','HOXA7','HOXA9','HOXA10','HOXB2','HOXB3','HOXB4','HOXB6','MEIS1','PBX3','BCL2','MCL1','UCK1','UCK2','CDA','SAMHD1','CD14','CD34']:
    if g not in diag.columns: continue
    vr = diag.loc[diag['group']=='responder', g]
    vn = diag.loc[diag['group']=='non-responder', g]
    u, p = stats.mannwhitneyu(vr, vn)
    auc = roc_auc_score(y_d, diag[g])
    print(f'  {g:12s}: Resp(n={len(vr)})={vr.median():+5.2f} vs NonResp(n={len(vn)})={vn.median():+5.2f} | diff={vr.median()-vn.median():+5.2f} | AUC={auc:.3f} | p={p:.3e}')

print('\n--- 1C. ALL Timepoints Combined: Responder (n=%d) vs Non-Responder (n=%d) ---' % ((df274['group']=='responder').sum(), (df274['group']=='non-responder').sum()))
y_all = (df274['group'] == 'responder').astype(int)
for g in ['HOXA_score','HOXB_score','HOX_AB_diff','HOXA_mean','HOXB_mean','HOXA5','HOXA7','HOXA9','HOXA10','HOXB2','HOXB3','HOXB4','HOXB6','MEIS1','PBX3','BCL2','MCL1','UCK1','UCK2','CDA','SAMHD1','CD14','CD34']:
    if g not in df274.columns: continue
    vr = df274.loc[df274['group']=='responder', g]
    vn = df274.loc[df274['group']=='non-responder', g]
    u, p = stats.mannwhitneyu(vr, vn)
    auc = roc_auc_score(y_all, df274[g])
    if p < 0.15 or g in ['HOXA_score','HOXB_score','HOX_AB_diff','HOXA9','HOXA10','HOXB4','MEIS1']:
        print(f'  {g:12s}: Resp={vr.median():+5.2f} vs NonResp={vn.median():+5.2f} | diff={vr.median()-vn.median():+5.2f} | AUC={auc:.3f} | p={p:.3e}')

print('\n--- 1D. Disease Comparison inside GSE274999 Baseline CD34+ HSPCs (MDS vs AML vs CMML) ---')
print(diag.groupby('disease')[['HOXA_mean','HOXB_mean','HOXA9','HOXA10','HOXB4','MEIS1']].agg(['count','median']).round(2))
print('\n--- 1E. All Samples MDS vs AML vs CMML CD34+ HSPCs ---')
print(df274.groupby('disease')[['HOXA_mean','HOXB_mean','HOXA9','HOXA10','HOXB4','MEIS1']].agg(['count','median']).round(2))

# Paired Day 1 vs Day 8 AZA change split by Responder vs Non-Responder!
print('\n--- 1F. Paired Baseline (Diagnosis) -> Day 8 AZA Change in Responders vs Non-Responders ---')
d8 = df274[df274['treatment'] == 'injected azacitidine x 7 days'].set_index('patient')
d0 = diag.set_index('patient')
common_p = sorted(set(d0.index) & set(d8.index))
print(f'Paired Diagnosis->D8 patients: {len(common_p)}')
for grp_val in ['responder', 'non-responder']:
    pts = [p for p in common_p if d0.loc[p, 'group'] == grp_val]
    if len(pts) < 3: continue
    print(f'  [{grp_val}, n={len(pts)}]:')
    for g in ['HOXA_mean','HOXB_mean','HOXA9','HOXA10','HOXB4','MEIS1','CDA','SAMHD1']:
        delta = d8.loc[pts, g] - d0.loc[pts, g]
        _, p = stats.wilcoxon(d0.loc[pts, g], d8.loc[pts, g])
        print(f'    {g:10s}: D0={d0.loc[pts,g].median():.2f} -> D8={d8.loc[pts,g].median():.2f} (med_delta={delta.median():+.2f}, p={p:.3f})')

# ==============================================================================
# 2. UCSC Xena TOIL: GTEx Normal Whole Blood vs TCGA Adult AML vs TARGET Pediatric AML vs IndFail
# ==============================================================================
print('\n=== 2. UCSC Xena TOIL (Uniformly Processed Normal Blood vs Adult AML vs Pediatric AML) ===')
xena = pd.read_csv(os.path.join(ROOT, 'data', 'xena', 'xena_toil_blood_aml_hox.csv'))
def assign_xena_grp(r):
    if r['_study'] == 'GTEX' and r['detailed_category'] == 'Whole Blood':
        return 'Normal_Blood_GTEx'
    if r['_study'] == 'TCGA' and 'Acute Myeloid' in str(r['detailed_category']):
        return 'Adult_AML_TCGA'
    if r['_study'] == 'TARGET' and 'Induction Failure' in str(r['detailed_category']):
        return 'Ped_AML_IndFail_TARGET'
    if r['_study'] == 'TARGET' and r['detailed_category'] == 'Acute Myeloid Leukemia':
        return 'Ped_AML_TARGET'
    return 'Other'

xena['Group'] = xena.apply(assign_xena_grp, axis=1)
xsub = xena[xena['Group'] != 'Other'].copy()
print(xsub['Group'].value_counts())

# Note: Xena RSEM norm_count is already log2(norm_count + 1)
print('\nMedian log2(RSEM_norm+1) across Normal Blood vs Adult AML vs Pediatric AML vs Induction Failure:')
cols_show = ['HOXA3','HOXA5','HOXA7','HOXA9','HOXA10','HOXB2','HOXB3','HOXB4','HOXB6','MEIS1','PBX3','CDA','SAMHD1']
print(xsub.groupby('Group')[cols_show].median().round(2).to_string())

# Compare Pediatric AML Primary vs Induction Failure!
prim = xsub[xsub['Group'] == 'Ped_AML_TARGET']
indf = xsub[xsub['Group'] == 'Ped_AML_IndFail_TARGET']
print('\n--- 2B. TARGET Pediatric AML Primary (n=%d) vs Induction Failure (n=%d) ---' % (len(prim), len(indf)))
for g in ['HOXA5','HOXA7','HOXA9','HOXA10','HOXB2','HOXB3','HOXB4','HOXB6','MEIS1','PBX3']:
    u, p = stats.mannwhitneyu(indf[g].dropna(), prim[g].dropna())
    print(f'  {g:8s}: Primary={prim[g].median():.2f} vs IndFail={indf[g].median():.2f} (diff={indf[g].median()-prim[g].median():+.2f}, p={p:.3e})')
