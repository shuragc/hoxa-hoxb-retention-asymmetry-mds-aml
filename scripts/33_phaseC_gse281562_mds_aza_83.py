import os
import re
import glob
import warnings
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score
import statsmodels.api as sm

warnings.filterwarnings('ignore')

BASE = r'd:\onedrive\01-研究\2026-32 AML HOX'
DATA = os.path.join(BASE, 'data')
RES = os.path.join(BASE, 'results')
G281_DIR = os.path.join(DATA, 'geo', 'GSE281562')
CNT_DIR = os.path.join(G281_DIR, 'counts')

# 1. Parse GSE281562 GSM metadata (83 MDS CD34+ AZA patients: Age, Sex, Responder/NonResp)
with open(os.path.join(G281_DIR, 'GSE281562_gsm_meta.soft.txt'), encoding='utf-8', errors='replace') as f:
    txt = f.read()

meta_rows = []
for b in txt.split('^SAMPLE = ')[1:]:
    gsm = b.splitlines()[0].strip()
    title = re.findall(r'!Sample_title = (.*)', b)
    chs = re.findall(r'!Sample_characteristics_ch1 = (.*)', b)
    sup = re.findall(r'!Sample_supplementary_file_\d+ = (.*)', b)
    d = {'GSM': gsm, 'Title': title[0].strip() if title else ''}
    for ch in chs:
        if ':' in ch:
            k, v = ch.split(':', 1)
            d[k.strip().lower()] = v.strip()
    if sup:
        d['File'] = sup[0].strip().split('/')[-1]
    meta_rows.append(d)

meta = pd.DataFrame(meta_rows)
print(f'GSE281562 metadata: {meta.shape}')
print('Responder counts:', meta['responder'].value_counts(dropna=False).to_dict())
print('Meta columns:', list(meta.columns))

# 2. Load and merge all 83 featureCounts files
files = sorted(glob.glob(os.path.join(CNT_DIR, '*.txt.gz')) + glob.glob(os.path.join(CNT_DIR, '*.txt')))
print(f'Found {len(files)} count files in {CNT_DIR}')

# Inspect first file schema
sample0 = pd.read_csv(files[0], sep='\t', comment='#', nrows=5)
print('First count file cols:', list(sample0.columns))
print(sample0.head(3).to_string())

# Build ENSG -> Symbol map from GSE270621
g270_idx_df = pd.read_csv(os.path.join(DATA, 'geo', 'GSE270621', 'GSE270621_raw_counts.txt.gz'), sep='\t', usecols=[0])
ENSG2SYM = {}
for raw_id in g270_idx_df.iloc[:, 0].astype(str):
    if '(' in raw_id and 'ENSG' in raw_id:
        sym, rest = raw_id.split('(', 1)
        ensg = rest.split(')', 1)[0].split('.')[0]
        if sym and ensg.startswith('ENSG'):
            ENSG2SYM[ensg] = sym.strip()

cnt_dict = {}
genes_idx = None
for fp in files:
    bn = os.path.basename(fp)
    gsm = bn.split('_')[0]
    df_f = pd.read_csv(fp, sep='\t', comment='#', header=None)
    gcol = df_f.columns[0]
    vcol = df_f.columns[-1]
    if genes_idx is None:
        genes_idx = df_f[gcol].astype(str).values
    cnt_dict[gsm] = pd.to_numeric(df_f[vcol], errors='coerce').fillna(0).values

raw_mat = pd.DataFrame(cnt_dict, index=genes_idx)
# Map IDs to gene symbols
if str(raw_mat.index[0]).startswith('ENSG'):
    raw_mat.index = [ENSG2SYM.get(str(x).split('.')[0], str(x).split('.')[0]) for x in raw_mat.index]
raw_mat = raw_mat.groupby(raw_mat.index).sum()
lib = raw_mat.sum(axis=0).replace(0, 1.0)
expr = np.log2(raw_mat.div(lib, axis=1) * 1e6 + 1.0).T  # samples (GSM) x genes
print(f'GSE281562 log2CPM matrix: {expr.shape}')

# 3. Compute HOX, cis-lncRNA, Epigenetic, DU-HOX, and HMA-Escape scores!
du_sig = pd.read_csv(os.path.join(RES, 'phaseA_du_hox_core_signature.csv'))['Gene'].head(30).tolist()
prim_sig = pd.read_csv(os.path.join(RES, 'phaseA_prim_hox_specific.csv'))['Gene'].head(30).tolist()

HOXA_G = ['HOXA1','HOXA2','HOXA3','HOXA4','HOXA5','HOXA6','HOXA7','HOXA9','HOXA10','HOXA11','HOXA13']
HOXB_G = ['HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','HOXB7','HOXB8','HOXB9']
HOX_CORE = ['HOXA7','HOXA9','HOXA10','HOXB2','HOXB3','HOXB6','MEIS1']
MONO_M = ['CD14','LYZ','VCAN','S100A8','S100A9']
PRIM_M = ['CD34','PROM1','ADGRG1','HLF','MECOM']

Z = (expr - expr.mean()) / expr.std().replace(0, np.nan)
def zmean(gl):
    pr = [g for g in gl if g in Z.columns and Z[g].notna().sum() > 20]
    if not pr: return pd.Series(np.nan, index=expr.index)
    s = Z[pr].mean(axis=1)
    return (s - s.mean()) / s.std()

sc = pd.DataFrame(index=expr.index)
sc['HOXA_score'] = zmean(HOXA_G)
sc['HOXB_score'] = zmean(HOXB_G)
sc['HOX_AB_diff'] = sc['HOXA_score'] - sc['HOXB_score']
sc['HOX_core'] = zmean(HOX_CORE)
sc['Mono_vs_Prim'] = zmean(MONO_M) - zmean(PRIM_M)
sc['Mono_vs_Prim'] = (sc['Mono_vs_Prim'] - sc['Mono_vs_Prim'].mean()) / sc['Mono_vs_Prim'].std()
sc['DU_HOX_sc30'] = zmean(du_sig)
sc['Prim_HOX_sc30'] = zmean(prim_sig)
sc['DU_minus_Prim_sc30'] = sc['DU_HOX_sc30'] - sc['Prim_HOX_sc30']
sc['DU_HOX_min'] = np.minimum(sc['HOX_core'], sc['Mono_vs_Prim'])

esc_p = []
for g, sgn in [('MCL1', 1), ('BCL2', -1), ('CDA', 1), ('SAMHD1', 1), ('UCK2', -1)]:
    if g in Z.columns: esc_p.append(sgn * Z[g])
sc['HMA_Ven_Escape'] = pd.concat(esc_p, axis=1).mean(axis=1)
sc['HMA_Ven_Escape'] = (sc['HMA_Ven_Escape'] - sc['HMA_Ven_Escape'].mean()) / sc['HMA_Ven_Escape'].std()
sc['DU_HOX_full'] = (sc['HOX_core'] + sc['Mono_vs_Prim'] + sc['HMA_Ven_Escape']) / np.sqrt(3.0)

key_genes = ['HOXA3','HOXA5','HOXA7','HOXA9','HOXA10','HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','MEIS1','PBX3','HLF','MECOM',
             'HOTAIRM1','HOTTIP','HOXA-AS2','HOXA-AS3','HOXB-AS3','DNMT3B','EZH2','TET2','KMT2A','MEN1','DOT1L',
             'BCL2','MCL1','CDA','SAMHD1','UCK1','UCK2','DCK','KLF1','GATA1','HBB']
for g in key_genes:
    if g in expr.columns:
        sc[g] = expr[g]

df = meta.set_index('GSM').join(sc, how='inner').reset_index()
df['NonResp'] = df['responder'].fillna('').astype(str).str.lower().apply(lambda x: 1.0 if 'non' in x else (0.0 if 'resp' in x else np.nan))
df['Age_num'] = pd.to_numeric(df['age'], errors='coerce')
df['Sex_M'] = (df['sex'].fillna('').astype(str).str.lower().str.startswith('m')).astype(float)
if 'genotype' in df.columns:
    print('GSE281562 genotype values:', df['genotype'].value_counts(dropna=False).head(10).to_dict())
df.to_csv(os.path.join(RES, 'phaseC_gse281562_mds_aza_processed.csv'), index=False)

sub = df.dropna(subset=['NonResp']).copy()
print(f'\n=== GSE281562 (2026) MDS CD34+ AZACITIDINE RESPONSE (N={len(sub)}: NonResp={int(sub.NonResp.sum())} vs Resp={int((sub.NonResp==0).sum())}) ===')
rows = []
test_feats = ['HOXA_score','HOXB_score','HOX_AB_diff','DU_HOX_sc30','Prim_HOX_sc30','DU_minus_Prim_sc30','Mono_vs_Prim','DU_HOX_min','HMA_Ven_Escape','DU_HOX_full'] + [g for g in key_genes if g in sub.columns]
for f in test_feats:
    v1 = sub[sub['NonResp'] == 1][f].dropna()
    v0 = sub[sub['NonResp'] == 0][f].dropna()
    if len(v1) < 10 or len(v0) < 10: continue
    _, p = stats.mannwhitneyu(v1, v0)
    auc = roc_auc_score(sub.loc[v1.index.union(v0.index), 'NonResp'], sub.loc[v1.index.union(v0.index), f])
    # Age+Sex adjusted Logistic regression
    s_l = sub[['NonResp', f, 'Age_num', 'Sex_M']].dropna()
    s_l[f + '_z'] = (s_l[f] - s_l[f].mean()) / (s_l[f].std() if s_l[f].std() > 0 else 1.0)
    try:
        m_l = sm.Logit(s_l['NonResp'], sm.add_constant(s_l[[f + '_z', 'Age_num', 'Sex_M']])).fit(disp=0)
        or_adj, p_adj = float(np.exp(m_l.params[f + '_z'])), float(m_l.pvalues[f + '_z'])
    except Exception:
        or_adj, p_adj = np.nan, np.nan
    rows.append({
        'Feature': f, 'Med_NonResp': round(float(v1.median()), 3), 'Med_Resp': round(float(v0.median()), 3),
        'Diff': round(float(v1.median() - v0.median()), 3), 'AUROC': round(float(auc), 3),
        'MW_p': float(p), 'OR_adjAgeSex': round(or_adj, 3), 'p_adjAgeSex': p_adj
    })

res_df = pd.DataFrame(rows).sort_values('MW_p')
res_df.to_csv(os.path.join(RES, 'phaseC_gse281562_aza_response_stats.csv'), index=False)
print(res_df.head(25).to_string(index=False))

# Also verify key biological correlations inside GSE281562 (83 MDS CD34+)!
print('\n=== GSE281562 (n=83 MDS CD34+) INTERNAL MECHANISTIC REPLICATION ===')
for g1, g2 in [('HOXA_score','KLF1'), ('HOXA_score','GATA1'), ('HOXA_score','HBB'),
               ('HOXA_score','CDA'), ('HOXA_score','SAMHD1'), ('DNMT3B','HOX_AB_diff'),
               ('EZH2','HOXB_score'), ('EZH2','HOXA_score'), ('DU_HOX_sc30','HMA_Ven_Escape'),
               ('HOXB-AS3','HOXB_score'), ('HOXA-AS3','HOXA_score')]:
    if g1 in df.columns and g2 in df.columns:
        r, p = stats.spearmanr(df[g1], df[g2], nan_policy='omit')
        print(f'  {g1:14s} vs {g2:14s}: rho={r:+.3f} (p={p:.3g})')
