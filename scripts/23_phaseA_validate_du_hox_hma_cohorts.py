import os
import gzip
import warnings
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score
from statsmodels.duration.hazard_regression import PHReg
import statsmodels.api as sm

warnings.filterwarnings('ignore')

BASE = r'd:\onedrive\01-研究\2026-32 AML HOX'
DATA = os.path.join(BASE, 'data')
RES = os.path.join(BASE, 'results')

# Load scRNA-derived signatures from GSE116256
du_sig = pd.read_csv(os.path.join(RES, 'phaseA_du_hox_core_signature.csv'))
du_mono_sig = pd.read_csv(os.path.join(RES, 'phaseA_du_hox_mono_specific.csv'))
prim_sig = pd.read_csv(os.path.join(RES, 'phaseA_prim_hox_specific.csv'))

DU_TOP30 = du_sig['Gene'].head(30).tolist()
PRIM_TOP30 = prim_sig['Gene'].head(30).tolist()
HOXA_GENES = ['HOXA1','HOXA2','HOXA3','HOXA4','HOXA5','HOXA6','HOXA7','HOXA9','HOXA10','HOXA11','HOXA13']
HOXB_GENES = ['HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','HOXB7','HOXB8','HOXB9']
HOX_CORE = ['HOXA7','HOXA9','HOXA10','HOXB2','HOXB3','HOXB6','MEIS1']
MONO_MARK = ['CD14','LYZ','VCAN','S100A8','S100A9']
PRIM_MARK = ['CD34','PROM1','ADGRG1','HLF','MECOM']

def zscore_df(df):
    sd = df.std(axis=0).replace(0, np.nan)
    return (df - df.mean(axis=0)) / sd

def compute_scores_from_expr_matrix(expr_sxg):
    """expr_sxg: DataFrame (samples x genes), already log2(CPM+1) or log2 array intensity."""
    cols = set(expr_sxg.columns)
    Z = zscore_df(expr_sxg)
    out = pd.DataFrame(index=expr_sxg.index)

    def mean_z(glist):
        present = [g for g in glist if g in cols and Z[g].notna().sum() > 3]
        if not present:
            return pd.Series(np.nan, index=expr_sxg.index), 0
        s = Z[present].mean(axis=1)
        return (s - s.mean()) / (s.std() if s.std() > 0 else 1.0), len(present)

    out['HOXA_score'], _ = mean_z(HOXA_GENES)
    out['HOXB_score'], _ = mean_z(HOXB_GENES)
    out['HOX_AB_diff'] = out['HOXA_score'] - out['HOXB_score']
    out['HOX_core'], _ = mean_z(HOX_CORE)
    out['Mono_z'], _ = mean_z(MONO_MARK)
    out['Prim_z'], _ = mean_z(PRIM_MARK)
    out['Mono_vs_Prim'] = out['Mono_z'] - out['Prim_z']
    out['Mono_vs_Prim'] = (out['Mono_vs_Prim'] - out['Mono_vs_Prim'].mean()) / out['Mono_vs_Prim'].std()
    out['DU_HOX_sc30'], n_du = mean_z(DU_TOP30)
    out['Prim_HOX_sc30'], n_pr = mean_z(PRIM_TOP30)
    out['DU_minus_Prim_sc30'] = out['DU_HOX_sc30'] - out['Prim_HOX_sc30']
    out['DU_HOX_min'] = np.minimum(out['HOX_core'], out['Mono_vs_Prim'])

    # Escape axis
    esc_cols = []
    for g, sgn in [('MCL1', 1), ('BCL2', -1), ('CDA', 1), ('SAMHD1', 1), ('UCK2', -1)]:
        if g in cols and Z[g].notna().sum() > 3:
            esc_cols.append(sgn * Z[g])
    if esc_cols:
        e = pd.concat(esc_cols, axis=1).mean(axis=1)
        out['HMA_Ven_Escape'] = (e - e.mean()) / e.std()
    else:
        out['HMA_Ven_Escape'] = np.nan

    out['DU_HOX_full'] = (out['HOX_core'] + out['Mono_vs_Prim'] + out['HMA_Ven_Escape']) / np.sqrt(3.0)
    for g in ['HOXA9','HOXA10','HOXB2','HOXB6','MEIS1','BCL2','MCL1','CDA','SAMHD1','UCK1','UCK2']:
        if g in cols:
            out[g] = expr_sxg[g]
    return out, n_du, n_pr

# Build complete 60,669-gene Ensembl-to-Symbol map from GSE270621 index: SYMBOL(ENSG0000...version)
g270_idx_df = pd.read_csv(os.path.join(DATA, 'geo', 'GSE270621', 'GSE270621_raw_counts.txt.gz'), sep='\t', usecols=[0])
ENSG2SYM = {}
for raw_id in g270_idx_df.iloc[:, 0].astype(str):
    if '(' in raw_id and 'ENSG' in raw_id:
        sym, rest = raw_id.split('(', 1)
        ensg = rest.split(')', 1)[0].split('.')[0]
        if sym and ensg.startswith('ENSG'):
            ENSG2SYM[ensg] = sym.strip()
# Merge any extra mappings from gene_id_maps.json
import json
with open(os.path.join(DATA, 'gene_id_maps.json')) as f:
    gmap_json = json.load(f)
for k, v in gmap_json.get('ensembl_to_symbol', {}).items():
    ENSG2SYM.setdefault(str(k).split('.')[0], v)
print(f'Built complete ENSG->Symbol map: {len(ENSG2SYM):,} genes')

def map_to_symbol_logcpm(df):
    num_c = df.select_dtypes(include=[np.number]).columns
    d = df[num_c].copy()
    new_idx = []
    for x in d.index.astype(str):
        if '(' in x and 'ENSG' in x:
            new_idx.append(x.split('(', 1)[0].strip())
        elif x.startswith('ENSG'):
            ens = x.split('.')[0]
            new_idx.append(ENSG2SYM.get(ens, ens))
        else:
            new_idx.append(x.strip())
    d.index = new_idx
    d = d.groupby(d.index).sum()
    lib = d.sum(axis=0).replace(0, 1.0)
    return np.log2(d.div(lib, axis=1) * 1e6 + 1.0).T  # samples x genes

val_rows = []

def eval_binary_cohort(cohort_name, scores_df, y_bin, pos_label='Resistant'):
    """y_bin: 1 = Resistant/Non-Responder/Progression, 0 = Responder."""
    y = pd.Series(y_bin, index=scores_df.index).dropna().astype(int)
    sc = scores_df.loc[y.index]
    print(f'\n=== {cohort_name} (N={len(y)}, {pos_label}={int(y.sum())} vs Resp={int((y==0).sum())}) ===')
    for feat in ['HOXA_score', 'HOXB_score', 'HOX_AB_diff', 'HOXA9', 'HOXB2', 'MEIS1',
                 'Mono_vs_Prim', 'DU_HOX_min', 'DU_HOX_sc30', 'Prim_HOX_sc30', 'DU_minus_Prim_sc30',
                 'HMA_Ven_Escape', 'DU_HOX_full']:
        if feat not in sc.columns or sc[feat].notna().sum() < 10:
            continue
        v = sc[feat].dropna()
        yy = y.loc[v.index]
        v1, v0 = v[yy == 1], v[yy == 0]
        if len(v1) < 3 or len(v0) < 3:
            continue
        auc = roc_auc_score(yy, v)
        _, p = stats.mannwhitneyu(v1, v0)
        val_rows.append({
            'Cohort': cohort_name, 'N_pos': len(v1), 'N_neg': len(v0), 'PosLabel': pos_label,
            'Feature': feat, 'Med_Pos': round(float(v1.median()), 3), 'Med_Neg': round(float(v0.median()), 3),
            'Diff': round(float(v1.median() - v0.median()), 3), 'AUROC': round(float(auc), 3), 'p_value': float(p)
        })
        if p < 0.15 or feat in ['HOXA_score','HOXB_score','DU_HOX_sc30','DU_minus_Prim_sc30','HMA_Ven_Escape','DU_HOX_full']:
            print(f'  {feat:20s}: Pos={v1.median():+.3f} vs Neg={v0.median():+.3f} | AUROC={auc:.3f} | MW p={p:.4g}')

# -----------------------------------------------------------------------------
# 1) GSE274999 (MDS/AML/CMML CD34+ AZA: Responder vs Non-responder)
# -----------------------------------------------------------------------------
g274_meta = pd.read_csv(os.path.join(RES, 'gse274999_aza_processed.csv'))
g274_raw = pd.read_csv(os.path.join(DATA, 'geo', 'GSE274999', 'GSE274999_oralAZA-STAR-counts.txt.gz'), sep='\t', index_col=0)
g274_expr = map_to_symbol_logcpm(g274_raw)
sc274, ndu, npr = compute_scores_from_expr_matrix(g274_expr)
print(f'\nGSE274999 (n={len(sc274)}) signature coverage: DU_sc30={ndu}/30, Prim_sc30={npr}/30')
m274 = g274_meta.drop_duplicates(subset=['matched_col']).set_index('matched_col')
common274 = sc274.index.intersection(m274.index)
sc274_m, m274 = sc274.loc[common274], m274.loc[common274]
print('  GSE274999 group values:', m274['group'].value_counts().to_dict())
print('  GSE274999 treatment values:', m274['treatment'].value_counts().to_dict())
y_nr274 = m274['group'].astype(str).str.lower().apply(lambda x: 1 if 'non' in x else (0 if 'resp' in x else np.nan))
eval_binary_cohort('GSE274999_AZA_AllSamples', sc274_m, y_nr274, 'NonResponder')
base274 = m274['treatment'].astype(str).str.contains('D0|Pre|Base|0|Screen|untreat', case=False)
if base274.sum() >= 12:
    eval_binary_cohort('GSE274999_AZA_Baseline', sc274_m[base274], y_nr274[base274], 'NonResponder')
sc274_m.join(m274[['disease','group','treatment']]).to_csv(os.path.join(RES, 'phaseA_gse274999_du_hox_scores.csv'))

# -----------------------------------------------------------------------------
# 2) GSE270621 (AML Venetoclax+Decitabine: Responder vs Non-responder)
# -----------------------------------------------------------------------------
g270_meta = pd.read_csv(os.path.join(RES, 'gse270621_vendec_processed.csv'))
g270_raw = pd.read_csv(os.path.join(DATA, 'geo', 'GSE270621', 'GSE270621_raw_counts.txt.gz'), sep='\t', index_col=0)
g270_expr = map_to_symbol_logcpm(g270_raw)
sc270, ndu, npr = compute_scores_from_expr_matrix(g270_expr)
print(f'\nGSE270621 (n={len(sc270)}) signature coverage: DU_sc30={ndu}/30, Prim_sc30={npr}/30')
id_col_270 = next((c for c in g270_meta.columns if g270_meta[c].astype(str).isin(sc270.index).sum() > 10), None)
m270 = g270_meta.drop_duplicates(subset=[id_col_270]).set_index(id_col_270)
common270 = sc270.index.intersection(m270.index)
sc270_m, m270 = sc270.loc[common270], m270.loc[common270]
resp_col = next((c for c in m270.columns if 'resp' in c.lower() or 'group' in c.lower() or 'status' in c.lower()), None)
y_nr270 = m270[resp_col].astype(str).str.lower().apply(lambda x: 1 if 'non' in x else (0 if 'resp' in x else np.nan))
eval_binary_cohort('GSE270621_VenDec_PreTx', sc270_m, y_nr270, 'NonResponder')
# Also Newly Diagnosed only vs R/R
nd_mask = m270[resp_col].astype(str).str.contains('ND', case=False)
if nd_mask.sum() >= 8:
    eval_binary_cohort('GSE270621_VenDec_NewlyDiag', sc270_m[nd_mask], y_nr270[nd_mask], 'NonResponder')
sc270_m.join(m270[[resp_col]]).to_csv(os.path.join(RES, 'phaseA_gse270621_du_hox_scores.csv'))

# -----------------------------------------------------------------------------
# 3) GSE272173 (14 Paired Pre-AZA vs Post-AZA MDS CD34+)
# -----------------------------------------------------------------------------
g272_raw = pd.read_csv(os.path.join(DATA, 'geo', 'GSE272173', 'GSE272173_count.txt.gz'), sep='\t', index_col=0)
g272_expr = map_to_symbol_logcpm(g272_raw)
sc272, ndu, npr = compute_scores_from_expr_matrix(g272_expr)
print(f'\nGSE272173 (n={len(sc272)}) signature coverage: DU_sc30={ndu}/30, Prim_sc30={npr}/30')
pre_cols = sorted([c for c in sc272.index if c.endswith('_pre')])
pairs_pre, pairs_post = [], []
for pc in pre_cols:
    po = pc.replace('_pre', '_post')
    if po in sc272.index:
        pairs_pre.append(pc)
        pairs_post.append(po)
print(f'=== GSE272173 Paired Pre -> Post AZA (n={len(pairs_pre)} pairs) ===')
paired_rows = []
for feat in ['HOXA_score','HOXB_score','HOX_AB_diff','HOXA9','HOXB2','MEIS1','DU_HOX_sc30','Prim_HOX_sc30','DU_minus_Prim_sc30','Mono_vs_Prim','DU_HOX_min','HMA_Ven_Escape','DU_HOX_full','CDA','SAMHD1','MCL1','BCL2']:
    if feat in sc272.columns:
        v_pre = sc272.loc[pairs_pre, feat].values
        v_post = sc272.loc[pairs_post, feat].values
        diff = v_post - v_pre
        _, p = stats.wilcoxon(diff)
        paired_rows.append({'Feature': feat, 'Pre_med': round(float(np.median(v_pre)), 3), 'Post_med': round(float(np.median(v_post)), 3), 'Delta_med': round(float(np.median(diff)), 3), 'Wilcoxon_p': float(p)})
        print(f'  {feat:20s}: Pre={np.median(v_pre):+.3f} -> Post={np.median(v_post):+.3f} (dMed={np.median(diff):+.3f}) | Wilcoxon p={p:.4g}')
pd.DataFrame(paired_rows).to_csv(os.path.join(RES, 'phaseA_gse272173_paired_du_hox.csv'), index=False)

# -----------------------------------------------------------------------------
# 4) GSE289786 (RJAML n=142 Aza+Ven: De Novo vs Secondary AML + DU-HOX structure)
# -----------------------------------------------------------------------------
g289_meta = pd.read_csv(os.path.join(RES, 'gse289786_azaven_processed.csv'))
g289_raw = pd.read_csv(os.path.join(DATA, 'geo', 'GSE289786', 'GSE289786_RJAML_AzaVen_Cohort1_110_Cohort2_32_RawCount.txt.gz'), sep='\t', index_col=0)
g289_expr = map_to_symbol_logcpm(g289_raw)
sc289, ndu, npr = compute_scores_from_expr_matrix(g289_expr)
print(f'\nGSE289786 (n={len(sc289)}) signature coverage: DU_sc30={ndu}/30, Prim_sc30={npr}/30')
for c1 in ['DU_HOX_sc30', 'DU_minus_Prim_sc30', 'DU_HOX_min', 'DU_HOX_full', 'HOXA_score', 'HOXB_score']:
    r_esc, p_esc = stats.spearmanr(sc289[c1], sc289['HMA_Ven_Escape'], nan_policy='omit')
    r_bcl, _ = stats.spearmanr(sc289[c1], sc289['BCL2'], nan_policy='omit')
    r_mcl, _ = stats.spearmanr(sc289[c1], sc289['MCL1'], nan_policy='omit')
    r_cda, _ = stats.spearmanr(sc289[c1], sc289['CDA'], nan_policy='omit')
    r_sam, _ = stats.spearmanr(sc289[c1], sc289['SAMHD1'], nan_policy='omit')
    print(f'  GSE289786 {c1:20s} vs Escape={r_esc:+.3f}(p={p_esc:.2g}) | BCL2={r_bcl:+.3f} MCL1={r_mcl:+.3f} CDA={r_cda:+.3f} SAMHD1={r_sam:+.3f}')
# Compare Secondary vs De Novo AML in GSE289786
id289 = next((c for c in g289_meta.columns if g289_meta[c].astype(str).isin(sc289.index).sum() > 50), None)
if id289:
    m289 = g289_meta.drop_duplicates(subset=[id289]).set_index(id289)
    sc289 = sc289.join(m289[[c for c in ['sAML','is_sAML','Secondary_AML','batch','cohort'] if c in m289.columns]], how='left')
sc289.to_csv(os.path.join(RES, 'phaseA_gse289786_du_hox_scores.csv'))

# -----------------------------------------------------------------------------
# 5) GSE77750 (MDS/AML-MRC AZA Progression vs Response - full GPL10558 matrix!)
# -----------------------------------------------------------------------------
g77 = pd.read_csv(os.path.join(RES, 'gse77750_aza_processed.csv'))
print('\nGSE77750 aza cols:', list(g77.columns)[:15])
rc77 = next((c for c in g77.columns if 'resp' in c.lower() or 'aza' in c.lower() or 'outcome' in c.lower() or 'prog' in c.lower()), None)
if rc77:
    print('  GSE77750 outcomes:', g77[rc77].value_counts().to_dict())
    # Re-evaluate DU_HOX_min & Escape on GSE77750 using available genes
    g77_sc = g77.set_index(g77.columns[0])
    # Compute Mono_vs_Prim & Escape if genes exist
    y_prog = g77_sc[rc77].astype(str).str.lower().apply(lambda x: 1 if 'prog' in x or 'fail' in x or 'non' in x else (0 if 'resp' in x or 'cr' in x else np.nan))
    for feat in [c for c in ['HOXA_score','HOXB_score','HOX_AB_diff','HOXA9','HOXB2','CDA','SAMHD1','BCL2','MCL1'] if c in g77_sc.columns]:
        v = pd.to_numeric(g77_sc[feat], errors='coerce').dropna()
        yy = y_prog.loc[v.index].dropna()
        v = v.loc[yy.index]
        if (yy==1).sum() >= 3 and (yy==0).sum() >= 3:
            auc = roc_auc_score(yy, v)
            _, p = stats.mannwhitneyu(v[yy==1], v[yy==0])
            val_rows.append({'Cohort':'GSE77750_AZA_ProgVsResp', 'N_pos':int((yy==1).sum()), 'N_neg':int((yy==0).sum()), 'PosLabel':'Progression',
                             'Feature':feat, 'Med_Pos':round(float(v[yy==1].median()),3), 'Med_Neg':round(float(v[yy==0].median()),3),
                             'Diff':round(float(v[yy==1].median()-v[yy==0].median()),3), 'AUROC':round(float(auc),3), 'p_value':float(p)})
            if p < 0.15 or feat in ['HOXA_score','HOXB_score','HOXB2','CDA']:
                print(f'  GSE77750 {feat:16s}: Prog={v[yy==1].median():+.3f} vs Resp={v[yy==0].median():+.3f} | AUROC={auc:.3f} | p={p:.4g}')

val_df = pd.DataFrame(val_rows)
val_df.to_csv(os.path.join(RES, 'phaseA_du_hox_hma_cohort_validation.csv'), index=False)
print('\nSaved phaseA_du_hox_hma_cohort_validation.csv')
