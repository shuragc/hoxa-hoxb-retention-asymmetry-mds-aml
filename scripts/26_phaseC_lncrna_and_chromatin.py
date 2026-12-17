import os
import json
import warnings
import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings('ignore')

BASE = r'd:\onedrive\01-研究\2026-32 AML HOX'
DATA = os.path.join(BASE, 'data')
RES = os.path.join(BASE, 'results')

# Build 60,624-gene ENSG -> Symbol map from GSE270621
g270_idx_df = pd.read_csv(os.path.join(DATA, 'geo', 'GSE270621', 'GSE270621_raw_counts.txt.gz'), sep='\t', usecols=[0])
ENSG2SYM = {}
for raw_id in g270_idx_df.iloc[:, 0].astype(str):
    if '(' in raw_id and 'ENSG' in raw_id:
        sym, rest = raw_id.split('(', 1)
        ensg = rest.split(')', 1)[0].split('.')[0]
        if sym and ensg.startswith('ENSG'):
            ENSG2SYM[ensg] = sym.strip()

def load_sym_logcpm(path):
    df = pd.read_csv(path, sep='\t', index_col=0)
    num_c = df.select_dtypes(include=[np.number]).columns
    d = df[num_c].copy()
    new_idx = []
    for x in d.index.astype(str):
        if '(' in x and 'ENSG' in x:
            new_idx.append(x.split('(', 1)[0].strip())
        elif x.startswith('ENSG'):
            new_idx.append(ENSG2SYM.get(x.split('.')[0], x.split('.')[0]))
        else:
            new_idx.append(x.strip())
    d.index = new_idx
    d = d.groupby(d.index).sum()
    lib = d.sum(axis=0).replace(0, 1.0)
    return np.log2(d.div(lib, axis=1) * 1e6 + 1.0).T

HOXA_ANT = ['HOXA1','HOXA2','HOXA3','HOXA4','HOXA5','HOXA6']
HOXA_POST = ['HOXA7','HOXA9','HOXA10','HOXA11','HOXA13']
HOXA_ALL = HOXA_ANT + HOXA_POST
HOXB_ANT = ['HOXB2','HOXB3','HOXB4','HOXB5','HOXB6']
HOXB_POST = ['HOXB7','HOXB8','HOXB9']
HOXB_ALL = HOXB_ANT + HOXB_POST

LNCRNAS = ['HOTAIRM1','HOTTIP','HOXA-AS2','HOXA-AS3','HOXA11-AS','HOXB-AS1','HOXB-AS3','HOXB-AS4','MIR196A1','MIR196B']
EPI_REGS = ['KMT2A','MEN1','DOT1L','MLLT3','MLLT10','WDR5','EZH2','EED','SUZ12','BMI1','CBX2','ASXL1','CTCF','DNMT1','DNMT3A','DNMT3B','TET2','UHRF1','KDM6A','KDM6B','NPM1','XPO1','MEIS1','PBX3','HLF','MECOM']

def z_mean(df, glist):
    pres = [g for g in glist if g in df.columns and df[g].std() > 1e-6]
    if not pres:
        return pd.Series(np.nan, index=df.index)
    Z = (df[pres] - df[pres].mean()) / df[pres].std()
    s = Z.mean(axis=1)
    return (s - s.mean()) / (s.std() if s.std() > 0 else 1.0)

def analyze_lnc_epi(expr, cohort_name):
    axes = pd.DataFrame(index=expr.index)
    axes['HOXA_all'] = z_mean(expr, HOXA_ALL)
    axes['HOXA_ant_3p'] = z_mean(expr, HOXA_ANT)
    axes['HOXA_post_5p'] = z_mean(expr, HOXA_POST)
    axes['HOXA_5p_minus_3p'] = axes['HOXA_post_5p'] - axes['HOXA_ant_3p']
    axes['HOXB_all'] = z_mean(expr, HOXB_ALL)
    axes['HOX_A_minus_B'] = axes['HOXA_all'] - axes['HOXB_all']
    if 'HOXA9' in expr.columns: axes['HOXA9'] = expr['HOXA9']
    if 'HOXB2' in expr.columns: axes['HOXB2'] = expr['HOXB2']
    if 'HOXB6' in expr.columns: axes['HOXB6'] = expr['HOXB6']

    rows = []
    for g in LNCRNAS + EPI_REGS:
        if g not in expr.columns or expr[g].std() < 1e-6:
            continue
        rec = {'Cohort': cohort_name, 'Gene': g, 'Class': 'HOX_lncRNA' if g in LNCRNAS else 'Epigenetic_TF',
               'Mean_logCPM': round(float(expr[g].mean()), 2), 'Pct_gt1': round(100 * (expr[g] > 1.0).mean(), 1)}
        for ax in ['HOXA_all', 'HOXA_ant_3p', 'HOXA_post_5p', 'HOXA_5p_minus_3p', 'HOXB_all', 'HOX_A_minus_B']:
            r, p = stats.spearmanr(expr[g], axes[ax], nan_policy='omit')
            rec[f'rho_{ax}'] = round(float(r), 3)
            rec[f'p_{ax}'] = float(p)
        rows.append(rec)
    return pd.DataFrame(rows), axes

# 1. GSE289786 (n=142 AML)
e289 = load_sym_logcpm(os.path.join(DATA, 'geo', 'GSE289786', 'GSE289786_RJAML_AzaVen_Cohort1_110_Cohort2_32_RawCount.txt.gz'))
r289, ax289 = analyze_lnc_epi(e289, 'GSE289786_AML_n142')

# Assign 4 HOX quadrants in GSE289786 to compare lncRNA & epigenetic profiles directly across quadrants!
q289 = np.where((ax289['HOXA_all']>0)&(ax289['HOXB_all']>0), 'HOXA+HOXB+',
       np.where((ax289['HOXA_all']>0)&(ax289['HOXB_all']<=0), 'HOXA+HOXB-',
       np.where((ax289['HOXA_all']<=0)&(ax289['HOXB_all']>0), 'HOXA-HOXB+', 'HOXA-HOXB-')))
ax289['HOX_quad'] = q289
print('=== GSE289786 (n=142 AML) HOX cis-lncRNAs across 4 HOX Quadrants (median log2CPM) ===')
lnc_pres = [g for g in LNCRNAS if g in e289.columns]
q_lnc = e289[lnc_pres].copy()
q_lnc['HOX_quad'] = q289
print(q_lnc.groupby('HOX_quad').median().round(2).to_string())
print('\n=== GSE289786 Top Correlates of HOXA vs HOXB Asymmetry (HOX_A_minus_B) & 5p-3p Shift ===')
print(r289.sort_values('rho_HOX_A_minus_B', key=abs, ascending=False)[['Gene','Class','rho_HOXA_all','rho_HOXB_all','rho_HOX_A_minus_B','p_HOX_A_minus_B','rho_HOXA_ant_3p','rho_HOXA_post_5p','rho_HOXA_5p_minus_3p']].head(18).to_string(index=False))

# 2. GSE114922 (MDS n=82 vs Healthy n=8 CD34+ RNA-seq)
e114 = load_sym_logcpm(os.path.join(DATA, 'geo', 'GSE114922', 'GSE114922_Count_table.txt.gz'))
m114 = pd.read_csv(os.path.join(RES, 'gse114922_mds_cd34_processed.csv'))
id114 = next((c for c in m114.columns if m114[c].astype(str).isin(e114.index).sum() > 50), None)
r114_df = pd.DataFrame()
if id114:
    m114_idx = m114.drop_duplicates(subset=[id114]).set_index(id114)
    comm114 = e114.index.intersection(m114_idx.index)
    e114_cd34 = e114.loc[comm114]
    m114_cd34 = m114_idx.loc[comm114]
    r114_df, _ = analyze_lnc_epi(e114_cd34, 'GSE114922_MDS_CD34_n90')
    print('\n=== GSE114922 (Healthy n=8 vs MDS n=82 CD34+) HOX cis-lncRNAs & Epigenetic Regulators ===')
    grp_c = next((c for c in m114_cd34.columns if 'disease' in c.lower() or 'group' in c.lower() or 'status' in c.lower() or 'mut' in c.lower()), None)
    if grp_c:
        is_mds = ~m114_cd34[grp_c].astype(str).str.contains('healthy|normal|ctrl|control', case=False)
        for g in [x for x in LNCRNAS + ['KMT2A','MEN1','DOT1L','EZH2','CTCF','DNMT3A','TET2','HLF','MEIS1'] if x in e114_cd34.columns]:
            vm, vh = e114_cd34.loc[is_mds, g], e114_cd34.loc[~is_mds, g]
            if len(vh) >= 3 and len(vm) >= 10:
                _, p = stats.mannwhitneyu(vm, vh)
                if p < 0.15 or g in LNCRNAS:
                    print(f'  {g:12s}: Healthy={vh.median():.2f} -> MDS={vm.median():.2f} (d={vm.median()-vh.median():+.2f}) | p={p:.4g}')

# 3. GSE272173 (14 Paired Pre -> Post AZA MDS CD34+)
e272 = load_sym_logcpm(os.path.join(DATA, 'geo', 'GSE272173', 'GSE272173_count.txt.gz'))
pre_c = sorted([c for c in e272.index if c.endswith('_pre')])
pairs_pre = [c for c in pre_c if c.replace('_pre', '_post') in e272.index]
pairs_post = [c.replace('_pre', '_post') for c in pairs_pre]
print(f'\n=== GSE272173 Paired Pre -> Post AZA (n={len(pairs_pre)}) HOX cis-lncRNAs & Chromatin Factors ===')
aza_epi_rows = []
for g in [x for x in LNCRNAS + EPI_REGS if x in e272.columns]:
    vp, vq = e272.loc[pairs_pre, g].values, e272.loc[pairs_post, g].values
    if np.allclose(vp, vq):
        continue
    _, p = stats.wilcoxon(vq - vp)
    aza_epi_rows.append({'Gene': g, 'Class': 'HOX_lncRNA' if g in LNCRNAS else 'Epigenetic_TF',
                         'Pre_med': round(float(np.median(vp)), 2), 'Post_med': round(float(np.median(vq)), 2),
                         'Delta_med': round(float(np.median(vq - vp)), 2), 'Wilcoxon_p': float(p)})
    if p < 0.08 or g in ['HOTAIRM1','HOTTIP','HOXA-AS2','HOXA-AS3','HOXB-AS3','CTCF','EZH2','KMT2A','MEN1','DOT1L']:
        print(f'  {g:12s}: Pre={np.median(vp):.2f} -> Post={np.median(vq):.2f} (d={np.median(vq-vp):+.2f}) | p={p:.4g}')
pd.DataFrame(aza_epi_rows).to_csv(os.path.join(RES, 'phaseC_gse272173_lncrna_epi_aza.csv'), index=False)

# 4. GSE116256 Single-Cell lncRNA check (HOTAIRM1, HOXA-AS2, HOXB-AS3 across Healthy vs Mal ProMono/Mono!)
sc = pd.read_csv(os.path.join(DATA, 'scrna', 'gse116256_enriched_sc.csv.gz'))
print('\n=== GSE116256 Single-Cell HOX cis-lncRNA Retention in Malignant vs Healthy Myeloid States ===')
ct_map = {'HSC':'HSC','HSC-like':'HSC','Prog':'Prog','Prog-like':'Prog','GMP':'GMP','GMP-like':'GMP',
          'ProMono':'ProMono','ProMono-like':'ProMono','Mono':'Mono','Mono-like':'Mono','cDC':'cDC','cDC-like':'cDC'}
sc['LineageState'] = sc['CellType'].map(ct_map)
for lnc in [g for g in ['HOTAIRM1','HOTTIP','HOXA-AS2','HOXA-AS3','HOXB-AS3'] if g in sc.columns]:
    print(f'  [{lnc}]')
    for st in ['HSC','Prog','GMP','ProMono','Mono','cDC']:
        vh = sc[(sc['IsHealthy']) & (sc['LineageState']==st)][lnc]
        vm = sc[(~sc['IsHealthy']) & (sc['PredictionRefined']=='malignant') & (sc['LineageState']==st)][lnc]
        if len(vh) >= 10 and len(vm) >= 10:
            _, p = stats.mannwhitneyu(vm, vh)
            print(f'    {st:8s}: Healthy={100*(vh>0).mean():4.1f}% (mean={vh.mean():.3f}) vs AML_Mal={100*(vm>0).mean():4.1f}% (mean={vm.mean():.3f}) | p={p:.3g}')

all_lnc = pd.concat([r289, r114_df], ignore_index=True)
all_lnc.to_csv(os.path.join(RES, 'phaseC_lncrna_epigenetic_correlations.csv'), index=False)
print('\nSaved phaseC_lncrna_epigenetic_correlations.csv and phaseC_gse272173_lncrna_epi_aza.csv')
