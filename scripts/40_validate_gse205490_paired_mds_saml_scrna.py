import os
import gzip
import warnings
import numpy as np
import pandas as pd
from scipy import stats, io as sio, sparse as sp

warnings.filterwarnings('ignore')

BASE = r'd:\onedrive\01-研究\2026-32 AML HOX'
RES = os.path.join(BASE, 'results')
G205_DIR = r'D:\onedrive\03-仓储\09_大件\GSE205490\测序数据'

HOXA_G = ['HOXA1','HOXA2','HOXA3','HOXA4','HOXA5','HOXA6','HOXA7','HOXA9','HOXA10','HOXA11','HOXA13']
HOXB_G = ['HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','HOXB7','HOXB8','HOXB9']
LNC_G = ['HOTAIRM1','HOTTIP','HOXA-AS2','HOXA-AS3','HOXB-AS1','HOXB-AS3']
MARKERS = ['CD34','PROM1','ADGRG1','HLF','MECOM','AVP','CRHBP','GATA2',
           'MPO','ELANE','AZU1','PRTN3','LYZ','CD14','S100A8','S100A9','VCAN','FCN1','CD36','FCGR3A',
           'GATA1','KLF1','HBB','HBA1','GYPA','ITGA2B','PF4',
           'CD3D','CD3E','NKG7','GNLY','CD79A','MS4A1','MZB1','LILRA4','CLEC4C',
           'MEIS1','PBX3','BCL2','MCL1','BCL2L1','CDA','SAMHD1','UCK1','UCK2','EZH2','DNMT3B','KMT2A','MEN1']
TARGET_GENES = sorted(set(HOXA_G + HOXB_G + LNC_G + MARKERS))
TARGET_SET = set(TARGET_GENES)

def load_10x_mtx(prefix, label):
    bc_p = os.path.join(G205_DIR, prefix + '_barcodes.tsv.gz')
    ft_p = os.path.join(G205_DIR, prefix + '_features.tsv.gz')
    mx_p = os.path.join(G205_DIR, prefix + '_matrix.mtx.gz')
    with gzip.open(bc_p, 'rt') as f:
        barcodes = [l.strip().split('\t')[0] for l in f if l.strip()]
    with gzip.open(ft_p, 'rt') as f:
        feats = [l.strip().split('\t') for l in f if l.strip()]
    gene_names = [x[1] if len(x) > 1 else x[0] for x in feats]
    with gzip.open(mx_p, 'rb') as f:
        mat = sio.mmread(f).tocsc()
    # Filter QC: >= 300 UMIs & >= 200 genes
    tot_umi = np.asarray(mat.sum(axis=0)).ravel().astype(np.float64)
    n_genes = np.diff(mat.indptr)
    keep = (tot_umi >= 300) & (n_genes >= 200)
    mat = mat[:, keep]
    barcodes = [b for b, k in zip(barcodes, keep) if k]
    tot_umi = tot_umi[keep]
    n_genes = n_genes[keep]
    denom = np.where(tot_umi > 0, tot_umi, 1.0)

    g2i = {}
    for i, g in enumerate(gene_names):
        if g in TARGET_SET:
            g2i.setdefault(g, []).append(i)

    d = {'Barcode': barcodes, 'Dataset': label, 'TotalUMI': tot_umi, 'NGenes': n_genes}
    for g in TARGET_GENES:
        if g in g2i:
            arr = np.asarray(mat[g2i[g], :].sum(axis=0)).ravel().astype(np.float64)
            d[g] = np.log1p(arr / denom * 10000.0)
        else:
            d[g] = 0.0
    df = pd.DataFrame(d)
    # Check barcode suffix for combined Pt3 (e.g. -1 vs -2!)
    suffs = pd.Series([b.split('-')[-1] if '-' in b else 'none' for b in barcodes]).value_counts().to_dict()
    print(f'Loaded {label}: raw_kept={len(df):,} cells | barcode suffixes={suffs}', flush=True)
    return df

df_p17_mds = load_10x_mtx('GSM6229644_Patient_17_MDS', 'Pt17_MDS')
df_p17_saml = load_10x_mtx('GSM6229645_Patient_17_sAML', 'Pt17_sAML')
df_p3 = load_10x_mtx('GSM6229643_Patient_3_MDS_and_Patient_3_sAML', 'Pt3_combined')

# Split Pt3 if suffixes -1 / -2 correspond to MDS & sAML!
s3 = df_p3['Barcode'].str.split('-').str[-1]
print('Pt3 suffix counts:', s3.value_counts().to_dict())
if set(s3.unique()) >= {'1', '2'}:
    # Check CD34/HOXA/MPO between -1 and -2 to confirm identity (and inspect GSE205490 Table S1 if available!)
    for suf in sorted(s3.unique()):
        sub = df_p3[s3 == suf]
        print(f'  Pt3 suffix -{suf} (n={len(sub):,}): CD34={sub.CD34.mean():.3f}, HOXA9={sub.HOXA9.mean():.3f}, HOXB2={sub.HOXB2.mean():.3f}, MPO={sub.MPO.mean():.3f}, CD14={sub.CD14.mean():.3f}, HBB={sub.HBB.mean():.3f}')
    df_p3['Stage'] = np.where(s3 == '1', 'MDS', 'sAML')
    df_p3['Patient'] = 'Pt3'
else:
    df_p3['Stage'] = 'Combined'
    df_p3['Patient'] = 'Pt3'

df_p17_mds['Stage'], df_p17_mds['Patient'] = 'MDS', 'Pt17'
df_p17_saml['Stage'], df_p17_saml['Patient'] = 'sAML', 'Pt17'

sc = pd.concat([df_p17_mds, df_p17_saml, df_p3], ignore_index=True)

# Assign clean canonical hematologic cell-state annotations using lineage marker scores
sc['s_HSPC'] = sc[['CD34','PROM1','ADGRG1','AVP','CRHBP','HLF','MECOM']].mean(axis=1)
sc['s_GMP'] = sc[['MPO','ELANE','AZU1','PRTN3']].mean(axis=1)
sc['s_Mono'] = sc[['CD14','LYZ','S100A8','S100A9','VCAN','FCN1']].mean(axis=1)
sc['s_Ery'] = sc[['GATA1','KLF1','HBB','HBA1','GYPA']].mean(axis=1)
sc['s_T_NK'] = sc[['CD3D','CD3E','NKG7','GNLY']].mean(axis=1)
sc['s_B'] = sc[['CD79A','MS4A1','MZB1']].mean(axis=1)

# Rule-based clean lineage classification (separating Lymphoid T/NK/B from Myeloid/Erythroid!)
score_mat = sc[['s_HSPC','s_GMP','s_Mono','s_Ery','s_T_NK','s_B']].values
labels_6 = ['HSPC_like', 'GMP_like', 'ProMono_Mono_like', 'Erythroid', 'T_NK', 'B_Plasma']
top_idx = np.argmax(score_mat, axis=1)
top_val = np.max(score_mat, axis=1)
sc['CellState'] = np.where(top_val < 0.15, 'Other_Unassigned', [labels_6[i] for i in top_idx])

sc['HOXA_mean'] = sc[HOXA_G].mean(axis=1)
sc['HOXB_mean'] = sc[HOXB_G].mean(axis=1)
sc['HOXA_pos'] = (sc['HOXA_mean'] > 0).astype(int)
sc['HOXB_pos'] = (sc['HOXB_mean'] > 0).astype(int)
sc['HOXB2_pos'] = (sc['HOXB2'] > 0).astype(int)

print('\nCellState distribution by Patient & Stage:')
print(pd.crosstab([sc['Patient'], sc['Stage']], sc['CellState']).to_string())

# Compare Paired MDS -> sAML within Myeloid/HSPC compartments (HSPC_like, GMP_like, ProMono_Mono_like, Erythroid)
rows = []
print('\n=== GSE205490 PAIRED MDS -> sAML SINGLE-CELL EVOLUTION (Pt17 & Pt3) ===')
for pat in ['Pt17', 'Pt3']:
    print(f'\n--- {pat}: Paired MDS -> sAML ---')
    for st in ['All_Myeloid_HSPC', 'HSPC_like', 'GMP_like', 'ProMono_Mono_like', 'Erythroid']:
        if st == 'All_Myeloid_HSPC':
            sub_p = sc[(sc['Patient'] == pat) & (sc['CellState'].isin(['HSPC_like','GMP_like','ProMono_Mono_like']))]
        else:
            sub_p = sc[(sc['Patient'] == pat) & (sc['CellState'] == st)]
        m_sub = sub_p[sub_p['Stage'] == 'MDS']
        a_sub = sub_p[sub_p['Stage'] == 'sAML']
        if len(m_sub) < 15 or len(a_sub) < 15:
            continue
        _, p_ha = stats.mannwhitneyu(a_sub['HOXA_mean'], m_sub['HOXA_mean'])
        _, p_hb = stats.mannwhitneyu(a_sub['HOXB_mean'], m_sub['HOXB_mean'])
        _, p_b2 = stats.mannwhitneyu(a_sub['HOXB2'], m_sub['HOXB2'])
        _, p_ezh = stats.mannwhitneyu(a_sub['EZH2'], m_sub['EZH2'])
        _, p_mcl = stats.mannwhitneyu(a_sub['MCL1'], m_sub['MCL1'])
        _, p_bcl = stats.mannwhitneyu(a_sub['BCL2'], m_sub['BCL2'])
        _, p_sam = stats.mannwhitneyu(a_sub['SAMHD1'], m_sub['SAMHD1'])
        _, p_cda = stats.mannwhitneyu(a_sub['CDA'], m_sub['CDA'])
        row = {
            'Patient': pat, 'Compartment': st, 'N_MDS': len(m_sub), 'N_sAML': len(a_sub),
            'HOXA_pct_MDS': round(100*m_sub['HOXA_pos'].mean(), 1), 'HOXA_pct_sAML': round(100*a_sub['HOXA_pos'].mean(), 1), 'p_HOXA': float(p_ha),
            'HOXB_pct_MDS': round(100*m_sub['HOXB_pos'].mean(), 1), 'HOXB_pct_sAML': round(100*a_sub['HOXB_pos'].mean(), 1), 'p_HOXB': float(p_hb),
            'HOXA9_MDS': round(float(m_sub['HOXA9'].mean()), 3), 'HOXA9_sAML': round(float(a_sub['HOXA9'].mean()), 3),
            'HOXB2_MDS': round(float(m_sub['HOXB2'].mean()), 3), 'HOXB2_sAML': round(float(a_sub['HOXB2'].mean()), 3), 'p_HOXB2': float(p_b2),
            'HOXB_AS3_MDS': round(float(m_sub['HOXB-AS3'].mean()), 3), 'HOXB_AS3_sAML': round(float(a_sub['HOXB-AS3'].mean()), 3),
            'EZH2_MDS': round(float(m_sub['EZH2'].mean()), 3), 'EZH2_sAML': round(float(a_sub['EZH2'].mean()), 3), 'p_EZH2': float(p_ezh),
            'BCL2_MDS': round(float(m_sub['BCL2'].mean()), 3), 'BCL2_sAML': round(float(a_sub['BCL2'].mean()), 3),
            'MCL1_MDS': round(float(m_sub['MCL1'].mean()), 3), 'MCL1_sAML': round(float(a_sub['MCL1'].mean()), 3),
            'CDA_MDS': round(float(m_sub['CDA'].mean()), 3), 'CDA_sAML': round(float(a_sub['CDA'].mean()), 3),
            'SAMHD1_MDS': round(float(m_sub['SAMHD1'].mean()), 3), 'SAMHD1_sAML': round(float(a_sub['SAMHD1'].mean()), 3),
        }
        rows.append(row)
        print(f"  {st:18s} (n={len(m_sub):4d}->{len(a_sub):4d}): HOXA+ {row['HOXA_pct_MDS']:4.1f}%->{row['HOXA_pct_sAML']:4.1f}% (p={p_ha:.2g}) | HOXB+ {row['HOXB_pct_MDS']:4.1f}%->{row['HOXB_pct_sAML']:4.1f}% (p={p_hb:.2g}) | HOXB2 {row['HOXB2_MDS']:.3f}->{row['HOXB2_sAML']:.3f} | EZH2 {row['EZH2_MDS']:.3f}->{row['EZH2_sAML']:.3f} (p={p_ezh:.2g}) | BCL2 {row['BCL2_MDS']:.3f}->{row['BCL2_sAML']:.3f} | MCL1 {row['MCL1_MDS']:.3f}->{row['MCL1_sAML']:.3f} | CDA {row['CDA_MDS']:.3f}->{row['CDA_sAML']:.3f}")

res_205 = pd.DataFrame(rows)
res_205.to_csv(os.path.join(RES, 'phaseD_gse205490_paired_mds_saml_evolution.csv'), index=False)
print(f'\nTotal GSE205490 QC-passed single cells analyzed: {len(sc):,}')
print('Saved phaseD_gse205490_paired_mds_saml_evolution.csv')
