import os
import warnings
import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings('ignore')

BASE = r'd:\onedrive\01-研究\2026-32 AML HOX'
DATA = os.path.join(BASE, 'data')
RES = os.path.join(BASE, 'results')

# Load TCGA-LAML expression + clinical + mutations & HM450 gene-level methylation
tcga = pd.read_csv(os.path.join(RES, 'tcga_laml_processed.csv'))
meth = pd.read_csv(os.path.join(DATA, 'methylation', 'tcga_laml_cbioportal_hm450_gene_betas.csv'), index_col=0)

print(f'TCGA expr: {tcga.shape}, HM450 meth: {meth.shape}')
# Match sample IDs (TCGA-AB-2803-03 -> first 12 or 15 chars)
id_col = next((c for c in tcga.columns if 'sample' in c.lower() or 'patient' in c.lower() or tcga[c].astype(str).str.startswith('TCGA-').sum() > 50), tcga.columns[0])
tcga['_sid15'] = tcga[id_col].astype(str).str.slice(0, 15)
meth['_sid15'] = meth.index.astype(str).str.slice(0, 15)
m = tcga.merge(meth, on='_sid15', how='inner', suffixes=('', '_meth'))
print(f'Matched TCGA-LAML RNA-seq + HM450 Methylation: N = {len(m)} patients!')

# Also fetch DNMT3B/EZH2/TET2/CTCF/HOXA10 expression if not in tcga_laml_processed
# Compute HOXA_meth, HOXB_meth, HOXA_3p_meth (A1-A6), HOXA_5p_meth (A7-A11), Meth_A_minus_B
ha_3p = [g for g in ['HOXA1','HOXA2','HOXA3','HOXA4','HOXA5','HOXA6'] if f'{g}_meth' in m.columns or g in meth.columns]
ha_5p = [g for g in ['HOXA7','HOXA9','HOXA11'] if f'{g}_meth' in m.columns or g in meth.columns]
hb_all = [g for g in ['HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','HOXB7','HOXB8','HOXB9'] if f'{g}_meth' in m.columns or g in meth.columns]

def mcol(g):
    return f'{g}_meth' if f'{g}_meth' in m.columns else g

ha_all = ha_3p + ha_5p
m['Meth_HOXA_all'] = m[[mcol(g) for g in ha_all]].mean(axis=1)
m['Meth_HOXA_3p'] = m[[mcol(g) for g in ha_3p]].mean(axis=1)
m['Meth_HOXA_5p'] = m[[mcol(g) for g in ha_5p]].mean(axis=1)
m['Meth_HOXA_5p_minus_3p'] = m['Meth_HOXA_5p'] - m['Meth_HOXA_3p']
m['Meth_HOXB_all'] = m[[mcol(g) for g in hb_all]].mean(axis=1)
m['Meth_HOXB_3p'] = m[[mcol(g) for g in ['HOXB2','HOXB3','HOXB4','HOXB5','HOXB6']]].mean(axis=1)
m['Meth_HOXB_5p'] = m[[mcol(g) for g in ['HOXB7','HOXB8','HOXB9']]].mean(axis=1)
m['Meth_A_minus_B'] = m['Meth_HOXA_all'] - m['Meth_HOXB_all']

# =============================================================================
# 1. Cis Expression-Methylation Coupling per Gene (HOXA1..11, HOXB2..9, MEIS1, HLF, KLF1, BCL2, MCL1, SAMHD1)
# =============================================================================
print('\n=== 1. TCGA-LAML CIS DNA METHYLATION vs EXPRESSION CORRELATION (N=%d) ===' % len(m))
cis_rows = []
for g in ha_all + hb_all + ['MEIS1','PBX3','HLF','MECOM','KLF1','BCL2','MCL1','SAMHD1']:
    mc = mcol(g)
    ec = g if g in tcga.columns else None
    if mc in m.columns and ec in m.columns:
        valid = m[[mc, ec]].dropna()
        if len(valid) >= 50:
            r, p = stats.spearmanr(valid[mc], valid[ec])
            cis_rows.append({
                'Gene': g, 'Cluster': 'HOXA' if g.startswith('HOXA') else ('HOXB' if g.startswith('HOXB') else 'Other'),
                'N': len(valid), 'Mean_Beta': round(float(valid[mc].mean()), 3),
                'SD_Beta': round(float(valid[mc].std()), 3),
                'Cis_rho_Meth_vs_Expr': round(float(r), 3), 'p_value': float(p)
            })
cis_df = pd.DataFrame(cis_rows)
cis_df.to_csv(os.path.join(RES, 'phaseC_tcga_hm450_cis_coupling.csv'), index=False)
print(cis_df.to_string(index=False))

# =============================================================================
# 2. Cluster-Level & Asymmetry Methylation-Expression Coupling!
# =============================================================================
print('\n=== 2. CLUSTER-LEVEL & ASYMMETRY METHYLATION vs EXPRESSION ===')
pairs = [
    ('Meth_HOXA_all', 'HOXA_score'),
    ('Meth_HOXB_all', 'HOXB_score'),
    ('Meth_A_minus_B', 'HOX_AB_diff'),
    ('Meth_HOXA_3p', 'HOXA_score'),
    ('Meth_HOXA_5p', 'HOXA_score'),
    ('Meth_HOXA_5p_minus_3p', 'HOX_AB_diff'),
]
for mc, ec in pairs:
    valid = m[[mc, ec]].dropna()
    r, p = stats.spearmanr(valid[mc], valid[ec])
    print(f'  {mc:24s} vs {ec:16s} (N={len(valid)}): Spearman rho = {r:+.3f}, p = {p:.3g}')

# =============================================================================
# 3. DNA Methylation Across the 4 HOX Quadrants (HOXA+B+, HOXA+B-, HOXA-B+, HOXA-B-)!
# =============================================================================
print('\n=== 3. DNA METHYLATION BETA BY 4 HOX QUADRANTS (MEDIAN BETA) ===')
q_cols = ['Meth_HOXA_all','Meth_HOXA_3p','Meth_HOXA_5p','Meth_HOXB_all','Meth_HOXB_3p','Meth_HOXB_5p','Meth_A_minus_B'] + [mcol(g) for g in ['HOXA3','HOXA5','HOXA7','HOXA9','HOXB2','HOXB3','HOXB6','MEIS1','HLF']]
q_tbl = m.groupby('HOX_subtype')[q_cols].median().round(3)
q_counts = m['HOX_subtype'].value_counts()
print('Quadrant N:', q_counts.to_dict())
print(q_tbl[['Meth_HOXA_all','Meth_HOXA_3p','Meth_HOXA_5p','Meth_HOXB_all','Meth_A_minus_B', mcol('HOXA7'), mcol('HOXA9'), mcol('HOXB2'), mcol('HOXB6')]].to_string())

# Statistical tests across 4 quadrants & specifically A+B- vs A-B+!
print('\n--- Kruskal-Wallis (4 Quadrants) & Direct Asymmetry Contrast (HOXA+HOXB- vs HOXA-HOXB+) ---')
quad_stat_rows = []
for col in ['Meth_HOXA_all','Meth_HOXA_3p','Meth_HOXA_5p','Meth_HOXB_all','Meth_A_minus_B'] + [mcol(g) for g in ha_all + hb_all]:
    grps = [m[m['HOX_subtype']==q][col].dropna().values for q in ['HOXA+HOXB+','HOXA+HOXB-','HOXA-HOXB+','HOXA-HOXB-']]
    kw_p = stats.kruskal(*grps)[1] if all(len(g)>=3 for g in grps) else np.nan
    v_abn = m[m['HOX_subtype']=='HOXA+HOXB-'][col].dropna()
    v_anb = m[m['HOX_subtype']=='HOXA-HOXB+'][col].dropna()
    p_asym = stats.mannwhitneyu(v_abn, v_anb)[1] if len(v_abn)>=4 and len(v_anb)>=4 else np.nan
    quad_stat_rows.append({
        'Meth_Feature': col.replace('_meth',''),
        'Med_A+B+': round(float(m[m['HOX_subtype']=='HOXA+HOXB+'][col].median()), 3),
        'Med_A+B-': round(float(v_abn.median()), 3),
        'Med_A-B+': round(float(v_anb.median()), 3),
        'Med_A-B-': round(float(m[m['HOX_subtype']=='HOXA-HOXB-'][col].median()), 3),
        'KW_4Quad_p': float(kw_p),
        'Diff_A+B-_vs_A-B+': round(float(v_abn.median() - v_anb.median()), 3),
        'MW_p_A+B-_vs_A-B+': float(p_asym)
    })
qstat_df = pd.DataFrame(quad_stat_rows)
qstat_df.to_csv(os.path.join(RES, 'phaseC_tcga_hm450_by_quadrant.csv'), index=False)
print(qstat_df.to_string(index=False))

# =============================================================================
# 4. Epigenetic Driver Mutations (DNMT3A, IDH1, IDH2, TET2, NPM1, TP53, RUNX1, ASXL1, CEBPA) vs HOXA/HOXB Methylation!
# =============================================================================
print('\n=== 4. DRIVER MUTATIONS vs HOXA / HOXB METHYLATION IN TCGA-LAML ===')
mut_meth_rows = []
for mut in ['MUT_DNMT3A','MUT_IDH1','MUT_IDH2','MUT_TET2','MUT_NPM1','MUT_FLT3','MUT_TP53','MUT_RUNX1','MUT_CEBPA','MUT_WT1']:
    if mut not in m.columns: continue
    m1 = m[m[mut] == 1]
    m0 = m[m[mut] == 0]
    if len(m1) < 5: continue
    rec = {'Mutation': mut.replace('MUT_',''), 'N_mut': len(m1)}
    for mf in ['Meth_HOXA_all','Meth_HOXA_3p','Meth_HOXA_5p','Meth_HOXB_all','Meth_A_minus_B']:
        _, p = stats.mannwhitneyu(m1[mf].dropna(), m0[mf].dropna())
        rec[f'd_{mf}'] = round(float(m1[mf].median() - m0[mf].median()), 3)
        rec[f'p_{mf}'] = float(p)
    mut_meth_rows.append(rec)
mm_df = pd.DataFrame(mut_meth_rows)
mm_df.to_csv(os.path.join(RES, 'phaseC_tcga_hm450_by_mutation.csv'), index=False)
print(mm_df[['Mutation','N_mut','d_Meth_HOXA_all','p_Meth_HOXA_all','d_Meth_HOXB_all','p_Meth_HOXB_all','d_Meth_A_minus_B','p_Meth_A_minus_B']].to_string(index=False))

m.to_csv(os.path.join(RES, 'phaseC_tcga_expr_meth_merged.csv'), index=False)
print('\nSaved all Phase C TCGA-LAML HM450 methylation result tables.')
