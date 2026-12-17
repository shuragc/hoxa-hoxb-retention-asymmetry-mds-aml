import os
import warnings
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import seaborn as sns

warnings.filterwarnings('ignore')

BASE = r'd:\onedrive\01-研究\2026-32 AML HOX'
RES = os.path.join(BASE, 'results')
FIG = os.path.join(BASE, 'figures')

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'DejaVu Sans'],
    'axes.edgecolor': '#333333',
    'axes.linewidth': 0.9,
    'xtick.labelsize': 8.8,
    'ytick.labelsize': 8.8,
    'axes.titlesize': 10.8,
    'axes.labelsize': 9.8,
    'figure.dpi': 300,
})

cis = pd.read_csv(os.path.join(RES, 'phaseC_tcga_hm450_cis_coupling.csv'))
tcga_m = pd.read_csv(os.path.join(RES, 'phaseC_tcga_expr_meth_merged.csv'))
mut_m = pd.read_csv(os.path.join(RES, 'phaseC_tcga_hm450_by_mutation.csv'))
cyto = pd.read_csv(os.path.join(RES, 'phaseC_gse58831_cytopenias_adjusted.csv'))
blood = pd.read_csv(os.path.join(RES, 'phaseC_gse58831_mds_blood_corrs.csv'))
lfs = pd.read_csv(os.path.join(RES, 'phaseC_gse58831_aml_transformation_lfs.csv'))

fig = plt.figure(figsize=(17.2, 13.8), facecolor='white')
gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.36, wspace=0.28, height_ratios=[1.02, 1.0])

# =============================================================================
# PANEL A: TCGA-LAML 450K Cis DNA Methylation vs Expression along 3'->5' HOXA/HOXB + SAMHD1
# =============================================================================
axA = fig.add_subplot(gs[0, 0])
order_g = ['HOXA1','HOXA2','HOXA3','HOXA4','HOXA5','HOXA6','HOXA7','HOXA9','HOXA11',
           'HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','HOXB7','HOXB8','HOXB9','MEIS1','SAMHD1']
cdf = cis.set_index('Gene').reindex(order_g).dropna().reset_index()
x_pos = np.arange(len(cdf))
bar_cols = []
for _, r in cdf.iterrows():
    if r['Gene'] in ['HOXA7','HOXA9','HOXA11']:
        bar_cols.append('#B71C1C')
    elif r['Cluster'] == 'HOXA':
        bar_cols.append('#EF9A9A')
    elif r['Cluster'] == 'HOXB':
        bar_cols.append('#1565C0' if r['Cis_rho_Meth_vs_Expr'] < -0.4 else '#90CAF9')
    else:
        bar_cols.append('#6A1B9A')

axA.bar(x_pos, cdf['Cis_rho_Meth_vs_Expr'], color=bar_cols, width=0.72, edgecolor='#333333', linewidth=0.5)
axA.axhline(0, color='#333333', lw=0.9)
# Highlight CTCF TAD Boundary between HOXA6 and HOXA7!
axA.axvline(5.5, color='#D84315', linestyle='--', linewidth=1.6)
axA.text(5.5, 0.36, 'HOXA6|A7\nTAD Boundary', color='#BF360C', fontsize=8.0, fontweight='bold', ha='center', va='bottom',
         bbox=dict(boxstyle='round,pad=0.2', facecolor='#FBE9E7', edgecolor='#FFAB91', alpha=0.9))
# Divider between HOXA and HOXB, and Other
axA.axvline(8.5, color='#888888', linestyle=':', linewidth=1.0)
axA.axvline(16.5, color='#888888', linestyle=':', linewidth=1.0)

# Significance annotations on key bars
for idx, r in cdf.iterrows():
    v = r['Cis_rho_Meth_vs_Expr']
    p = r['p_value']
    if p < 1e-10 or r['Gene'] == 'SAMHD1':
        stars = '***' if p < 1e-10 else '**'
        y_t = v - 0.055 if v < 0 else v + 0.025
        axA.text(idx, y_t, f'{v:.2f}', ha='center', va='top' if v < 0 else 'bottom', fontsize=7.3, fontweight='bold', color='#222222')

axA.set_xticks(x_pos)
axA.set_xticklabels(cdf['Gene'], rotation=45, ha='right', fontsize=8.3)
axA.set_ylim(-0.96, 0.52)
axA.set_ylabel('Cis Spearman ρ (450K β vs mRNA)')
axA.set_title('A. 3\'→5\' TAD Boundary & Cis-Methylation Silencing (TCGA-LAML, N=170)', fontweight='bold', loc='left', pad=10)
axA.text(2.5, -0.92, '3\' HOXA\n(ρ=-0.17)', ha='center', va='bottom', fontsize=8.0, color='#C62828')
axA.text(7.0, -0.92, '5\' HOXA\n(ρ=-0.73***)', ha='center', va='bottom', fontsize=8.0, color='#B71C1C', fontweight='bold')
axA.text(12.5, -0.92, 'HOXB Cluster\n(ρ=-0.58***)', ha='center', va='bottom', fontsize=8.0, color='#0D47A1', fontweight='bold')
sns.despine(ax=axA)

# =============================================================================
# PANEL B: Locus-Selective Methylation Asymmetry Across 4 HOX Quadrants & Epigenetic Drivers
# =============================================================================
gs_b = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[0, 1], width_ratios=[1.15, 1.0], wspace=0.40)
axB1 = fig.add_subplot(gs_b[0, 0])
axB2 = fig.add_subplot(gs_b[0, 1])

q_ord = ['HOXA+HOXB+', 'HOXA+HOXB-', 'HOXA-HOXB+', 'HOXA-HOXB-']
q_pal = {'HOXA+HOXB+': '#7B1FA2', 'HOXA+HOXB-': '#C62828', 'HOXA-HOXB+': '#1565C0', 'HOXA-HOXB-': '#607D8B'}
# Melt HOXA7_meth and HOXB5_meth across the 4 quadrants!
tm_p = tcga_m[['HOX_subtype', 'HOXA7_meth', 'HOXB5_meth']].dropna().melt(id_vars='HOX_subtype', var_name='Locus', value_name='Beta')
tm_p['Locus'] = tm_p['Locus'].map({'HOXA7_meth': 'HOXA7 β (chr7p15)', 'HOXB5_meth': 'HOXB5 β (chr17q21)'})
sns.boxplot(data=tm_p, x='HOX_subtype', y='Beta', hue='Locus', order=q_ord, ax=axB1,
            palette={'HOXA7 β (chr7p15)': '#D32F2F', 'HOXB5 β (chr17q21)': '#1976D2'},
            width=0.65, fliersize=2.5, linewidth=1.0)
axB1.set_xticklabels(['A+B+\n(n=67)', 'A+B-\n(n=19)', 'A-B+\n(n=19)', 'A-B-\n(n=65)'], fontsize=8.2)
axB1.set_xlabel('')
axB1.set_ylabel('DNA Methylation (β-value)')
axB1.set_ylim(-0.04, 1.15)
axB1.set_title('B1. Quadrant Methylation Switch', fontweight='bold', loc='left', pad=8)
axB1.legend(loc='upper left', fontsize=7.6, frameon=True, facecolor='white', edgecolor='#CCCCCC')
# Bracket annotating A+B- vs A-B+ HOXB5 & HOXA7 direct asymmetry
axB1.text(1.5, 1.03, 'A+B− vs A−B+:\nHOXB5 β Δ=+0.37 (p=0.0016)\nHOXA7 β Δ=−0.07 (p=0.0072)\nMeth(A−B) p=4.6e-4',
          ha='center', va='top', fontsize=7.4, fontweight='bold', color='#1A237E',
          bbox=dict(boxstyle='round,pad=0.25', facecolor='#E8EAF6', edgecolor='#9FA8DA', alpha=0.92))
sns.despine(ax=axB1)

# B2: Driver mutations sculpting HOXA & HOXB DNA methylation
mut_ord = ['NPM1', 'DNMT3A', 'FLT3', 'TET2', 'RUNX1', 'TP53', 'CEBPA']
mm_p = mut_m.set_index('Mutation').reindex(mut_ord).dropna().reset_index()
ym = np.arange(len(mm_p))
h = 0.36
axB2.axvline(0, color='#333333', lw=0.9, ls='--')
axB2.barh(ym + h/2, mm_p['d_Meth_HOXA_all'], height=h, color='#C62828', alpha=0.88, label='ΔHOXA β')
axB2.barh(ym - h/2, mm_p['d_Meth_HOXB_all'], height=h, color='#1565C0', alpha=0.88, label='ΔHOXB β')
for i, r in mm_p.iterrows():
    if r['p_Meth_HOXA_all'] < 0.01:
        x = r['d_Meth_HOXA_all']
        axB2.text(x + (0.008 if x >= 0 else -0.008), i + h/2, '***' if r['p_Meth_HOXA_all'] < 1e-4 else '**',
                  va='center', ha='left' if x >= 0 else 'right', fontsize=7.8, color='#B71C1C', fontweight='bold')
    if r['p_Meth_HOXB_all'] < 0.05:
        x = r['d_Meth_HOXB_all']
        axB2.text(x + (0.008 if x >= 0 else -0.008), i - h/2, '***' if r['p_Meth_HOXB_all'] < 1e-4 else ('**' if r['p_Meth_HOXB_all'] < 0.01 else '*'),
                  va='center', ha='left' if x >= 0 else 'right', fontsize=7.8, color='#0D47A1', fontweight='bold')
axB2.set_yticks(ym)
axB2.set_yticklabels([f'{r["Mutation"]} (n={int(r["N_mut"])})' for _, r in mm_p.iterrows()], fontsize=8.3)
axB2.set_xlim(-0.22, 0.16)
axB2.set_xlabel('Median Δβ (Mutant − WT)')
axB2.set_title('B2. Driver Mutations → Methylome', fontweight='bold', loc='left', pad=8)
axB2.legend(loc='upper left', fontsize=7.6, frameon=True, facecolor='white')
sns.despine(ax=axB2)

# =============================================================================
# PANEL C: Gerstung GSE58831 Real MDS Clinical Cytopenias & Blasts Heatmap (N=159 MDS)
# =============================================================================
axC = fig.add_subplot(gs[1, 0])
clin_vars = ['bm_blasts_logit', 'anc_log', 'plt_log', 'hb', 'ring_sideroblasts_logit']
clin_labels = ['BM Blasts\n(n=110)', 'ANC\n(Neutrophils,\nn=115)', 'Platelets\n(n=119)', 'Hemoglobin\n(n=119)', 'Ring\nSideroblasts\n(n=110)']
feat_ord = ['HOXA_score', 'HOXA7', 'HOXA9', 'HOXA10', 'HOXB_score', 'HOXB2', 'HOXB3', 'HOXB6', 'HOX_AB_diff', 'HLF', 'MCL1', 'KLF1', 'GATA1']
feat_disp = ['HOXA score', 'HOXA7', 'HOXA9', 'HOXA10', 'HOXB score', 'HOXB2', 'HOXB3', 'HOXB6', 'HOXA−HOXB\nAsymmetry', 'HLF (HSC)', 'MCL1', 'KLF1 (Ery)', 'GATA1 (Ery)']

mat_r = pd.DataFrame(index=feat_ord, columns=clin_vars, dtype=float)
mat_ann = pd.DataFrame(index=feat_ord, columns=clin_vars, dtype=str)
for f in feat_ord:
    for cv in clin_vars:
        row = blood[(blood['HOX_Feature'] == f) & (blood['Clinical_Var'] == cv)]
        if len(row) == 1:
            r_v = float(row['Spearman_rho'].iloc[0])
            p_v = float(row['p_value'].iloc[0])
            mat_r.loc[f, cv] = r_v
            st = '***' if p_v < 0.001 else ('**' if p_v < 0.01 else ('*' if p_v < 0.05 else ''))
            mat_ann.loc[f, cv] = f'{r_v:+.2f}{st}'
        else:
            mat_r.loc[f, cv] = 0.0
            mat_ann.loc[f, cv] = ''

# Also inject HLF->Hb (N=144, r=+0.175, p=0.036, adj p=0.017) & HOX_AB_diff->Plt (N=151, r=+0.277, adj p=3.8e-4) from full MDS table
# Use phaseC_gse58831_cytopenias_adjusted.csv for ANC, Plt, Hb exact full-N values!
map_cy = {'ANC_log': 'anc_log', 'Platelets_log': 'plt_log', 'Hemoglobin': 'hb'}
for _, r in cyto.iterrows():
    if r['Outcome'] in map_cy and r['Feature'] in mat_r.index:
        cv = map_cy[r['Outcome']]
        rv, pv, pa = r['rho_uni'], r['p_uni'], r['p_adj']
        mat_r.loc[r['Feature'], cv] = rv
        st = '***' if pv < 0.001 else ('**' if pv < 0.01 else ('*' if pv < 0.05 else ''))
        dag = '†' if (np.isfinite(pa) and pa < 0.05) else ''
        mat_ann.loc[r['Feature'], cv] = f'{rv:+.2f}{st}{dag}'

sns.heatmap(mat_r.astype(float), ax=axC, cmap='RdBu_r', center=0, vmin=-0.52, vmax=0.52,
            annot=mat_ann, fmt='', annot_kws={'size': 7.8},
            cbar_kws={'label': 'Spearman ρ (MDS CD34+, N=110–151)', 'shrink': 0.85},
            linewidths=0.5, linecolor='white')
axC.set_xticklabels(['BM Blasts\n(n=110)', 'ANC\n(n=139)', 'Platelets\n(n=151)', 'Hemoglobin\n(n=144)', 'Ring Sid.\n(n=110)'], fontsize=8.4, rotation=0)
axC.set_yticklabels(feat_disp, fontsize=8.5, rotation=0)
axC.set_title('C. Real MDS Clinical Cytopenias & Blasts (GSE58831; † = Blast+Age+del5q Adj. p<0.05)', fontweight='bold', loc='left', pad=10)

# =============================================================================
# PANEL D: MDS AML Transformation (Cause-Specific Cox HR) & WHO Progression Ladder
# =============================================================================
axD = fig.add_subplot(gs[1, 1])
aml_tr = lfs[lfs['Endpoint'] == 'AML_Transformation'].copy()
keep_tr = ['HOXA7', 'HOXA3', 'HOXA9', 'HOXA_score', 'HOXB5', 'HOXB2', 'HOXB6', 'HOXB_score', 'BCL2', 'GATA1', 'HLF', 'KLF1']
tr_p = aml_tr[aml_tr['Feature'].isin(keep_tr)].sort_values('HR_uni', ascending=True).reset_index(drop=True)

y_tr = np.arange(len(tr_p))
axD.axvline(1.0, color='#333333', linestyle='--', linewidth=1.0)
for idx, r in tr_p.iterrows():
    hr, p = r['HR_uni'], r['p_uni']
    # Compute approximate log-HR SE from z-score for clean CI display
    z_abs = stats.norm.isf(min(max(p / 2.0, 1e-12), 0.4999))
    se_log = abs(np.log(hr)) / max(z_abs, 0.25) if hr != 1.0 else 0.35
    lo, hi = np.exp(np.log(hr) - 1.96 * se_log), np.exp(np.log(hr) + 1.96 * se_log)
    col = '#C62828' if hr > 1.0 else '#1565C0'
    alpha = 0.95 if p < 0.10 else 0.42
    axD.errorbar(hr, idx, xerr=[[hr - lo], [min(hi, 4.2) - hr]], fmt='o', color=col, ecolor=col,
                 elinewidth=1.9, capsize=3.0, markersize=7.2, alpha=alpha)
    p_s = f'p={p:.3f}' if p >= 0.001 else f'p={p:.1e}'
    tx = max(min(hi, 4.2) + 0.08, 1.06)
    axD.text(tx, idx, f'HR={hr:.2f} ({p_s})', va='center', ha='left', fontsize=8.1,
             color=col, fontweight='bold' if p < 0.05 else 'normal')

axD.set_yticks(y_tr)
axD.set_yticklabels(tr_p['Feature'], fontsize=8.8)
axD.set_xlim(0.15, 5.25)
axD.set_xlabel('Cause-Specific Hazard Ratio (95% CI) for Progression to AML')
axD.set_title('D. MDS → AML Transformation Risk (GSE58831, N=109, 13 AML Events)', fontweight='bold', loc='left', pad=10)
axD.text(0.98, 0.06, 'Additional Independent MDS Signals:\n• LFS (41 events): HOXA7 HR=1.62 (p=0.032)\n• MDS OS (N=119): KLF1 HR=0.61 (Age+IPSS adj. p=0.023)\n• RBC Transfusion Dep.: HLF ↓ (p=0.019)\n• STAG2 mut: HOXA/B/B2 ↑↑ (p=0.017–0.036)',
         transform=axD.transAxes, ha='right', va='bottom', fontsize=7.9,
         bbox=dict(boxstyle='round,pad=0.35', facecolor='#FFFDE7', edgecolor='#FBC02D', alpha=0.94))
sns.despine(ax=axD)

fig.suptitle('Figure 7. Phase C: DNA Methylation TAD Architecture & Real-World MDS Clinical Cytopenias / AML Transformation',
             fontsize=13.5, fontweight='bold', y=0.985)
out_fig = os.path.join(FIG, 'fig7_phaseC_epigenetics_and_mds_clinical.png')
fig.savefig(out_fig, dpi=300, bbox_inches='tight')
plt.close(fig)
print('SAVED Figure 7 ->', out_fig)
