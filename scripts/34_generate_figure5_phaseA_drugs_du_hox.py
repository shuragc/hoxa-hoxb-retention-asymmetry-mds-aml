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
os.makedirs(FIG, exist_ok=True)

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'DejaVu Sans'],
    'axes.edgecolor': '#333333',
    'axes.linewidth': 0.9,
    'xtick.labelsize': 9,
    'ytick.labelsize': 9,
    'axes.titlesize': 11,
    'axes.labelsize': 10,
    'figure.dpi': 300,
})

dscan = pd.read_csv(os.path.join(RES, 'phaseA_beataml2_drug_scan_all.csv'))
mv_drug = pd.read_csv(os.path.join(RES, 'phaseA_drug_multivariable_independence.csv'))
sub_ven = pd.read_csv(os.path.join(RES, 'phaseA_venetoclax_du_hox_subgroups.csv'))
g289 = pd.read_csv(os.path.join(RES, 'phaseA_gse289786_du_hox_scores.csv'))

fig = plt.figure(figsize=(17.2, 13.8), facecolor='white')
gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.35, wspace=0.28, height_ratios=[1.05, 1.0])

# =============================================================================
# PANEL A: Unbiased 149-Drug Volcano (DU-HOX vs Prim-HOX inside HOX-high AML)
# =============================================================================
axA = fig.add_subplot(gs[0, 0])
vdf = dscan.dropna(subset=['dAUC_DU_vs_PrimHOX', 'p_DU_vs_PrimHOX']).copy()
vdf['neglog10p'] = -np.log10(np.maximum(vdf['p_DU_vs_PrimHOX'], 1e-12))

colors = np.where((vdf['q_DU_vs_PrimHOX'] < 0.05) & (vdf['dAUC_DU_vs_PrimHOX'] > 0), '#C62828',
         np.where((vdf['q_DU_vs_PrimHOX'] < 0.05) & (vdf['dAUC_DU_vs_PrimHOX'] < 0), '#00695C', '#B0BEC5'))
sizes = np.where(vdf['q_DU_vs_PrimHOX'] < 0.05, 58, 22)

axA.scatter(vdf['dAUC_DU_vs_PrimHOX'], vdf['neglog10p'], c=colors, s=sizes, alpha=0.85, edgecolors='white', linewidths=0.4)
axA.axvline(0, color='#555555', linestyle='--', linewidth=0.9, alpha=0.7)
q05_p = vdf[vdf['q_DU_vs_PrimHOX'] < 0.05]['p_DU_vs_PrimHOX'].max()
if np.isfinite(q05_p):
    axA.axhline(-np.log10(q05_p), color='#777777', linestyle=':', linewidth=1.0)
    axA.text(104, -np.log10(q05_p) + 0.10, 'BH-FDR q = 0.05', fontsize=8, color='#555555', ha='right')

label_specs = {
    'Venetoclax': ('Venetoclax\n(BCL-2i, q=2.0e-5)', (-14, -22), 'right'),
    'Panobinostat': ('Panobinostat (HDACi)', (-6, 18), 'left'),
    'Selumetinib (AZD6244)': ('Selumetinib (MEKi)', (16, 20), 'left'),
    'Idelalisib': ('Idelalisib (PI3Kδi)', (14, 6), 'left'),
    'SNS-032 (BMS-387032)': ('SNS-032 (CDK9i)', (-18, 4), 'right'),
    'AT7519': ('AT7519 (CDK9i)', (14, -4), 'left'),
    'Rapamycin': ('Rapamycin (mTORi)', (-12, -10), 'right'),
    'OTX-015': ('OTX-015 (BETi)', (14, -10), 'left'),
    'Dasatinib': ('Dasatinib (SRC/ABLi)', (-8, 12), 'left'),
    'Trametinib (GSK1120212)': ('Trametinib (MEKi)', (-10, -16), 'right'),
    'Flavopiridol': ('Flavopiridol (CDK9i)', (12, -18), 'left'),
    'NF-kB Activation Inhibitor': ('NF-κBi', (8, 4), 'left'),
}
for dname, (lbl, offs, ha) in label_specs.items():
    row = vdf[vdf['Drug'] == dname]
    if len(row) == 1:
        x, y = float(row['dAUC_DU_vs_PrimHOX'].iloc[0]), float(row['neglog10p'].iloc[0])
        col = '#B71C1C' if x > 0 else '#004D40'
        axA.annotate(lbl, (x, y), xytext=offs, textcoords='offset points',
                     fontsize=8.0, fontweight='bold' if dname in ['Venetoclax','Panobinostat','Selumetinib (AZD6244)','SNS-032 (BMS-387032)'] else 'normal',
                     color=col, ha=ha,
                     arrowprops=dict(arrowstyle='-', color='#777777', lw=0.65, shrinkA=0, shrinkB=3))

axA.set_xlim(-76, 108)
axA.set_ylim(-0.1, 8.1)
axA.set_xlabel('Median ΔAUC (DU-HOX [HOX+ Mono] − Prim-HOX [HOX+ Prim])')
axA.set_ylabel('-log10 (Mann-Whitney p)')
axA.set_title('A. Unbiased 149-Drug Vulnerability Screen in HOX-High AML (BeatAML 2.0)', fontweight='bold', loc='left', pad=10)
axA.text(-73, 7.85, '← Selective DU-HOX Sensitivity\n    (HDACi / MEKi / CDK9i / PI3K-mTORi / BETi)', fontsize=8.3, color='#004D40', fontweight='bold', va='top')
axA.text(104, 7.85, 'DU-HOX Resistance →\n(BCL-2i Venetoclax)', fontsize=8.3, color='#B71C1C', fontweight='bold', ha='right', va='top')
sns.despine(ax=axA)

# =============================================================================
# PANEL B: Multivariable Independence Forest Plot (Adjusted for 13 Driver Mutations + ELN!)
# =============================================================================
axB = fig.add_subplot(gs[0, 1])
mv_hox = mv_drug[mv_drug['Scope'] == 'HOX_high_only (DU vs Prim)'].copy()
keep_mv = ['Venetoclax', 'Cytarabine', 'Panobinostat', 'Selumetinib (AZD6244)', 'Flavopiridol',
           'Dasatinib', 'AT7519', 'Idelalisib', 'SNS-032 (BMS-387032)', 'Trametinib (GSK1120212)']
mv_plot = mv_hox[mv_hox['Drug'].isin(keep_mv)].sort_values('Beta_adj', ascending=True).reset_index(drop=True)
short_names = {
    'Selumetinib (AZD6244)': 'Selumetinib (MEKi)',
    'Trametinib (GSK1120212)': 'Trametinib (MEKi)',
    'SNS-032 (BMS-387032)': 'SNS-032 (CDK9i)',
    'Panobinostat': 'Panobinostat (HDACi)',
    'Flavopiridol': 'Flavopiridol (CDK9i)',
    'AT7519': 'AT7519 (CDK9i)',
    'Dasatinib': 'Dasatinib (SRC/ABLi)',
    'Idelalisib': 'Idelalisib (PI3Kδi)',
    'Venetoclax': 'Venetoclax (BCL-2i)',
    'Cytarabine': 'Cytarabine (Chemo)',
}
y_pos = np.arange(len(mv_plot))
axB.axvline(0, color='#444444', linestyle='--', linewidth=1.0)
for idx, r in mv_plot.iterrows():
    b, se, p = r['Beta_adj'], r['SE'], r['p_adj']
    col = '#C62828' if b > 0 else '#00695C'
    alpha = 0.95 if p < 0.05 else 0.45
    axB.errorbar(b, idx, xerr=1.96 * se, fmt='o', color=col, ecolor=col, elinewidth=2.0, capsize=3.5, markersize=7.5, alpha=alpha)
    p_str = f'p={p:.1e}' if p < 0.001 else f'p={p:.3f}'
    if b > 40:
        txt_x, ha = b - 1.96 * se - 3.0, 'right'
    elif b < -40:
        txt_x, ha = b + 1.96 * se + 3.0, 'left'
    elif b >= 0:
        txt_x, ha = b + 1.96 * se + 3.0, 'left'
    else:
        txt_x, ha = b - 1.96 * se - 3.0, 'right'
    axB.text(txt_x, idx, f'{b:+.1f} ({p_str})', va='center', ha=ha, fontsize=8.3, color=col, fontweight='bold' if p < 0.01 else 'normal')

axB.set_yticks(y_pos)
axB.set_yticklabels([short_names.get(d, d) for d in mv_plot['Drug']], fontsize=9.2)
axB.set_xlim(-86, 94)
axB.set_xlabel('Adjusted ΔAUC (95% CI): DU-HOX vs Prim-HOX\n[Controlled for 13 Driver Mutations + ELN2017 Adverse]')
axB.set_title('B. Mutation-Independent Drug Effects in HOX-High AML (Multivariable OLS)', fontweight='bold', loc='left', pad=10)
sns.despine(ax=axB)

# =============================================================================
# PANEL C: Venetoclax DU-HOX vs Prim-HOX Across Every Genetic Subgroup (Dumbbell Plot!)
# =============================================================================
axC = fig.add_subplot(gs[1, 0])
sg_order = [
    'All HOX-high AML', 'NPM1-mut HOX-high', 'NPM1-WT HOX-high',
    'RAS/PTPN11-WT HOX-high', 'IDH1/2-WT HOX-high', 'FLT3-mut HOX-high',
    'FLT3-WT HOX-high', 'AML-MRC / Prior-MDS HOX-high'
]
sv = sub_ven.set_index('Subgroup').reindex(sg_order).dropna().reset_index()
y_sg = np.arange(len(sv))[::-1]

for i, (_, r) in enumerate(sv.iterrows()):
    yy = y_sg[i]
    v_pr, v_du, p = r['Med_Prim'], r['Med_DU'], r['MW_p']
    axC.plot([v_pr, v_du], [yy, yy], color='#90A4AE' if p >= 0.05 else '#455A64', lw=2.4, zorder=1)
    axC.scatter(v_pr, yy, color='#1565C0', s=85, zorder=3, label='Prim-HOX (HOX+ Prim)' if i == 0 else '')
    axC.scatter(v_du, yy, color='#C62828', s=85, zorder=3, label='DU-HOX (HOX+ Mono)' if i == 0 else '')
    p_lbl = f'p={p:.1e}' if p < 0.001 else (f'p={p:.3f}' if p < 0.05 else 'NS')
    axC.text(max(v_pr, v_du) + 6, yy, f'Δ={r["Delta_AUC"]:+.0f} ({p_lbl})', va='center', ha='left',
             fontsize=8.3, color='#B71C1C' if p < 0.05 else '#666666', fontweight='bold' if p < 0.001 else 'normal')

axC.set_yticks(y_sg)
axC.set_yticklabels([f'{r["Subgroup"].replace(" HOX-high","")}\n(n={int(r["N_Prim"])} vs {int(r["N_DU"])})' for _, r in sv.iterrows()], fontsize=8.8)
axC.set_xlim(35, 285)
axC.set_xlabel('Ex Vivo Venetoclax AUC (Higher = More Resistant)')
axC.set_title('C. Venetoclax Resistance Split (DU-HOX vs Prim-HOX) Across Genotypes', fontweight='bold', loc='left', pad=10)
axC.legend(loc='lower right', frameon=True, facecolor='white', edgecolor='#CCCCCC', fontsize=8.8)
sns.despine(ax=axC)

# =============================================================================
# PANEL D: 4 HOX Quadrants × Targeted Drug Classes Heatmap + GSE289786 Validation Inset
# =============================================================================
gs_d = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1, 1], width_ratios=[1.35, 1.0], wspace=0.68)
axD1 = fig.add_subplot(gs_d[0, 0])
axD2 = fig.add_subplot(gs_d[0, 1])

hm_drugs = [
    ('Venetoclax', 'Venetoclax (BCL-2i)'),
    ('Cytarabine', 'Cytarabine (Chemo)'),
    ('Panobinostat', 'Panobinostat (HDACi)'),
    ('Trametinib (GSK1120212)', 'Trametinib (MEKi)'),
    ('Selumetinib (AZD6244)', 'Selumetinib (MEKi)'),
    ('Flavopiridol', 'Flavopiridol (CDK9i)'),
    ('SNS-032 (BMS-387032)', 'SNS-032 (CDK9i)'),
    ('OTX-015', 'OTX-015 (BETi)'),
    ('JQ1', 'JQ1 (BETi)'),
    ('Sorafenib', 'Sorafenib (FLT3/RTKi)'),
    ('Quizartinib (AC220)', 'Quizartinib (FLT3i)'),
    ('Palbociclib', 'Palbociclib (CDK4/6i)'),
    ('Dasatinib', 'Dasatinib (SRC/ABLi)'),
]
hm_rows = []
hm_labels = []
for raw_d, disp_d in hm_drugs:
    r = dscan[dscan['Drug'] == raw_d]
    if len(r) == 1:
        hm_rows.append([r['Med_AUC_A+B+'].iloc[0], r['Med_AUC_A+B-'].iloc[0], r['Med_AUC_A-B+'].iloc[0], r['Med_AUC_A-B-'].iloc[0]])
        hm_labels.append(disp_d)
hm_mat = pd.DataFrame(hm_rows, index=hm_labels, columns=['A+B+', 'A+B-', 'A-B+', 'A-B-'])
hm_z = hm_mat.sub(hm_mat.mean(axis=1), axis=0).div(hm_mat.std(axis=1), axis=0)

sns.heatmap(hm_z, ax=axD1, cmap='RdBu_r', center=0, vmin=-1.5, vmax=1.5,
            annot=hm_mat.round(0).astype(int), fmt='d', annot_kws={'size': 7.8},
            cbar_kws={'label': 'Row Z (Blue=Sens.)', 'shrink': 0.72, 'pad': 0.04},
            linewidths=0.5, linecolor='white')
axD1.set_title('D1. Quadrant Drug AUC Map', fontweight='bold', loc='left', pad=8)
axD1.set_xticklabels(['A+B+\nNPM1', 'A+B-\nKMT2A\n/TP53', 'A-B+\nMDS', 'A-B-\nCBF'], fontsize=7.8, rotation=0)
axD1.set_yticklabels(axD1.get_yticklabels(), fontsize=8.0)

# Panel D2: Independent GSE289786 (n=142 Aza+Ven AML) validation of scRNA DU-HOX vs HMA_Ven_Escape!
x289 = g289['DU_minus_Prim_sc30']
y289 = g289['HMA_Ven_Escape']
valid289 = x289.notna() & y289.notna()
r289, p289 = stats.spearmanr(x289[valid289], y289[valid289])
axD2.scatter(x289[valid289], y289[valid289], c=g289.loc[valid289, 'CDA'], cmap='viridis', s=32, alpha=0.85, edgecolors='white', lw=0.3)
# Regression trendline
m_fit, b_fit = np.polyfit(x289[valid289], y289[valid289], 1)
xs = np.linspace(x289[valid289].min(), x289[valid289].max(), 50)
axD2.plot(xs, m_fit * xs + b_fit, color='#C62828', lw=2.0)
axD2.text(0.05, 0.94, f'GSE289786 (n=142 Aza+Ven)\nSpearman ρ = +{r289:.3f}\np = {p289:.1e}\n(Bulk HOXA ρ = -0.196)',
          transform=axD2.transAxes, va='top', fontsize=8.2, fontweight='bold',
          bbox=dict(boxstyle='round,pad=0.35', facecolor='#FFF8E1', edgecolor='#FFB300', alpha=0.9))
axD2.set_xlabel('scRNA DU-HOX − Prim-HOX Score')
axD2.set_ylabel('HMA/Ven Escape Axis\n(MCL1−BCL2 + CDA + SAMHD1 − UCK2)')
axD2.set_title('D2. External Aza+Ven Validation', fontweight='bold', loc='left', pad=8)
sns.despine(ax=axD2)

fig.suptitle('Figure 5. Phase A: Cell-State-Resolved DU-HOX Bifurcates Venetoclax Resistance & Actionable Drug Vulnerabilities',
             fontsize=13.5, fontweight='bold', y=0.985)
out_fig = os.path.join(FIG, 'fig5_phaseA_drug_vulnerabilities_du_hox.png')
fig.savefig(out_fig, dpi=300, bbox_inches='tight')
plt.close(fig)
print('SAVED Figure 5 ->', out_fig)
