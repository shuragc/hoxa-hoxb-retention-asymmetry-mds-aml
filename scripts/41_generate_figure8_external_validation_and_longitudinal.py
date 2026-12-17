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

ov = pd.read_csv(os.path.join(RES, 'phaseD_beataml_vs_fimm_drug_concordance.csv'))
fimm = pd.read_csv(os.path.join(RES, 'phaseD_fimm_515drugs_du_hox_named.csv'))
g205 = pd.read_csv(os.path.join(RES, 'phaseD_gse205490_paired_mds_saml_evolution.csv'))
fin = pd.read_csv(os.path.join(RES, 'phaseD_finland_venhma_clinical_stats.csv'))

fig = plt.figure(figsize=(17.6, 14.0), facecolor='white')
gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.36, wspace=0.34, height_ratios=[1.02, 1.04])

# =============================================================================
# PANEL A: Cross-Continental Drug Replication (US BeatAML 2.0 N=471 vs European FIMM N=132, 78 Shared Drugs)
# =============================================================================
axA = fig.add_subplot(gs[0, 0])
x = ov['BA_Sens_rho'].values
y = ov['FIMM_Sens_rho'].values
r_p, p_p = stats.pearsonr(x, y)
r_s, p_s = stats.spearmanr(x, y)

cols_a = np.where((x > 0.12) & (y > 0.12), '#00695C',
         np.where((x < -0.12) & (y < -0.12), '#C62828', '#90A4AE'))
sz_a = np.where((np.abs(x) > 0.18) & (np.abs(y) > 0.12), 62, 28)

axA.axhline(0, color='#666666', ls='--', lw=0.8, alpha=0.7)
axA.axvline(0, color='#666666', ls='--', lw=0.8, alpha=0.7)
axA.scatter(x, y, c=cols_a, s=sz_a, alpha=0.88, edgecolors='white', lw=0.45, zorder=3)

# Regression line
m_f, b_f = np.polyfit(x, y, 1)
xs = np.linspace(x.min() - 0.04, x.max() + 0.04, 50)
axA.plot(xs, m_f * xs + b_f, color='#37474F', lw=1.6, ls='-', alpha=0.75, zorder=2)

# Highlight concordant key drugs cleanly
ann_map = {
    'Venetoclax': ('Venetoclax\n(BCL-2i)', (10, 12), 'left', '#B71C1C'),
    'AT7519': ('AT7519 (CDK9i)', (-8, 8), 'right', '#004D40'),
    'SNS-032': ('SNS-032 (CDK9i)', (8, 8), 'left', '#004D40'),
    'Panobinostat': ('Panobinostat (HDACi)', (-6, -15), 'center', '#004D40'),
    'Dasatinib': ('Dasatinib', (12, 11), 'left', '#004D40'),
    'MK-2206': ('MK-2206 (AKTi)', (-10, 8), 'right', '#004D40'),
    'Birinapant': ('Birinapant (SMACm)', (-10, 6), 'right', '#004D40'),
    'Trametinib': ('Trametinib (MEKi)', (-26, 14), 'right', '#004D40'),
    'Erlotinib': ('Erlotinib', (8, -6), 'left', '#B71C1C'),
}
for dn, (lbl, offs, ha, col) in ann_map.items():
    row = ov[ov['Drug_name'] == dn]
    if len(row) >= 1:
        rx, ry = float(row['BA_Sens_rho'].iloc[0]), float(row['FIMM_Sens_rho'].iloc[0])
        axA.annotate(lbl, (rx, ry), xytext=offs, textcoords='offset points',
                     fontsize=8.0, fontweight='bold' if dn in ['Venetoclax','AT7519','SNS-032','Panobinostat'] else 'normal',
                     color=col, ha=ha,
                     arrowprops=dict(arrowstyle='-', color='#777777', lw=0.6, shrinkA=0, shrinkB=3))

axA.text(0.04, 0.95, f'78 Shared Drugs (US vs Europe)\nPearson r = +{r_p:.3f} (p = {p_p:.1e})\nSpearman r = +{r_s:.3f} (p = {p_s:.1e})',
         transform=axA.transAxes, va='top', fontsize=8.3, fontweight='bold',
         bbox=dict(boxstyle='round,pad=0.32', facecolor='#FFF8E1', edgecolor='#FFB300', alpha=0.93))
axA.text(0.97, 0.04, 'Top-Right: Conserved DU-HOX Sensitivity\nBottom-Left: Conserved DU-HOX Resistance',
         transform=axA.transAxes, ha='right', va='bottom', fontsize=7.6, color='#455A64')
axA.set_xlim(-0.62, 0.48)
axA.set_ylim(-0.38, 0.52)
axA.set_xlabel('BeatAML 2.0 (US, N=471): DU-HOX Sensitivity (−ρ with AUC)')
axA.set_ylabel('FIMM AML (Europe, N=132): DU-HOX Sensitivity (+ρ with sDSS)')
axA.set_title('A. Transatlantic Drug Replication Concordance (BeatAML 2.0 vs FIMM)', fontweight='bold', loc='left', pad=10)
sns.despine(ax=axA)

# =============================================================================
# PANEL B: FIMM 515-Drug Direct Validation (Dual AZA+Ven/Nav Resistance vs Direct MCL-1i/CDK9i/HDACi/BETi Rescue!)
# =============================================================================
axB = fig.add_subplot(gs[0, 1])
sel_fimm = [
    ('Navitoclax', 'Navitoclax (BCL-2/XLi)'),
    ('Venetoclax', 'Venetoclax (BCL-2i)'),
    ('Azacitidine', 'Azacitidine (HMA)'),
    ('Panobinostat', 'Panobinostat (HDACi)'),
    ('AT7519', 'AT7519 (CDK9i)'),
    ('SNS-032', 'SNS-032 (CDK9i)'),
    ('PHA-793887', 'PHA-793887 (CDK9i)'),
    ('Romidepsin', 'Romidepsin (HDACi)'),
    ('Dasatinib', 'Dasatinib (SRC/ABLi)'),
    ('Bortezomib', 'Bortezomib (Proteasome)'),
    ('A-1210477', 'A-1210477 (Direct MCL-1i)'),
    ('JQ1', 'JQ1 (BETi)'),
]
fp_rows = []
for raw_n, disp_n in sel_fimm:
    sub = fimm[fimm['Drug_name'] == raw_n]
    if len(sub) >= 1:
        r = sub.iloc[0]
        fp_rows.append({'Label': disp_n, 'd_sDSS': r['d_sDSS_DU_minus_Prim'], 'p': r['p_DU_vs_Prim'], 'rho': r['rho_DU_HOX_full']})
fp_df = pd.DataFrame(fp_rows).sort_values('d_sDSS', ascending=True).reset_index(drop=True)
yb = np.arange(len(fp_df))
bcols = ['#C62828' if v < 0 else '#00695C' for v in fp_df['d_sDSS']]
axB.axvline(0, color='#333333', lw=0.9, ls='--')
axB.barh(yb, fp_df['d_sDSS'], height=0.66, color=bcols, alpha=0.88, edgecolor='#333333', lw=0.5)
for i, r in fp_df.iterrows():
    v, p = r['d_sDSS'], r['p']
    ps = f'p={p:.1e}' if p < 0.001 else f'p={p:.3f}'
    if v < 0:
        axB.text(v - 0.18, i, f'{v:+.2f} ({ps})', va='center', ha='right', fontsize=7.9, color='#B71C1C', fontweight='bold' if p < 0.05 else 'normal')
    else:
        axB.text(v + 0.18, i, f'{v:+.2f} ({ps})', va='center', ha='left', fontsize=7.9, color='#004D40', fontweight='bold' if p < 0.05 else 'normal')

axB.set_yticks(yb)
axB.set_yticklabels(fp_df['Label'], fontsize=8.4)
axB.set_xlim(-11.0, 9.6)
axB.set_xlabel('Median ΔsDSS (DU-HOX − Prim-HOX)  [← Resistant | Sensitive →]')
axB.set_title('B. FIMM Direct Proof: Dual AZA+BCL-2i Resistance & Direct MCL-1i Rescue', fontweight='bold', loc='left', pad=10)
sns.despine(ax=axB)

# =============================================================================
# PANEL C: GSE205490 Longitudinal Paired MDS -> sAML Single-Cell Evolution (Pt17, n=9,188 paired cells)
# =============================================================================
axC = fig.add_subplot(gs[1, 0])
comps = ['All_Myeloid_HSPC', 'HSPC_like', 'GMP_like', 'ProMono_Mono_like', 'Erythroid']
comp_lbls = ['All Myeloid\n& HSPC\n(3007→3455)', 'HSPC-like\n(107→50)', 'GMP-like\n(446→1086)', 'ProMono/\nMono-like\n(2454→2319)', 'Erythroid\n(75→177)']
gp = g205[g205['Patient'] == 'Pt17'].set_index('Compartment').reindex(comps).reset_index()
xc = np.arange(len(gp))
w = 0.20

axC.bar(xc - 1.5*w, gp['HOXA_pct_MDS'], width=w, color='#EF9A9A', edgecolor='#C62828', lw=0.8, label='HOXA+ (MDS)')
axC.bar(xc - 0.5*w, gp['HOXA_pct_sAML'], width=w, color='#B71C1C', edgecolor='#7F0000', lw=0.8, label='HOXA+ (sAML)')
axC.bar(xc + 0.5*w, gp['HOXB_pct_MDS'], width=w, color='#90CAF9', edgecolor='#1565C0', lw=0.8, label='HOXB+ (MDS)')
axC.bar(xc + 1.5*w, gp['HOXB_pct_sAML'], width=w, color='#0D47A1', edgecolor='#002171', lw=0.8, label='HOXB+ (sAML)')

for i, r in gp.iterrows():
    if r['p_HOXA'] < 0.05:
        top_a = max(r['HOXA_pct_MDS'], r['HOXA_pct_sAML']) + 1.5
        axC.text(i - w, top_a, f'↑p={r["p_HOXA"]:.1e}', ha='center', va='bottom', fontsize=7.2, fontweight='bold', color='#B71C1C')
    if r['p_HOXB'] < 0.05:
        top_b = max(r['HOXB_pct_MDS'], r['HOXB_pct_sAML']) + 1.5
        ps_b = f'↓p={r["p_HOXB"]:.1e}' if r['p_HOXB'] < 0.001 else f'↓p={r["p_HOXB"]:.3f}'
        axC.text(i + w, top_b, ps_b, ha='center', va='bottom', fontsize=7.2, fontweight='bold', color='#0D47A1')

axC.set_xticks(xc)
axC.set_xticklabels(comp_lbls, fontsize=8.3)
axC.set_ylim(0, 86)
axC.set_ylabel('HOX-Positive Cells (%)')
axC.set_title('C. Paired MDS→sAML scRNA (GSE205490 Pt17): HOXA↑/HOXB↓ Decoupling', fontweight='bold', loc='left', pad=10)
axC.legend(loc='upper right', fontsize=8.0, frameon=True, facecolor='white', ncol=2)
axC.text(0.98, 0.72, 'Same-patient longitudinal proof:\n• ProMono/Mono: HOXA↑ (12→16%, p=1.6e-5)\n  with MCL1=1.09–1.36 & CDA=0.36–0.39\n• HSPC & ProMono: HOXB↓↓ (p=0.043 / 2.8e-5)',
         transform=axC.transAxes, ha='right', va='top', fontsize=7.5,
         bbox=dict(boxstyle='round,pad=0.3', facecolor='#E3F2FD', edgecolor='#64B5F6', alpha=0.92))
sns.despine(ax=axC)

# =============================================================================
# PANEL D: Real-World Clinical VEN+HMA (Finland_VENHMA, N=74 Sorted CD34+/CD117+ Blasts)
# =============================================================================
axD = fig.add_subplot(gs[1, 1])
sel_fin = ['SAMHD1', 'HLF', 'BCL2L1', 'CDA', 'HOXB_score', 'HOXA_score', 'HOXA9', 'BCL2', 'DU_HOX_min', 'MCL1']
fd = fin[fin['Feature'].isin(sel_fin)].sort_values('OS_HR_adjTP53KarNPM1', ascending=True).reset_index(drop=True)
yf = np.arange(len(fd))
axD.axvline(1.0, color='#333333', ls='--', lw=1.0)

for i, r in fd.iterrows():
    hr, p = r['OS_HR_adjTP53KarNPM1'], r['OS_p_adj']
    z_a = stats.norm.isf(min(max(p / 2.0, 1e-12), 0.4999))
    se_l = abs(np.log(hr)) / max(z_a, 0.25) if abs(hr - 1.0) > 1e-3 else 0.18
    lo, hi = np.exp(np.log(hr) - 1.96 * se_l), np.exp(np.log(hr) + 1.96 * se_l)
    col = '#C62828' if hr > 1.0 else '#1565C0'
    alpha = 0.95 if p < 0.10 else 0.40
    axD.errorbar(hr, i, xerr=[[hr - lo], [min(hi, 2.3) - hr]], fmt='o', color=col, ecolor=col,
                 elinewidth=2.0, capsize=3.2, markersize=7.2, alpha=alpha)
    p_s = f'p={p:.1e}' if p < 0.001 else f'p={p:.3f}'
    if r['MW_p_Refr'] < 0.01:
        if r['AUROC_Refr'] >= 0.5:
            refr_s = f' | Refr AUC={r["AUROC_Refr"]:.2f}'
        else:
            refr_s = f' | Resp AUC={1.0 - r["AUROC_Refr"]:.2f}'
    else:
        refr_s = ''
    tx = max(min(hi, 2.3) + 0.05, 1.05)
    axD.text(tx, i, f'HR={hr:.2f} ({p_s}){refr_s}', va='center', ha='left', fontsize=7.8,
             color=col, fontweight='bold' if p < 0.05 else 'normal')

disp_fin = {'SAMHD1': 'SAMHD1 (HMA Degrader)', 'HLF': 'HLF (Primitive HSC)', 'BCL2L1': 'BCL2L1 (BCL-XL)',
            'CDA': 'CDA (HMA Degrader)', 'BCL2': 'BCL2 (Ven Target)', 'MCL1': 'MCL1 (Sorted Blasts)',
            'DU_HOX_min': 'DU-HOX (Sorted Blasts)'}
axD.set_yticks(yf)
axD.set_yticklabels([disp_fin.get(f, f) for f in fd['Feature']], fontsize=8.4)
axD.set_xlim(0.32, 3.18)
axD.set_ylim(-2.55, len(fd) - 0.35)
axD.set_xlabel('Multivariable OS HR (95% CI) under VEN+HMA\n[Adjusted for TP53 + High-Risk Karyotype + NPM1]')
axD.set_title('D. Real-World VEN+HMA Clinical OS & Refractoriness (Finland, N=74 Sorted Blasts)', fontweight='bold', loc='left', pad=10)
axD.text(0.98, 0.025, 'Key Clinical Synthesis (Sorted CD34+/CD117+ Blasts):\n• SAMHD1 independently worsens OS (HR=1.46, p=0.012)\n• BCL2L1↑ (Refr AUC=0.76, p=0.003) & HLF↑ (Refr AUC=0.73, p=0.006) mark primitive VEN+HMA-refractory blasts\n• HMA+Ven combination rescues NPM1-enriched sorted DU-HOX blasts (95% CR, mOS 18.7 mo)',
         transform=axD.transAxes, ha='right', va='bottom', fontsize=7.35,
         bbox=dict(boxstyle='round,pad=0.32', facecolor='#FFFDE7', edgecolor='#FBC02D', alpha=0.95))
sns.despine(ax=axD)

fig.suptitle('Figure 8. Transatlantic Ex Vivo Drug Replication (FIMM), Longitudinal MDS→sAML scRNA & Real-World VEN+HMA Validation',
             fontsize=13.0, fontweight='bold', y=0.985)
out_fig = os.path.join(FIG, 'fig8_external_validation_fimm_gse205490_finland.png')
fig.savefig(out_fig, dpi=300, bbox_inches='tight')
plt.close(fig)
print('SAVED Figure 8 ->', out_fig)
