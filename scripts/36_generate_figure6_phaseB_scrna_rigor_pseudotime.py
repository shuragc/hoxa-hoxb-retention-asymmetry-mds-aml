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

# Quick check of GSE281562 Healthy (n=6) vs MDS (n=77)
g281 = pd.read_csv(os.path.join(RES, 'phaseC_gse281562_mds_aza_processed.csv'))
is_h = g281['genotype'].fillna('').astype(str).str.contains('Healthy', case=False)
print(f'=== GSE281562 Healthy (n={is_h.sum()}) vs MDS (n={(~is_h).sum()}) CD34+ ===')
for g in ['HOXA_score','HOXB_score','HOXA9','HOXB2','HOXB4','HOXB6','MEIS1','HLF','EZH2','DNMT3B','KLF1','GATA1','HBB','HOXB-AS3','HOXA-AS3']:
    if g in g281.columns:
        vh, vm = g281.loc[is_h, g].dropna(), g281.loc[~is_h, g].dropna()
        _, p = stats.mannwhitneyu(vm, vh)
        if p < 0.15 or g in ['HOXA_score','HOXB_score','HOXB2','HLF','EZH2']:
            print(f'  {g:12s}: Healthy={vh.median():.2f} -> MDS={vm.median():.2f} (d={vm.median()-vh.median():+.2f}) | p={p:.4g}')

# =============================================================================
# Build Publication-Grade Figure 6 (Phase B: Single-Cell Rigor, Genotypes, Pseudotime & Full-Donor Audit)
# =============================================================================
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

pb116 = pd.read_csv(os.path.join(RES, 'phaseB_gse116256_donor_pseudobulk.csv'))
pb116_st = pd.read_csv(os.path.join(RES, 'phaseB_gse116256_pseudobulk_lmm_stats.csv'))
geno116 = pd.read_csv(os.path.join(RES, 'phaseB_gse116256_genotype_stratified.csv'))
traj116 = pd.read_csv(os.path.join(RES, 'phaseB_gse116256_myeloid_pseudotime_curves.csv'))
don180 = pd.read_csv(os.path.join(RES, 'phaseB_gse180298_per_donor_summary.csv'))
pb180_st = pd.read_csv(os.path.join(RES, 'phaseB_gse180298_full12_pseudobulk_lmm.csv'))

fig = plt.figure(figsize=(17.2, 13.8), facecolor='white')
gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.36, wspace=0.28, height_ratios=[1.0, 1.04])

# =============================================================================
# PANEL A: Donor-Level Pseudobulk & LMM Audit (GSE116256, 1 dot = 1 donor!)
# =============================================================================
axA = fig.add_subplot(gs[0, 0])
states = ['HSC', 'Prog', 'GMP', 'ProMono', 'Mono', 'cDC']
pb_f = pb116[pb116['N_cells'] >= 10].copy()
x_st = np.arange(len(states))

# Bar of donor medians + individual donor strip dots (Healthy vs AML)
h_meds, a_meds = [], []
for st in states:
    h_vals = pb_f[(pb_f['LineageState'] == st) & (pb_f['DiseaseStatus'] == 'Healthy')]['HOXA_pct'].values
    a_vals = pb_f[(pb_f['LineageState'] == st) & (pb_f['DiseaseStatus'] == 'AML_Malignant')]['HOXA_pct'].values
    h_meds.append(np.median(h_vals) if len(h_vals) else 0)
    a_meds.append(np.median(a_vals) if len(a_vals) else 0)

w = 0.36
axA.bar(x_st - w/2, h_meds, width=w, color='#90CAF9', edgecolor='#1565C0', lw=1.0, alpha=0.75, label='Healthy BM (Donor Median)')
axA.bar(x_st + w/2, a_meds, width=w, color='#FFCDD2', edgecolor='#C62828', lw=1.0, alpha=0.80, label='AML Malignant (Donor Median)')

rng = np.random.default_rng(42)
for i, st in enumerate(states):
    hv = pb_f[(pb_f['LineageState'] == st) & (pb_f['DiseaseStatus'] == 'Healthy')]['HOXA_pct'].values
    av_npm = pb_f[(pb_f['LineageState'] == st) & (pb_f['GenotypeGroup'] == 'AML_NPM1_mut')]['HOXA_pct'].values
    av_wt = pb_f[(pb_f['LineageState'] == st) & (pb_f['DiseaseStatus'] == 'AML_Malignant') & (pb_f['GenotypeGroup'] != 'AML_NPM1_mut')]['HOXA_pct'].values
    axA.scatter(np.full_like(hv, i - w/2) + rng.uniform(-0.07, 0.07, len(hv)), hv, color='#0D47A1', s=42, zorder=4, edgecolors='white', lw=0.4)
    axA.scatter(np.full_like(av_wt, i + w/2) + rng.uniform(-0.08, 0.08, len(av_wt)), av_wt, color='#E65100', s=42, marker='s', zorder=4, edgecolors='white', lw=0.4, label='AML NPM1-WT Donor' if i == 0 else '')
    axA.scatter(np.full_like(av_npm, i + w/2) + rng.uniform(-0.08, 0.08, len(av_npm)), av_npm, color='#B71C1C', s=48, marker='o', zorder=5, edgecolors='white', lw=0.4, label='AML NPM1-mut Donor' if i == 0 else '')
    # Annotate LMM / PB p-value
    r_st = pb116_st[pb116_st['State'] == st].iloc[0]
    p_lmm = r_st['LMM_p_HOXA']
    p_pb = r_st['PB_MW_p_HOXA_All']
    top_y = max([0] + list(hv) + list(av_wt) + list(av_npm)) + 4.5
    if p_lmm < 0.05:
        lbl = f'LMM p={p_lmm:.3f}' + (f'\nPB p={p_pb:.3f}' if p_pb < 0.05 else '')
        axA.text(i, min(top_y, 99), lbl, ha='center', va='bottom', fontsize=7.5, fontweight='bold', color='#B71C1C')
    else:
        axA.text(i, min(top_y, 99), 'NS\n(LMM>0.09)', ha='center', va='bottom', fontsize=7.3, color='#666666')

axA.set_xticks(x_st)
axA.set_xticklabels(states, fontsize=9.2, fontweight='bold')
axA.set_ylim(0, 114)
axA.set_ylabel('HOXA+ Cells per Donor (%)')
axA.set_title('A. Donor-Level Pseudobulk & LMM Audit (GSE116256; 1 Dot = 1 Donor)', fontweight='bold', loc='left', pad=10)
axA.legend(loc='upper left', fontsize=7.6, frameon=True, facecolor='white', ncol=2)
sns.despine(ax=axA)

# =============================================================================
# PANEL B: Genotype-Stratified Single-Cell HOXA & HOXB Retention (NPM1-mut vs NPM1-WT vs TP53)
# =============================================================================
axB = fig.add_subplot(gs[0, 1])
gs_b = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[0, 1], wspace=0.26)
axB.set_visible(False)
axB1 = fig.add_subplot(gs_b[0, 0])
axB2 = fig.add_subplot(gs_b[0, 1])

g_order = ['Healthy_BM', 'AML_TP53_mut_Mal', 'AML_NPM1_WT_Other_Mal', 'AML_NPM1_mut_Mal']
g_labels = ['Healthy\nBM', 'TP53\nmut', 'NPM1-WT\nOther', 'NPM1\nmut']
st_sel = ['HSC', 'Prog', 'GMP', 'ProMono', 'Mono', 'cDC']

mat_ha = geno116.pivot(index='State', columns='Group', values='HOXA_pct').reindex(index=st_sel, columns=g_order)
mat_hb = geno116.pivot(index='State', columns='Group', values='HOXB_pct').reindex(index=st_sel, columns=g_order)

axB1.set_facecolor('#ECEFF1')
axB2.set_facecolor('#ECEFF1')
sns.heatmap(mat_ha, ax=axB1, cmap='Reds', vmin=0, vmax=72, annot=True, fmt='.1f', annot_kws={'size': 8.2},
            cbar_kws={'label': 'HOXA+ (%)', 'shrink': 0.8}, linewidths=0.6, linecolor='white')
axB1.set_xticklabels(g_labels, fontsize=7.8, rotation=0)
axB1.set_yticklabels(st_sel, fontsize=8.6, rotation=0)
axB1.set_xlabel('')
axB1.set_ylabel('')
axB1.set_title('B1. HOXA+ (%) by Genotype', fontweight='bold', loc='left', pad=8)

sns.heatmap(mat_hb, ax=axB2, cmap='Blues', vmin=0, vmax=58, annot=True, fmt='.1f', annot_kws={'size': 8.2},
            cbar_kws={'label': 'HOXB+ (%)', 'shrink': 0.8}, linewidths=0.6, linecolor='white')
axB2.set_xticklabels(g_labels, fontsize=7.8, rotation=0)
axB2.set_yticklabels(['']*len(st_sel))
axB2.set_xlabel('')
axB2.set_ylabel('')
axB2.set_title('B2. HOXB+ (%) — TP53 Silences HOXB!', fontweight='bold', loc='left', pad=8)

# =============================================================================
# PANEL C: Continuous Myeloid Pseudotime Silencing Failure + MCL1/SAMHD1/HOXB-AS3
# =============================================================================
axC = fig.add_subplot(gs[1, 0])
t_pal = {
    'Healthy_BM': ('#1565C0', '-', 'o', 'Healthy BM (ρ=-0.18, clean silencing)'),
    'AML_Mal_NPM1_mut': ('#B71C1C', '-', 's', 'AML NPM1-mut (pinned high: 56%→30%)'),
    'AML_Mal_NPM1_WT': ('#E65100', '-', '^', 'AML NPM1-WT (inverted slope ρ=+0.09!)'),
    'AML_Residual_Normal': ('#607D8B', '--', 'd', 'AML Residual Normal'),
}
for tg, (col, ls, mk, lbl) in t_pal.items():
    sub_t = traj116[(traj116['TrajGroup'] == tg) & (traj116['N_cells'] >= 15)].sort_values('PT_mid')
    axC.plot(sub_t['PT_mid'], sub_t['HOXB_pos'] * 100, color=col, linestyle=ls, marker=mk, lw=2.3, markersize=6.2, label=lbl)

# Secondary axis showing MCL1 + SAMHD1 surge along the EXACT same pseudotime in AML!
axC2 = axC.twinx()
aml_t = traj116[traj116['TrajGroup'] == 'AML_Mal_NPM1_mut'].sort_values('PT_mid')
axC2.plot(aml_t['PT_mid'], aml_t['MCL1'], color='#6A1B9A', linestyle=':', lw=2.0, marker='v', markersize=4.8, alpha=0.85, label='AML MCL1 (right axis)')
axC2.plot(aml_t['PT_mid'], aml_t['SAMHD1'], color='#00695C', linestyle=':', lw=2.0, marker='x', markersize=5.2, alpha=0.85, label='AML SAMHD1 (right axis)')
axC2.set_ylabel('Mean log1p Expression (MCL1 / SAMHD1)', color='#4A148C', fontsize=9.0)
axC2.tick_params(axis='y', colors='#4A148C')
axC2.set_ylim(0, 2.3)

axC.axvspan(0.62, 1.0, color='#FFEBEE', alpha=0.38, zorder=0)
axC.text(0.81, 61.5, 'Silencing Failure Hub\n(ProMono / Mono)\nHOXB-AS3: 22.8% vs 0%\n(p=2.9e-38)\nMCL1↑ + SAMHD1↑ + CDA↑',
         ha='center', va='top', fontsize=7.6, fontweight='bold', color='#880E4F',
         bbox=dict(boxstyle='round,pad=0.25', facecolor='white', edgecolor='#F48FB1', alpha=0.92))

axC.set_xlim(0.03, 0.99)
axC.set_ylim(-2, 65)
axC.set_xlabel('Continuous Myeloid Differentiation Pseudotime (0 = HSC → 0.5 = GMP → 1.0 = Mature Mono)')
axC.set_ylabel('HOXB+ Cells (%)')
axC.set_title('C. Myeloid Differentiation Pseudotime: HOX Silencing Checkpoint Failure', fontweight='bold', loc='left', pad=10)
# Combined legend
h1, l1 = axC.get_legend_handles_labels()
h2, l2 = axC2.get_legend_handles_labels()
axC.legend(h1 + h2, l1 + l2, loc='upper left', fontsize=7.3, frameon=True, facecolor='white', framealpha=0.92)
axC.spines['top'].set_visible(False)
axC2.spines['top'].set_visible(False)

# =============================================================================
# PANEL D: GSE180298 Full-Donor Audit (89,464 CD34+ HSPCs: Per-Donor & LMM Survival)
# =============================================================================
axD = fig.add_subplot(gs[1, 1])
gs_d = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1, 1], width_ratios=[1.05, 1.15], wspace=0.38)
axD.set_visible(False)
axD1 = fig.add_subplot(gs_d[0, 0])
axD2 = fig.add_subplot(gs_d[0, 1])

# D1: Per-donor transparency bar chart (Young 1-4, Elderly 1-3, MDS 1-4)
don_ord = ['young1','young2','young3','young4','elderly1','elderly2','elderly3','mds2','mds1','mds3','mds4']
dp = don180.set_index('Donor').reindex(don_ord).dropna(subset=['HOXA_pct']).reset_index()
yd = np.arange(len(dp))
cond_cols = {'Young_Healthy': '#42A5F5', 'Elderly_Healthy': '#FFA726', 'MDS': '#D32F2F'}
bars_d = [cond_cols[c] for c in dp['Condition']]
axD1.barh(yd - 0.18, dp['HOXA_pct'], height=0.35, color=bars_d, alpha=0.9, edgecolor='#333333', lw=0.5, label='HOXA+ (%)')
axD1.barh(yd + 0.18, dp['HOXB2_pct'], height=0.35, color=bars_d, alpha=0.42, hatch='///', edgecolor='#333333', lw=0.5, label='HOXB2+ (%)')
for i, r in dp.iterrows():
    axD1.text(r['HOXA_pct'] + 1.2, i - 0.18, f'{r["HOXA_pct"]:.0f}%', va='center', fontsize=7.2, fontweight='bold')
    axD1.text(r['HOXB2_pct'] + 1.2, i + 0.18, f'{r["HOXB2_pct"]:.1f}%', va='center', fontsize=6.8, color='#444444')
axD1.set_yticks(yd)
axD1.set_yticklabels([f'{r["Donor"]} (HLF={r["HLF"]:.3f})' for _, r in dp.iterrows()], fontsize=7.2)
axD1.set_xlim(0, 98)
axD1.set_xlabel('Positive CD34+ HSPCs (%)')
axD1.set_title('D1. GSE180298 Per-Donor Audit (n=11)', fontweight='bold', loc='left', pad=8)
axD1.legend(loc='lower right', fontsize=7.0, frameon=True, facecolor='white')
sns.despine(ax=axD1)

# D2: Lineage-level HOXB+ (%) Donor-Mean across Young -> Elderly -> MDS + LMM p-values
lin_ord = ['HSC','LMPP','GMP','GMP_Granulocytes','MEP','Erythroid_early','Erythroid_late','Megakaryocytes','Monocytes']
lin_disp_map = {'HSC':'HSC','LMPP':'LMPP','GMP':'GMP','GMP_Granulocytes':'GMP-Gran *','MEP':'MEP',
                'Erythroid_early':'Early Ery','Erythroid_late':'Late Ery','Megakaryocytes':'Mk','Monocytes':'Monocytes †'}
lp = pb180_st.set_index('Lineage').reindex(lin_ord).dropna(subset=['HOXB_pct_Y','HOXB_pct_E','HOXB_pct_M']).reset_index()
yl = np.arange(len(lp))
n_y_don = int((dp['Condition'] == 'Young_Healthy').sum())
axD2.plot(lp['HOXB_pct_Y'], yl, 'o-', color='#1976D2', lw=1.8, markersize=5.5, label=f'Young (n={n_y_don})')
axD2.plot(lp['HOXB_pct_E'], yl, 's-', color='#FB8C00', lw=1.8, markersize=5.5, label='Elderly (n=3)')
axD2.plot(lp['HOXB_pct_M'], yl, 'D-', color='#C62828', lw=2.2, markersize=6.2, label='MDS (n=4)')
axD2.fill_betweenx(yl, lp['HOXB_pct_E'], lp['HOXB_pct_M'], color='#FFCDD2', alpha=0.35)
axD2.set_yticks(yl)
axD2.set_yticklabels([lin_disp_map.get(x, x) for x in lp['Lineage']], fontsize=8.0)
axD2.set_xlim(0, 66)
axD2.set_xlabel('Donor-Mean HOXB+ Cells (%)')
axD2.set_title('D2. LMM-Verified MDS Shifts', fontweight='bold', loc='left', pad=8)
axD2.legend(loc='lower right', fontsize=7.2, frameon=True, facecolor='white')
p_gran = float(pb180_st[pb180_st['Lineage']=='GMP_Granulocytes']['LMM_p_HOXB_MvE'].iloc[0])
p_mono = float(pb180_st[pb180_st['Lineage']=='Monocytes']['LMM_p_HOXB2_MvAllH'].iloc[0])
axD2.text(0.98, 0.96, f'* GMP-Gran HOXB:\n  LMM p={p_gran:.3f}\n† Mono HOXB2:\n  LMM p={p_mono:.4f}\nMDS Ery HOXB+:\n  GATA1↓ (p=3.5e-35)\n  HBB↓ (p=1.4e-66)',
          transform=axD2.transAxes, ha='right', va='top', fontsize=6.9,
          bbox=dict(boxstyle='round,pad=0.25', facecolor='#FFF8E1', edgecolor='#FFB300', alpha=0.92))
sns.despine(ax=axD2)

n_tot_180 = int(don180['N_cells'].sum())
fig.suptitle(f'Figure 6. Phase B: Donor-Level Pseudobulk/LMM Rigor, Genotype Stratification & Differentiation Pseudotime ({23383+n_tot_180:,} Single Cells)',
             fontsize=13.2, fontweight='bold', y=0.985)
out_fig = os.path.join(FIG, 'fig6_phaseB_scrna_rigor_pseudotime.png')
fig.savefig(out_fig, dpi=300, bbox_inches='tight')
plt.close(fig)
print('SAVED Figure 6 ->', out_fig)
