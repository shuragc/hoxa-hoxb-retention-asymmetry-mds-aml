import os, shutil, warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import seaborn as sns
from scipy import stats

warnings.filterwarnings('ignore')

ROOT  = r'C:\Users\Shura\.gemini\antigravity\scratch\aml_hox_exploration'
SCRNA = os.path.join(ROOT, 'data', 'scrna')
RES   = os.path.join(ROOT, 'results')
FIG   = os.path.join(ROOT, 'figures')
ART   = r'C:\Users\Shura\.gemini\antigravity\brain\4752c127-d2ed-42a8-a4be-8013d4b27a09'
os.makedirs(FIG, exist_ok=True)

HOXA_CORE = ['HOXA3','HOXA4','HOXA5','HOXA6','HOXA7','HOXA9','HOXA10']
HOXB_CORE = ['HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','HOXB7','HOXB8','HOXB9']

# ==============================================================================
# 1. Analyze GSE180298 (Young Healthy vs Elderly Healthy vs MDS CD34+ HSPCs)
# ==============================================================================
p180 = os.path.join(SCRNA, 'gse180298_hox_sc.csv.gz')
df180 = pd.read_csv(p180)
print(f'=== GSE180298 Loaded: {df180.shape} ===')
print('Sample counts:\n', df180.groupby(['Condition','Sample']).size())

ha = [g for g in HOXA_CORE if g in df180.columns]
hb = [g for g in HOXB_CORE if g in df180.columns]
df180['HOXA_mean'] = df180[ha].mean(axis=1)
df180['HOXB_mean'] = df180[hb].mean(axis=1)
df180['HOXA_any']  = (df180[ha].max(axis=1) > 0).astype(float)
df180['HOXB_any']  = (df180[hb].max(axis=1) > 0).astype(float)

print('\n--- 1A. GSE180298 Overall Condition Summary (CD34+ HSPCs) ---')
cond_ord = ['Young_Healthy', 'Elderly_Healthy', 'MDS']
avail_conds = [c for c in cond_ord if c in df180['Condition'].unique()]
ov = df180.groupby('Condition')[['HOXA_mean','HOXB_mean','HOXA_any','HOXB_any','HOXA5','HOXA7','HOXA9','HOXA10','HOXB2','HOXB3','HOXB4','MEIS1','HLF','GATA1','BCL2','MCL1','SAMHD1']].mean().loc[avail_conds]
ov.insert(0, 'N_cells', df180.groupby('Condition').size().loc[avail_conds])
print(ov.round(3).to_string())

# Subcompartment comparison across Young -> Elderly -> MDS
print('\n--- 1B. GSE180298 Subcompartment Comparison (Aging: Elderly vs Young | Disease: MDS vs Elderly) ---')
key_cts = ['HSC', 'LMPP', 'GMP', 'GMP_Granulocytes', 'MEP', 'Erythroid_early', 'Erythroid_late', 'Megakaryocytes', 'Monocytes', 'pDC']
sub_rows = []
for ct in key_cts:
    s_y = df180[(df180['Condition']=='Young_Healthy') & (df180['CellType']==ct)]
    s_e = df180[(df180['Condition']=='Elderly_Healthy') & (df180['CellType']==ct)]
    s_m = df180[(df180['Condition']=='MDS') & (df180['CellType']==ct)]
    if len(s_m) < 20 or len(s_e) < 20: continue
    _, p_me_a = stats.mannwhitneyu(s_m['HOXA_mean'], s_e['HOXA_mean'])
    _, p_me_b = stats.mannwhitneyu(s_m['HOXB_mean'], s_e['HOXB_mean'])
    _, p_ey_a = stats.mannwhitneyu(s_e['HOXA_mean'], s_y['HOXA_mean']) if len(s_y) >= 20 else (np.nan, np.nan)
    _, p_ey_b = stats.mannwhitneyu(s_e['HOXB_mean'], s_y['HOXB_mean']) if len(s_y) >= 20 else (np.nan, np.nan)
    sub_rows.append({
        'CellType': ct,
        'N_Young': len(s_y), 'N_Elderly': len(s_e), 'N_MDS': len(s_m),
        'HOXA_pct_Y': round(s_y['HOXA_any'].mean()*100, 1) if len(s_y)>0 else np.nan,
        'HOXA_pct_E': round(s_e['HOXA_any'].mean()*100, 1),
        'HOXA_pct_M': round(s_m['HOXA_any'].mean()*100, 1),
        'HOXA_mean_Y': round(s_y['HOXA_mean'].mean(), 3) if len(s_y)>0 else np.nan,
        'HOXA_mean_E': round(s_e['HOXA_mean'].mean(), 3),
        'HOXA_mean_M': round(s_m['HOXA_mean'].mean(), 3),
        'p_MDS_vs_Eld_HOXA': p_me_a,
        'HOXB_pct_Y': round(s_y['HOXB_any'].mean()*100, 1) if len(s_y)>0 else np.nan,
        'HOXB_pct_E': round(s_e['HOXB_any'].mean()*100, 1),
        'HOXB_pct_M': round(s_m['HOXB_any'].mean()*100, 1),
        'HOXB_mean_Y': round(s_y['HOXB_mean'].mean(), 3) if len(s_y)>0 else np.nan,
        'HOXB_mean_E': round(s_e['HOXB_mean'].mean(), 3),
        'HOXB_mean_M': round(s_m['HOXB_mean'].mean(), 3),
        'p_MDS_vs_Eld_HOXB': p_me_b,
        'p_Eld_vs_Yng_HOXA': p_ey_a,
        'p_Eld_vs_Yng_HOXB': p_ey_b,
        'HOXA9_E': round(s_e['HOXA9'].mean(), 3), 'HOXA9_M': round(s_m['HOXA9'].mean(), 3),
        'HOXB2_E': round(s_e['HOXB2'].mean(), 3), 'HOXB2_M': round(s_m['HOXB2'].mean(), 3),
        'HOXB4_E': round(s_e['HOXB4'].mean(), 3), 'HOXB4_M': round(s_m['HOXB4'].mean(), 3),
        'MEIS1_E': round(s_e['MEIS1'].mean(), 3), 'MEIS1_M': round(s_m['MEIS1'].mean(), 3),
    })
df_180_sub = pd.DataFrame(sub_rows)
print(df_180_sub[['CellType','N_Young','N_Elderly','N_MDS','HOXA_pct_Y','HOXA_pct_E','HOXA_pct_M','p_MDS_vs_Eld_HOXA','HOXB_pct_Y','HOXB_pct_E','HOXB_pct_M','p_MDS_vs_Eld_HOXB']].to_string(index=False))
df_180_sub.to_csv(os.path.join(RES, 'gse180298_mds_vs_aging_hierarchy.csv'), index=False)

# ==============================================================================
# 2. Generate Publication-Grade FIGURE 3 (Single-Cell Hierarchy: GSE116256 + GSE180298)
# ==============================================================================
print('\nGenerating Figure 3...', flush=True)
plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 10,
    'axes.titlesize': 11.3, 'axes.titleweight': 'bold',
    'axes.labelsize': 10, 'axes.spines.top': False, 'axes.spines.right': False,
    'figure.facecolor': 'white', 'axes.facecolor': 'white', 'savefig.dpi': 300,
})

df_ctrl = pd.read_csv(os.path.join(RES, 'gse116256_intrinsic_control.csv'))
df_mal_h = pd.read_csv(os.path.join(RES, 'gse116256_malignant_hierarchy_hma_axis.csv'), index_col=0)
df_pat = pd.read_csv(os.path.join(RES, 'gse116256_patient_summary.csv'))

fig = plt.figure(figsize=(15.8, 11.6))
gs = gridspec.GridSpec(2, 2, hspace=0.40, wspace=0.28)

# Panel A: GSE116256 Matched Myeloid Trajectory (Healthy BM vs AML Residual Normal vs Malignant AML)
axA = fig.add_subplot(gs[0, 0])
states = df_ctrl['State'].tolist()
x = np.arange(len(states))
# Plot HOXA% (solid) and HOXB% (dashed) for Healthy vs Malignant AML
axA.plot(x, df_ctrl['HOXA_pct_H'],   '-o',  color='#1F77B4', lw=2.3, ms=7, label='Healthy BM: HOXA+')
axA.plot(x, df_ctrl['HOXA_pct_Mal'], '-o',  color='#D62728', lw=2.6, ms=7.5, label='AML Malignant: HOXA+')
axA.plot(x, df_ctrl['HOXB_pct_H'],   '--^', color='#6BAED6', lw=2.0, ms=6.5, label='Healthy BM: HOXB+')
axA.plot(x, df_ctrl['HOXB_pct_Mal'], '--^', color='#FF7F0E', lw=2.3, ms=7, label='AML Malignant: HOXB+')
axA.plot(x, df_ctrl['HOXA_pct_RN'],  ':s',  color='#7F7F7F', lw=1.7, ms=5.5, label='AML Residual Normal: HOXA+')
axA.axvspan(2.5, 5.4, color='#FDEBD0', alpha=0.55, zorder=0)
axA.annotate('Differentiation-Uncoupled Retention:\nProMono 59% vs 7% (p=5.0e-106)\nMono 31% vs 2% (p=7.2e-45)',
             xy=(3.0, 59.0), xytext=(0.05, 63.0), fontsize=7.9, fontweight='bold', color='#900C3F',
             arrowprops=dict(arrowstyle='->', color='#900C3F', lw=1.3),
             bbox=dict(boxstyle='round,pad=0.3', facecolor='white', edgecolor='#D62728', alpha=0.94))
axA.set_xticks(x)
axA.set_xticklabels(states, fontsize=9.5, fontweight='bold')
axA.set_ylabel('Expressing Cells (% with >0 UMI)')
axA.set_ylim(-2, 79)
axA.set_title('A. Ectopic HOX Retention in AML Hierarchy (GSE116256)')
axA.legend(frameon=True, facecolor='white', framealpha=0.88, loc='upper right', fontsize=7.5)

# Panel B: Single-Cell HMA/Venetoclax Dual-Resistance Axis across AML Malignant Hierarchy
axB = fig.add_subplot(gs[0, 1])
hm_cols = ['HOXA_mean','HOXB_mean','MEIS1','BCL2','MCL1','CDA','SAMHD1','CD34','CD14']
hm_cols = [c for c in hm_cols if c in df_mal_h.columns]
hm_mat = df_mal_h.loc[states, hm_cols].copy()
# Column z-score for cross-gene comparability across hierarchy states
hm_z = (hm_mat - hm_mat.mean(axis=0)) / (hm_mat.std(axis=0) + 1e-8)
hm_z.columns = ['HOXA','HOXB','MEIS1','BCL2','MCL1','CDA','SAMHD1','CD34','CD14'][:len(hm_cols)]
sns.heatmap(hm_z.T, annot=hm_mat.T.map(lambda v: f'{v:.2f}'), fmt='', cmap='RdYlBu_r', center=0,
            linewidths=0.6, linecolor='white', ax=axB, annot_kws={'fontsize': 8.2},
            cbar_kws={'label': 'Row-scaled Z-score across states'})
axB.set_xlabel('Malignant AML Cell State (van Galen Hierarchy, n=11,641 cells)')
axB.set_ylabel('')
axB.set_title('B. Ectopic HOX & HMA/Ven Axis in Malignant AML States')
axB.tick_params(axis='x', labelsize=9.2)

# Panel C: Per-Patient Single-Cell HOXA vs HOXB Archetypes (GSE116256 D0 Patients)
axC = fig.add_subplot(gs[1, 0])
state_pal = {'Prog': '#D62728', 'GMP': '#1F77B4', 'ProMono': '#FF7F0E', 'Mono': '#E377C2', 'cDC': '#2CA02C'}
for st_nm, grp_df in df_pat.groupby('TopState'):
    axC.scatter(grp_df['HOXA_pct'], grp_df['HOXB_pct'], s=np.clip(grp_df['N_mal']/6, 45, 260),
                color=state_pal.get(st_nm, '#777777'), alpha=0.88, edgecolors='#222222', lw=0.8, label=f'Dominant: {st_nm}-like')
for _, r in df_pat.iterrows():
    dx, dy = 1.8, 1.2
    if r['Sample'] == 'AML419A-D0': dx, dy = 2.0, 2.5
    elif r['Sample'] == 'AML210A-D0': dx, dy = -12.0, -3.6
    elif r['Sample'] == 'AML921A-D0': dx, dy = 2.4, -3.2
    elif r['Sample'] == 'AML420B-D0': dx, dy = -4.0, -4.6
    elif r['Sample'] == 'AML1012-D0': dx, dy = -4.5, -4.5
    elif r['Sample'] == 'AML328-D0': dx, dy = 2.2, 0.2
    elif r['Sample'] == 'AML916-D0': dx, dy = 2.0, -3.2
    axC.text(r['HOXA_pct']+dx, r['HOXB_pct']+dy, r['Sample'].replace('-D0',''), fontsize=7.8, fontweight='bold', color='#222222')
axC.plot([0, 80], [0, 80], ls=':', color='#999999', lw=1.0)
axC.text(59, 13, 'HOXA-only\n(AML870/916/420B)', fontsize=8.0, color='#B22222', fontweight='bold')
axC.text(46, 56, 'Dual HOXA+HOXB+\n(AML329/556/419A/921A)', fontsize=8.0, color='#1B5E20', fontweight='bold')
axC.text(3, 21, 'HOX-silenced\n(AML707B/1012/328)', fontsize=8.0, color='#104E8B', fontweight='bold')
axC.set_xlim(-4, 88)
axC.set_ylim(-5, 64)
axC.set_xlabel('Malignant Cells Expressing HOXA (%)')
axC.set_ylabel('Malignant Cells Expressing HOXB (%)')
axC.set_title('C. Patient-Level Single-Cell HOXA vs HOXB Archetypes (n=12 D0 AML)')
axC.legend(frameon=True, facecolor='white', framealpha=0.9, loc='upper left', fontsize=7.8)

# Panel D: GSE180298 Young Healthy vs Elderly Healthy vs MDS CD34+ HSPC Hierarchy
axD = fig.add_subplot(gs[1, 1])
plot_cts = [ct for ct in ['HSC','LMPP','GMP','GMP_Granulocytes','MEP','Erythroid_early','Erythroid_late'] if ct in df_180_sub['CellType'].values]
sub_d = df_180_sub.set_index('CellType').loc[plot_cts].reset_index()
xd = np.arange(len(plot_cts))
short_lbl = {'HSC':'HSC','LMPP':'LMPP','GMP':'GMP','GMP_Granulocytes':'GMP-Gran','MEP':'MEP','Erythroid_early':'Ery-Early','Erythroid_late':'Ery-Late'}
w = 0.25
if 'HOXA_pct_Y' in sub_d.columns and sub_d['HOXA_pct_Y'].notna().all():
    axD.bar(xd - w, sub_d['HOXA_pct_Y'], width=w, color='#6BAED6', label='Young Healthy: HOXA+')
axD.bar(xd,     sub_d['HOXA_pct_E'], width=w, color='#1F77B4', label='Elderly Healthy: HOXA+')
axD.bar(xd + w, sub_d['HOXA_pct_M'], width=w, color='#D62728', label='MDS CD34+: HOXA+')
# Overlay HOXB% as crisp connected markers!
if 'HOXB_pct_Y' in sub_d.columns and sub_d['HOXB_pct_Y'].notna().all():
    axD.plot(xd - w, sub_d['HOXB_pct_Y'], 'o', color='#08306B', ms=4.5)
axD.plot(xd,     sub_d['HOXB_pct_E'], '--s', color='#2CA02C', lw=1.7, ms=5.5, label='Elderly Healthy: HOXB+')
axD.plot(xd + w, sub_d['HOXB_pct_M'], '-^',  color='#FF7F0E', lw=2.0, ms=6.0, label='MDS CD34+: HOXB+')
# Significance stars for MDS vs Elderly HOXA
for i, r in sub_d.iterrows():
    p = r['p_MDS_vs_Eld_HOXA']
    star = '***' if p < 1e-3 else ('**' if p < 1e-2 else ('*' if p < 0.05 else ''))
    if star:
        ym = max(r['HOXA_pct_E'], r['HOXA_pct_M'], r.get('HOXA_pct_Y', 0) or 0) + 1.5
        axD.text(i + w*0.5, ym, star, ha='center', va='bottom', fontsize=9, fontweight='bold', color='#B22222')
axD.set_xticks(xd)
axD.set_xticklabels([short_lbl.get(c, c) for c in plot_cts], rotation=25, ha='right', fontsize=8.8)
axD.set_ylim(0, 88)
axD.set_ylabel('Expressing CD34+ HSPCs (%)')
axD.set_title(f'D. Aging vs MDS Perturbation in CD34+ HSPCs (GSE180298, n={len(df180):,})')
axD.legend(frameon=True, facecolor='white', framealpha=0.92, loc='upper right', fontsize=7.5, ncol=2)

fig.suptitle('Figure 3. Single-Cell Resolution of HOXA/HOXB Dysregulation Across Healthy, Aging, MDS, and AML Hierarchies', fontsize=13.5, fontweight='bold', y=0.99)
p1 = os.path.join(FIG, 'fig3_scrna_hierarchy_perturbation.png')
p2 = os.path.join(ART, 'fig3_scrna_hierarchy_perturbation.png')
fig.savefig(p1, dpi=300, bbox_inches='tight', facecolor='white')
shutil.copy2(p1, p2)
plt.close(fig)
print('Saved fig3_scrna_hierarchy_perturbation.png -> figures/ & artifact dir', flush=True)
