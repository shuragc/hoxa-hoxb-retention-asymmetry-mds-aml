import os, shutil, warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import seaborn as sns
from scipy import stats
from statsmodels.duration.survfunc import SurvfuncRight, survdiff

warnings.filterwarnings('ignore')

ROOT = r'C:\Users\Shura\.gemini\antigravity\scratch\aml_hox_exploration'
RES  = os.path.join(ROOT, 'results')
FIG  = os.path.join(ROOT, 'figures')
ART  = r'C:\Users\Shura\.gemini\antigravity\brain\4752c127-d2ed-42a8-a4be-8013d4b27a09'
os.makedirs(FIG, exist_ok=True)

plt.rcParams.update({
    'font.family': 'DejaVu Sans',
    'font.size': 10,
    'axes.titlesize': 11.5,
    'axes.titleweight': 'bold',
    'axes.labelsize': 10,
    'axes.spines.top': False,
    'axes.spines.right': False,
    'figure.facecolor': 'white',
    'axes.facecolor': 'white',
    'savefig.dpi': 300,
})

def save_fig(fig, name):
    p1 = os.path.join(FIG, name)
    p2 = os.path.join(ART, name)
    fig.savefig(p1, dpi=300, bbox_inches='tight', facecolor='white')
    shutil.copy2(p1, p2)
    plt.close(fig)
    print(f'Saved {name} -> figures/ & artifact dir', flush=True)

# ==============================================================================
# FIGURE 1: Normal -> Low-Risk MDS -> High-Risk MDS -> AML HOXA/HOXB Landscape
# ==============================================================================
print('Generating Figure 1...', flush=True)
df42 = pd.read_csv(os.path.join(RES, 'gse42519_normal_hierarchy.csv'))
df19 = pd.read_csv(os.path.join(RES, 'gse19429_mds_progression.csv'))
df77 = pd.read_csv(os.path.join(RES, 'gse77750_full_processed.csv'))
df_coup = pd.read_csv(os.path.join(RES, 'cross_cohort_hox_coupling.csv'))

fig = plt.figure(figsize=(15.5, 11.2))
gs = gridspec.GridSpec(2, 2, hspace=0.38, wspace=0.28)

# Panel A: GSE42519 Normal Hematopoiesis Asymmetric HOXA vs HOXB Silencing
axA = fig.add_subplot(gs[0, 0])
order42 = [
    ('Hematopoietic Stem Cells', 'HSC'),
    ('Multipotent Progenitors', 'MPP'),
    ('Common myeloid progenitors', 'CMP'),
    ('Granulocyte Macrophage Progenitors', 'GMP'),
    ('Megakaryocyte-Erythroid Progenitors', 'MEP'),
    ('Early Promyelocytes', 'Early PM'),
    ('Late Promyelocytes', 'Late PM'),
    ('Myelocytes', 'Myelo'),
    ('Metamyelocytes', 'Meta'),
    ('Band cells', 'Band'),
    ('Polymorphonuclear cells', 'PMN'),
]
x_pos = np.arange(len(order42))
g_plot = [('HOXA9', '#D62728', '-o'), ('HOXA7', '#FF7F0E', '-s'), ('HOXB3', '#1F77B4', '--^'), ('HOXB6', '#17BECF', '--d'), ('MEIS1', '#9467BD', ':v')]
for gene, col, fmt in g_plot:
    vals = [df42.loc[df42['source']==raw, gene].median() for raw, _ in order42]
    axA.plot(x_pos, vals, fmt, color=col, lw=2.2, ms=6.5, label=gene)
axA.axvspan(1.5, 3.5, color='#FFF3CD', alpha=0.55, zorder=0)
axA.text(2.5, 10.6, 'HOXB silenced\nHOXA persists', ha='center', va='top', fontsize=8.5, color='#8A6D00', fontweight='bold')
axA.set_xticks(x_pos)
axA.set_xticklabels([s for _, s in order42], rotation=35, ha='right', fontsize=9)
axA.set_ylabel('Normalized Expression (log2, GPL570)')
axA.set_ylim(2.0, 11.2)
axA.set_title('A. Normal Myeloid Hierarchy: Asymmetric HOX Silencing (GSE42519)')
axA.legend(frameon=False, ncol=3, loc='lower left', fontsize=8.5)

# Panel B: GSE19429 Two-Wave MDS Progression (Healthy -> RARS -> RA -> RAEB1 -> RAEB2)
axB = fig.add_subplot(gs[0, 1])
stage_order = ['0_Healthy', '1_MDS_RARS', '2_MDS_RA', '3_MDS_RAEB1', '4_MDS_RAEB2']
stage_lbls = ['Healthy\n(n=17)', 'RARS\n(n=48)', 'RA\n(n=55)', 'RAEB-1\n(n=37)', 'RAEB-2\n(n=43)']
# Z-score relative to Healthy mean/sd to put genes on common progression scale
h_ref = df19[df19['Stage']=='0_Healthy']
genes_b = [('HOXA_mean', 'HOXA cluster', '#D62728', '-o'),
           ('HOXB_mean', 'HOXB cluster', '#1F77B4', '-s'),
           ('HOXB2', 'HOXB2 (early)', '#2CA02C', '--^'),
           ('MEIS1', 'MEIS1', '#9467BD', '--d'),
           ('HLF', 'HLF (normal HSC)', '#555555', ':x')]
xs = np.arange(len(stage_order))
for g, lbl, col, fmt in genes_b:
    mu, sd = h_ref[g].mean(), h_ref[g].std() + 1e-8
    meds = [(df19.loc[df19['Stage']==st, g].median() - mu) / sd for st in stage_order]
    sems = [df19.loc[df19['Stage']==st, g].std() / (sd * np.sqrt(max((df19['Stage']==st).sum(), 1))) for st in stage_order]
    axB.errorbar(xs, meds, yerr=sems, fmt=fmt, color=col, lw=2.2, ms=6.5, capsize=3, label=lbl)
axB.axhline(0, color='#BBBBBB', lw=1, ls=':')
axB.axvline(2.5, color='#D62728', lw=1.2, ls='--', alpha=0.6)
axB.text(2.58, 2.15, 'HR-MDS Inflection\nHOXA p=3.3e-7\nHOXB p=8.5e-5', fontsize=8.2, color='#B22222', fontweight='bold', va='top')
axB.set_xticks(xs)
axB.set_xticklabels(stage_lbls, fontsize=9)
axB.set_ylim(-2.55, 2.35)
axB.set_ylabel('Shift vs Healthy CD34+ (SD units)')
axB.set_title('B. Two-Wave HOX Escalation & HLF Collapse in MDS (GSE19429)')
axB.legend(frameon=False, loc='lower left', fontsize=8.3, ncol=2)

# Panel C: Same-Array Healthy -> MDS -> AML-MRC (GSE77750)
axC = fig.add_subplot(gs[1, 0])
df77_sub = df77[df77['Disease'].isin(['Healthy','MDS','AML_MRC'])].copy()
plot_genes_c = ['HOXA_mean', 'HOXA5', 'HOXA9', 'HOXB2', 'HOXB3', 'HOXB4']
m77 = df77_sub.melt(id_vars='Disease', value_vars=plot_genes_c, var_name='Gene', value_name='Expr')
pal_c = {'Healthy': '#4C72B0', 'MDS': '#DD8452', 'AML_MRC': '#C44E52'}
sns.boxplot(data=m77, x='Gene', y='Expr', hue='Disease', hue_order=['Healthy','MDS','AML_MRC'],
            palette=pal_c, ax=axC, width=0.68, fliersize=2.5, linewidth=1.1)
axC.set_xlabel('')
axC.set_ylabel('Normalized Expression (log2, Illumina HT-12)')
axC.set_title('C. Stepwise Escalation: Healthy (n=10) -> MDS (n=19) -> AML-MRC (n=10)')
axC.set_xticklabels(['HOXA\nmean\n(p=0.043)', 'HOXA5\n(p=0.030)', 'HOXA9\n(p=0.19)', 'HOXB2\n(p=0.007)', 'HOXB3\n(p=0.017*)', 'HOXB4\n(p=0.031*)'], fontsize=8.5)
axC.legend(title='', frameon=False, loc='upper right', fontsize=8.5)
axC.text(0.01, 0.02, '*AML-MRC vs Healthy Mann-Whitney p; others Kruskal-Wallis p (GSE77750)', transform=axC.transAxes, fontsize=7.8, color='#555555')

# Panel D: Inter-cluster HOXA-HOXB Coupling Collapse across AML Subtypes
axD = fig.add_subplot(gs[1, 1])
sel_grps = [
    ('GSE42519: Normal Myeloid Hierarchy', 'Normal Myeloid\nHierarchy'),
    ('TCGA-LAML: All AML', 'TCGA-LAML\n(All AML)'),
    ('BeatAML2: De Novo AML', 'BeatAML2\nDe Novo AML'),
    ('BeatAML2: NPM1-mut AML', 'BeatAML2\nNPM1-mut'),
    ('BeatAML2: AML-MRC / Prior-MDS', 'BeatAML2\nAML-MRC / sAML'),
    ('BeatAML2: TP53-mut AML', 'BeatAML2\nTP53-mut'),
    ('BeatAML2: KMT2A-rearranged AML', 'BeatAML2\nKMT2A-re'),
]
sub_c = df_coup.set_index('Cohort_Group').loc[[x[0] for x in sel_grps]].reset_index()
y_pos = np.arange(len(sel_grps))
h = 0.26
axD.barh(y_pos - h, sub_c['Intra_HOXA_rho'], height=h, color='#D62728', alpha=0.88, label='Intra-HOXA rho')
axD.barh(y_pos,     sub_c['Intra_HOXB_rho'], height=h, color='#1F77B4', alpha=0.88, label='Intra-HOXB rho')
axD.barh(y_pos + h, sub_c['Inter_HOXA_HOXB_rho'], height=h, color='#2CA02C', alpha=0.92, label='Inter-HOXA/HOXB rho')
axD.axvline(0, color='#333333', lw=0.9)
for i, v in enumerate(sub_c['Inter_HOXA_HOXB_rho']):
    off = 0.02 if v >= 0 else -0.02
    ha_a = 'left' if v >= 0 else 'right'
    axD.text(v + off, i + h, f'{v:+.2f}', va='center', ha=ha_a, fontsize=8.2, fontweight='bold', color='#1B5E20')
axD.set_yticks(y_pos)
axD.set_yticklabels([x[1] for x in sel_grps], fontsize=8.8)
axD.invert_yaxis()
axD.set_xlim(-0.30, 1.15)
axD.set_xlabel('Mean Pairwise Spearman Correlation (rho)')
axD.set_title('D. Collapse of Inter-Cluster HOXA-HOXB Coupling in High-Risk AML')
axD.legend(frameon=False, loc='upper center', bbox_to_anchor=(0.50, -0.13), ncol=3, fontsize=8.5)
axD.set_ylim(len(sel_grps)-0.3, -0.6)

fig.suptitle('Figure 1. HOXA/HOXB Family Dysregulation Across Normal Hematopoiesis, MDS Progression, and AML', fontsize=13.5, fontweight='bold', y=0.99)
save_fig(fig, 'fig1_normal_mds_aml_landscape.png')

# ==============================================================================
# FIGURE 2: AML 4-Quadrant HOX Perturbation, Genetics & Survival (BeatAML2 + TCGA)
# ==============================================================================
print('Generating Figure 2...', flush=True)
df_b = pd.read_csv(os.path.join(RES, 'beataml2_processed_unique.csv'))
df_bi = pd.read_csv(os.path.join(RES, 'beataml2_processed_initdx.csv'))
df_t = pd.read_csv(os.path.join(RES, 'tcga_laml_processed.csv'))
df_gs = pd.read_csv(os.path.join(RES, 'hox_gene_level_survival.csv'))
df_mut = pd.read_csv(os.path.join(RES, 'beataml2_hox_mutations.csv'))

fig = plt.figure(figsize=(15.5, 11.4))
gs = gridspec.GridSpec(2, 2, hspace=0.36, wspace=0.28)

# Panel A: 2D HOXA vs HOXB Scatter colored by Genetic Archetype (BeatAML 2.0, n=613)
axA = fig.add_subplot(gs[0, 0])
def driver_label(r):
    f = str(r.get('consensusAMLFusions', ''))
    if 'KMT2A' in f: return 'KMT2A-re'
    if 'CBFB-MYH11' in f or 'RUNX1-RUNX1T1' in f or 'PML-RARA' in f: return 'CBF / APL'
    if r.get('MUT_NPM1', 0) == 1: return 'NPM1-mut'
    if r.get('MUT_TP53', 0) == 1: return 'TP53-mut'
    if r.get('MUT_RUNX1', 0) == 1 or r.get('MUT_ASXL1', 0) == 1 or r.get('MUT_SRSF2', 0) == 1: return 'MDS-related (RUNX1/ASXL1/SRSF2)'
    return 'Other AML'
df_b['DriverCat'] = df_b.apply(driver_label, axis=1)
pal_drv = {
    'Other AML': '#D3D3D3',
    'NPM1-mut': '#D62728',
    'KMT2A-re': '#FF7F0E',
    'CBF / APL': '#1F77B4',
    'TP53-mut': '#9467BD',
    'MDS-related (RUNX1/ASXL1/SRSF2)': '#2CA02C',
}
for cat in ['Other AML', 'MDS-related (RUNX1/ASXL1/SRSF2)', 'TP53-mut', 'CBF / APL', 'NPM1-mut', 'KMT2A-re']:
    sub = df_b[df_b['DriverCat'] == cat]
    sz = 18 if cat == 'Other AML' else 32
    alp = 0.45 if cat == 'Other AML' else 0.85
    axA.scatter(sub['HOXA_score'], sub['HOXB_score'], s=sz, alpha=alp, color=pal_drv[cat], edgecolors='white', lw=0.3, label=f'{cat} (n={len(sub)})')
axA.axvline(df_b['HOXA_score'].median(), color='#333333', ls='--', lw=1.0)
axA.axhline(df_b['HOXB_score'].median(), color='#333333', ls='--', lw=1.0)
axA.set_xlim(-2.65, 1.75)
axA.set_ylim(-2.05, 2.35)
axA.text(0.98, 0.97, 'HOXA+HOXB+\n(NPM1/DNMT3A/FLT3)', transform=axA.transAxes, fontsize=8.1, fontweight='bold', color='#B22222', ha='right', va='top')
axA.text(0.98, 0.24, 'HOXA+HOXB-\n(KMT2A/TP53/MRC)\nWorst OS: 10.7m', transform=axA.transAxes, fontsize=8.0, fontweight='bold', color='#CC5500', ha='right', va='bottom')
axA.text(0.02, 0.97, 'HOXA-HOXB+\n(RUNX1/ASXL1/SRSF2\n19% priorMDS)', transform=axA.transAxes, fontsize=8.0, fontweight='bold', color='#1B5E20', ha='left', va='top')
axA.text(0.02, 0.24, 'HOXA-HOXB-\n(CBF/APL/CEBPA)', transform=axA.transAxes, fontsize=8.0, fontweight='bold', color='#104E8B', ha='left', va='bottom')
axA.set_xlabel('HOXA Cluster Score (z-score)')
axA.set_ylabel('HOXB Cluster Score (z-score)')
axA.set_title('A. Four-Quadrant HOXA/HOXB Architecture (BeatAML 2.0, n=613)')
axA.legend(frameon=True, facecolor='white', framealpha=0.92, fontsize=7.5, loc='lower center', ncol=2)

# Panel B: Mutation & AML-MRC Enrichment Heatmap across the 4 HOX Quadrants
axB = fig.add_subplot(gs[0, 1])
genes_hm = ['NPM1','FLT3','DNMT3A','IDH1','IDH2','TP53','RUNX1','ASXL1','SRSF2','STAG2','CEBPA','NRAS']
hm_df = df_mut.set_index('Gene').loc[[g for g in genes_hm if g in df_mut['Gene'].values], ['Pct_A+B+','Pct_A+B-','Pct_A-B+','Pct_A-B-']]
# Add AML-MRC and Prior-MDS rows!
mrc_row = {}
pmds_row = {}
for q, col in [('HOXA+HOXB+','Pct_A+B+'), ('HOXA+HOXB-','Pct_A+B-'), ('HOXA-HOXB+','Pct_A-B+'), ('HOXA-HOXB-','Pct_A-B-')]:
    sub = df_b[df_b['HOX_subtype']==q]
    mrc_row[col] = round(sub['specificDxAtAcquisition'].astype(str).str.contains('myelodysplasia', case=False).mean()*100, 1)
    pmds_row[col] = round((sub['priorMDS']=='y').mean()*100, 1)
hm_full = pd.concat([hm_df, pd.DataFrame([mrc_row, pmds_row], index=['AML-MRC Dx', 'Prior MDS'])])
hm_full.columns = ['HOXA+HOXB+\n(n=232)', 'HOXA+HOXB-\n(n=71)', 'HOXA-HOXB+\n(n=68)', 'HOXA-HOXB-\n(n=242)']
# Row-normalize for color contrast while displaying exact %
hm_norm = hm_full.div(hm_full.max(axis=1), axis=0)
sns.heatmap(hm_norm, annot=hm_full.map(lambda v: f'{v:.1f}%'), fmt='', cmap='YlOrRd', cbar_kws={'label': 'Relative Enrichment (Row-scaled)'},
            linewidths=0.6, linecolor='white', ax=axB, annot_kws={'fontsize': 8.3})
axB.set_title('B. Driver Mutations & MDS-Related Enrichment by HOX Quadrant')
axB.set_ylabel('')
axB.tick_params(axis='x', labelsize=8.8)

# Panel C: 3' -> 5' Collinear Gene-Level Prognostic Gradient (BeatAML 2.0 + TCGA-LAML)
axC = fig.add_subplot(gs[1, 0])
g_order = ['HOXA1','HOXA2','HOXA3','HOXA4','HOXA5','HOXA6','HOXA7','HOXA9','HOXA10','HOXA11','HOXA13',
           'HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','HOXB7','HOXB8','HOXB9','MEIS1']
gs_sub = df_gs.set_index('Gene').loc[g_order].reset_index()
xi = np.arange(len(g_order))
axC.axhline(1.0, color='#444444', ls='--', lw=1.0)
axC.plot(xi[:11], gs_sub['BeatAML_HR'].iloc[:11], '-o', color='#D62728', lw=2.2, ms=6, label='BeatAML 2.0 InitDx (n=444)')
axC.plot(xi[11:19], gs_sub['BeatAML_HR'].iloc[11:19], '-o', color='#D62728', lw=2.2, ms=6)
axC.plot(xi[:11], gs_sub['TCGA_HR'].iloc[:11], '--s', color='#1F77B4', lw=2.0, ms=5.5, label='TCGA-LAML (n=149)')
axC.plot(xi[11:19], gs_sub['TCGA_HR'].iloc[11:19], '--s', color='#1F77B4', lw=2.0, ms=5.5)
axC.scatter([19], [gs_sub['BeatAML_HR'].iloc[19]], color='#D62728', s=55, zorder=5)
axC.scatter([19], [gs_sub['TCGA_HR'].iloc[19]], color='#1F77B4', marker='s', s=55, zorder=5)
axC.axvline(10.5, color='#888888', ls=':', lw=1.2)
axC.axvline(18.5, color='#888888', ls=':', lw=1.2)
axC.axvspan(6.5, 9.5, color='#FADBD8', alpha=0.55, zorder=0)
axC.text(8.0, 1.61, 'Prognostic Peak: HOXA7/A9/A10\nBeatAML p=4.6e-4 | TCGA p=1.4e-3', ha='center', va='top', fontsize=8.0, color='#900C3F', fontweight='bold')
axC.set_xticks(xi)
axC.set_xticklabels(g_order, rotation=55, ha='right', fontsize=8.3)
axC.set_ylabel('Univariate OS Hazard Ratio (per 1 SD)')
axC.set_ylim(0.82, 1.65)
axC.set_title("C. 3' to 5' Positional Prognostic Gradient Along HOXA/HOXB Loci")
axC.legend(frameon=False, loc='lower left', fontsize=8.5)

# Panel D: Kaplan-Meier Curves in NPM1-WT BeatAML 2.0 (n=323) & TCGA-LAML (n=149)
axD = fig.add_subplot(gs[1, 1])
sb_wt = df_bi[(df_bi['MUT_NPM1'].fillna(0)==0) & (df_bi['OS_months']>0)].dropna(subset=['OS_months','OS_event','HOXA9_log']).copy()
med9 = sb_wt['HOXA9_log'].median()
sb_wt['grp'] = np.where(sb_wt['HOXA9_log'] >= med9, 'HOXA9 High', 'HOXA9 Low')
_, p_lr_b = survdiff(sb_wt['OS_months'].values, sb_wt['OS_event'].values, sb_wt['grp'].values)
for grp_lbl, col, ls in [('HOXA9 High', '#D62728', '-'), ('HOXA9 Low', '#1F77B4', '-')]:
    s = sb_wt[sb_wt['grp']==grp_lbl]
    sf = SurvfuncRight(s['OS_months'].values, s['OS_event'].values)
    axD.step(sf.surv_times, sf.surv_prob, where='post', color=col, lw=2.3, ls=ls,
             label=f'BeatAML NPM1-WT: {grp_lbl} (n={len(s)}, med={sf.quantile(0.5):.1f}m)')
# Overlay TCGA-LAML HOXA High vs Low (dashed)
st = df_t[(df_t['OS_months']>0)].dropna(subset=['OS_months','OS_event','HOXA_score']).copy()
st['grp'] = np.where(st['HOXA_score'] >= st['HOXA_score'].median(), 'HOXA High', 'HOXA Low')
_, p_lr_t = survdiff(st['OS_months'].values, st['OS_event'].values, st['grp'].values)
for grp_lbl, col in [('HOXA High', '#FF7F0E'), ('HOXA Low', '#17BECF')]:
    s = st[st['grp']==grp_lbl]
    sf = SurvfuncRight(s['OS_months'].values, s['OS_event'].values)
    axD.step(sf.surv_times, sf.surv_prob, where='post', color=col, lw=1.9, ls='--',
             label=f'TCGA-LAML: {grp_lbl} (n={len(s)}, med={sf.quantile(0.5):.1f}m)')
axD.set_xlim(0, 60)
axD.set_ylim(0, 1.03)
axD.set_xlabel('Overall Survival (Months)')
axD.set_ylabel('Survival Probability')
axD.set_title('D. Overall Survival Stratification (BeatAML2 NPM1-WT & TCGA-LAML)')
axD.text(0.54, 0.50, f'BeatAML NPM1-WT:\nLog-rank p = {p_lr_b:.2e}\nCox HR = 1.43 (p=2.7e-6)\n\nTCGA-LAML:\nLog-rank p = {p_lr_t:.2e}\nCox HR = 1.38 (p=3.1e-3)',
         transform=axD.transAxes, fontsize=8.3, bbox=dict(boxstyle='round,pad=0.35', facecolor='#FAFAFA', edgecolor='#CCCCCC'))
axD.legend(frameon=False, loc='upper right', fontsize=8.0)

fig.suptitle('Figure 2. HOXA/HOXB Subtypes, Driver Mutations, and Clinical Outcomes in Adult AML', fontsize=13.5, fontweight='bold', y=0.99)
save_fig(fig, 'fig2_aml_hox_subtypes_clinical.png')

# ==============================================================================
# FIGURE 4: Cytopenias, Erythroid Suppression & Multi-Cohort HMA Resistance
# ==============================================================================
print('Generating Figure 4...', flush=True)
df_gb = pd.read_csv(os.path.join(RES, 'beataml2_gene_level_blood_corrs.csv'))
df_bio = pd.read_csv(os.path.join(RES, 'beataml2_hox_biology_corrs.csv'))
df274 = pd.read_csv(os.path.join(RES, 'gse274999_aza_processed.csv'))

# Reload GSE272173 paired data for Panel C
import json
maps = json.load(open(os.path.join(ROOT, 'data', 'gene_id_maps.json')))
ensg2sym = maps['ensg_to_sym']
raw272 = pd.read_csv(os.path.join(ROOT, 'data', 'geo', 'GSE272173', 'GSE272173_count.txt.gz'), sep=None, engine='python')
raw272['gene'] = raw272['ENSG'].astype(str).str.split('.').str[0].map(ensg2sym)
sc272 = [c for c in raw272.columns if c not in ('ENSG','gene')]
lib272 = raw272[sc272].sum(axis=0)
cpm272 = np.log2(raw272.dropna(subset=['gene']).groupby('gene')[sc272].sum().div(lib272, axis=1) * 1e6 + 1.0).T
cpm272['time'] = np.where(cpm272.index.str.contains('post', case=False), 'post-AZA', 'pre-AZA')
cpm272['patient'] = cpm272.index.str.replace('_pre','').str.replace('_post','')
paired272 = sorted(set(cpm272.loc[cpm272['time']=='pre-AZA','patient']) & set(cpm272.loc[cpm272['time']=='post-AZA','patient']))

fig = plt.figure(figsize=(15.5, 11.4))
gs = gridspec.GridSpec(2, 2, hspace=0.38, wspace=0.30)

# Panel A: MDS CD34+ HOXA vs Erythroid Program Suppression (GSE19429, n=183 MDS)
axA = fig.add_subplot(gs[0, 0])
mds19 = df19[df19['Stage']!='0_Healthy'].copy()
sc_colors = mds19['RiskTier'].map({'1_LowRisk_MDS(RA/RARS)': '#4C72B0', '2_HighRisk_MDS(RAEB1/2)': '#D62728'})
axA.scatter(mds19['HOXA_score'], mds19['KLF1'], c=sc_colors, alpha=0.72, s=34, edgecolors='white', lw=0.4)
# Fit trendline
m_sl, b_ic = np.polyfit(mds19['HOXA_score'], mds19['KLF1'], 1)
xx = np.linspace(mds19['HOXA_score'].min(), mds19['HOXA_score'].max(), 100)
axA.plot(xx, m_sl*xx + b_ic, color='#222222', lw=2.0, ls='--')
from matplotlib.lines import Line2D
leg_a = [Line2D([0],[0],marker='o',color='w',markerfacecolor='#4C72B0',ms=7,label='Low-Risk MDS (RA/RARS, n=103)'),
         Line2D([0],[0],marker='o',color='w',markerfacecolor='#D62728',ms=7,label='High-Risk MDS (RAEB1/2, n=80)')]
axA.legend(handles=leg_a, frameon=False, loc='upper right', fontsize=8.3)
axA.text(0.04, 0.06, 'MDS CD34+ Correlations (n=183):\n• HOXA vs KLF1:   rho = -0.51 (p=2.1e-13)\n• HOXA vs GATA1: rho = -0.48 (p=4.4e-12)\n• HOXA vs HBB:    rho = -0.43 (p=1.0e-09)\n• HOXA vs CD34:   rho = +0.57 (p=4.9e-17)',
         transform=axA.transAxes, fontsize=8.2, bbox=dict(boxstyle='round,pad=0.35', facecolor='#FFF9F0', edgecolor='#E0C097'))
axA.set_xlabel('HOXA Cluster Score in MDS CD34+ HSPCs (GSE19429)')
axA.set_ylabel('KLF1 (Master Erythroid TF, log2)')
axA.set_title('A. HOXA Hyperactivation Extinguishes Erythroid Program in MDS')

# Panel B: AML Gene-Level Blood Counts & Blast Burden Heatmap (BeatAML 2.0 InitDx, n=448)
axB = fig.add_subplot(gs[0, 1])
gb_genes = ['HOXA1','HOXA3','HOXA5','HOXA7','HOXA9','HOXA10','HOXA11','HOXA13','HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','HOXB8','MEIS1','PBX3']
gb_sub = df_gb.set_index('Gene').loc[gb_genes, ['Hb_rho','Plt_rho','ANC_rho','WBC_rho','BM_Blasts_rho']]
gb_p   = df_gb.set_index('Gene').loc[gb_genes, ['Hb_p','Plt_p','ANC_p','WBC_p','BM_Blasts_p']]
gb_sub.columns = ['Hemoglobin', 'Platelets', 'ANC', 'WBC', 'BM Blasts %']
ann_b = gb_sub.copy().astype(str)
for r_i in range(gb_sub.shape[0]):
    for c_i in range(gb_sub.shape[1]):
        rv = gb_sub.iloc[r_i, c_i]
        pv = gb_p.iloc[r_i, c_i]
        st = '***' if pv < 0.001 else ('**' if pv < 0.01 else ('*' if pv < 0.05 else ''))
        ann_b.iloc[r_i, c_i] = f'{rv:+.2f}{st}'
sns.heatmap(gb_sub, annot=ann_b, fmt='', cmap='RdBu_r', center=0, vmin=-0.42, vmax=0.42,
            linewidths=0.5, linecolor='white', ax=axB, annot_kws={'fontsize': 7.8},
            cbar_kws={'label': 'Spearman rho'})
axB.set_title('B. HOX Positional Split: Blood Counts vs Blast Burden (BeatAML2)')
axB.set_ylabel('')

# Panel C: Paired Pre -> Post-Azacitidine Shifts (GSE272173, n=14 MDS pairs)
axC = fig.add_subplot(gs[1, 0])
genes_c = ['HOXA9', 'HOXB2', 'CDA', 'SAMHD1']
deltas = {}
pvals_c = {}
for g in genes_c:
    v_pre = cpm272[cpm272['time']=='pre-AZA'].set_index('patient').loc[paired272, g]
    v_post = cpm272[cpm272['time']=='post-AZA'].set_index('patient').loc[paired272, g]
    deltas[g] = (v_post - v_pre).values
    pvals_c[g] = stats.wilcoxon(v_pre, v_post).pvalue
df_d = pd.DataFrame(deltas).melt(var_name='Gene', value_name='Delta_log2CPM')
pal_d = {'HOXA9': '#1F77B4', 'HOXB2': '#5B9BD5', 'CDA': '#D62728', 'SAMHD1': '#FF7F0E'}
sns.boxplot(data=df_d, x='Gene', y='Delta_log2CPM', palette=pal_d, width=0.52, fliersize=0, ax=axC, boxprops={'alpha':0.75})
sns.stripplot(data=df_d, x='Gene', y='Delta_log2CPM', color='#222222', size=4.8, alpha=0.75, jitter=0.12, ax=axC)
axC.axhline(0, color='#333333', ls='--', lw=1.1)
for i, g in enumerate(genes_c):
    q95 = np.percentile(deltas[g], 95)
    ymax = min(max(np.max(deltas[g]), q95), 4.6) + 0.35
    axC.text(i, ymax, f'p={pvals_c[g]:.3f}', ha='center', va='bottom', fontsize=8.8, fontweight='bold',
             color='#B22222' if np.median(deltas[g])>0 else '#104E8B')
axC.set_ylabel('Post-AZA minus Pre-AZA (log2 CPM)')
axC.set_xlabel('')
axC.set_ylim(-4.2, 5.8)
axC.set_title('C. Paired Pre->Post-AZA Shift in MDS CD34+ (GSE272173, n=14 pairs)')
axC.text(0.02, 0.03, 'AZA suppresses HOXA9/HOXB2 while selecting for CDA+/SAMHD1+ resistance', transform=axC.transAxes, fontsize=8.0, color='#444444')

# Panel D: Multi-Cohort HMA Resistance Biomarker ROC AUC Comparison (GSE77750 + GSE274999 + BeatAML2 HMA Axis)
axD = fig.add_subplot(gs[1, 1])
# Plot BeatAML2 correlation of HOXA_score & HOXB_score with HMA-metabolism & apoptosis/lineage markers!
bio_ord = ['MEIS1','PBX3','UCK2','UCK1','ADGRG1','HLF','BCL2','MCL1','SAMHD1','CDA','S100A9','CD14','CD34']
bio_sub = df_bio.set_index('Gene').loc[[g for g in bio_ord if g in df_bio['Gene'].values]]
y_b = np.arange(len(bio_sub))
axD.barh(y_b - 0.18, bio_sub['rho_HOXA'], height=0.35, color='#D62728', alpha=0.88, label='HOXA cluster rho')
axD.barh(y_b + 0.18, bio_sub['rho_HOXB'], height=0.35, color='#1F77B4', alpha=0.88, label='HOXB cluster rho')
axD.axvline(0, color='#333333', lw=1.0)
axD.set_yticks(y_b)
axD.set_yticklabels(bio_sub.index, fontsize=8.8)
axD.invert_yaxis()
axD.set_xlim(-0.45, 0.92)
axD.set_xlabel('Spearman rho in BeatAML 2.0 (n=613)')
axD.set_title('D. HOXA/HOXB Link to HMA-Metabolism, Apoptosis & Monocytic Axes')
axD.legend(frameon=False, loc='center right', bbox_to_anchor=(0.99, 0.56), fontsize=8.4)
axD.text(0.38, 0.05, 'GSE77750 AZA Failure (PD vs Resp):\n• HOXB2 high: AUC=0.79 (p=0.028)\n• CDA high:   AUC=0.77 (p=0.038)\n\nGSE274999 AZA (MDS/AML CD34+):\n• MEIS1 high -> Resp (p=0.005)\n• UCK1 high  -> Resp (p=0.013)\n• BCL2/SAMHD1 high -> NonResp\n  (p=0.003 / p=0.021)',
         transform=axD.transAxes, fontsize=7.8, va='bottom', bbox=dict(boxstyle='round,pad=0.35', facecolor='#F4F8FB', edgecolor='#90B4CE'))

fig.suptitle('Figure 4. HOXA/HOXB Links to Erythroid Suppression, Cytopenias, and HMA Resistance', fontsize=13.5, fontweight='bold', y=0.99)
save_fig(fig, 'fig4_cytopenias_and_hma_resistance.png')

print('ALL Figures 1, 2, 4 generated successfully!', flush=True)
