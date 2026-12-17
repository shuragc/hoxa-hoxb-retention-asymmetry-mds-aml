import os
import warnings
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import matplotlib.gridspec as gridspec
import seaborn as sns

warnings.filterwarnings('ignore')

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(BASE, 'results')
SUB = os.path.join(BASE, 'submission_haematologica')
SUB_FIG = os.path.join(SUB, 'figures')
os.makedirs(SUB_FIG, exist_ok=True)

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'DejaVu Sans'],
    'axes.edgecolor': '#333333',
    'axes.linewidth': 0.9,
    'figure.dpi': 300,
})

# =============================================================================
# 1. GRAPHICAL ABSTRACT (16:9 Publication-Grade Panoramic Mechanistic Schematic)
# =============================================================================
fig = plt.figure(figsize=(16.5, 9.2), facecolor='white')
ax = fig.add_axes([0.01, 0.01, 0.98, 0.98])
ax.set_xlim(0, 100)
ax.set_ylim(0, 56)
ax.axis('off')

# Top Banner
banner = FancyBboxPatch((1.0, 50.2), 98.0, 4.9, boxstyle='round,pad=0.3,rounding_size=0.8',
                        facecolor='#102A43', edgecolor='none')
ax.add_patch(banner)
ax.text(50, 53.35, 'Differentiation-Uncoupled HOXA/HOXB Retention & Epigenetic Locus Asymmetry in MDS and AML',
        ha='center', va='center', fontsize=14.2, fontweight='bold', color='white')
ax.text(50, 51.25, 'Panoramic Multi-Omics Atlas: 19 Cohorts  |  >3,200 Bulk Clinical/Drug Profiles  |  159,751 Single Cells  |  North America, Europe & Asia',
        ha='center', va='center', fontsize=9.6, color='#BCCCDC', fontweight='bold')

def add_card(x, y, w, h, title, title_bg, body_bg, border_col, lines, title_fs=9.8, body_fs=8.0):
    box = FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.25,rounding_size=0.8',
                         facecolor=body_bg, edgecolor=border_col, linewidth=1.35)
    ax.add_patch(box)
    hdr_h = 3.2
    hdr = FancyBboxPatch((x, y + h - hdr_h), w, hdr_h, boxstyle='round,pad=0.25,rounding_size=0.7',
                         facecolor=title_bg, edgecolor=border_col, linewidth=1.0)
    ax.add_patch(hdr)
    ax.text(x + w/2, y + h - hdr_h/2, title, ha='center', va='center',
            fontsize=title_fs, fontweight='bold', color='white')
    cur_y = y + h - hdr_h - 1.5
    step = (h - hdr_h - 1.8) / max(len(lines), 1)
    for ln, bold, col in lines:
        ax.text(x + 1.1, cur_y, ln, ha='left', va='top', fontsize=body_fs,
                fontweight='bold' if bold else 'normal', color=col)
        cur_y -= step

def add_arrow(x1, y1, x2, y2, col='#334E68', lw=2.2, rad=0.0):
    arr = FancyArrowPatch((x1, y1), (x2, y2),
                          connectionstyle=f'arc3,rad={rad}',
                          arrowstyle='-|>,head_length=7.5,head_width=4.8',
                          color=col, linewidth=lw, zorder=5)
    ax.add_patch(arr)

# --- ROW 1 (Top Progression Continuum: 3 Cards) ---
add_card(1.5, 31.2, 29.0, 17.2,
         '1. Normal Hematopoiesis & Aging',
         '#1D4E89', '#F0F6FC', '#1D4E89',
         [
             ('Asymmetric Physiological Silencing:', True, '#102A43'),
             ('• HOXB2/B3/B6 off before CMP/GMP', False, '#243B53'),
             ('• HOXA7/A9/A10 persist to GMP → PMN off', False, '#243B53'),
             ('Healthy Aging vs MDS (11-Donor scRNA):', True, '#102A43'),
             ('• Aging causes mild HSC HOX drift (HLF intact)', False, '#243B53'),
             ('• HOXB2 is MDS-specific (zero aging drift)', False, '#0B4F6C'),
         ])

add_card(35.0, 31.2, 30.0, 17.2,
         '2. Two-Wave MDS & Cytopenia Segregation',
         '#B85D00', '#FFF8F0', '#B85D00',
         [
             ('Wave 1 (LR-MDS): HOXB2/B4↑, MEIS1↑, HLF↓↓', True, '#7C2D12'),
             ('Wave 2 (HR-MDS): HOXA3/7/9/10↑, KLF1/GATA1↓', True, '#7C2D12'),
             ('Blast-Independent Clinical Cytopenias (GSE58831):', True, '#102A43'),
             ('• Platelets ↓↓ via HOXB (A−B adj p=3.8e-4; Mk LMM)', False, '#243B53'),
             ('• Anemia/RBC-TD via HLF loss (adj p=0.017)', False, '#243B53'),
             ('• STAG2 co-activates A+B; KLF1↓→LFS/OS (adj p=0.02)', False, '#243B53'),
         ])

add_card(69.5, 31.2, 29.0, 17.2,
         '3. Epigenetic TAD Switch & Decoupling',
         '#6A1B9A', '#FAF5FF', '#6A1B9A',
         [
             ('HOXA6 | HOXA7 CTCF TAD Switch (TCGA 450K):', True, '#4A148C'),
             ('• 3\' HOXA1–6 (ρ=-0.17) vs 5\' HOXA7–11 (ρ=-0.73)', False, '#243B53'),
             ('• Quadrant methylome: HOXB5 β 0.68 vs 0.31', False, '#243B53'),
             ('• DNMT3B drives A−B asymmetry (3 cohorts)', False, '#243B53'),
             ('Real-Time Paired MDS→sAML (GSE205490):', True, '#4A148C'),
             ('• Same-patient HOXA↑ (p=5e-6) / HOXB↓ (p=8e-7)', False, '#243B53'),
         ])

add_arrow(30.9, 39.8, 34.6, 39.8, col='#1D4E89')
add_arrow(65.4, 39.8, 69.1, 39.8, col='#B85D00')

# --- ROW 2 (Middle Single-Cell Bifurcation + Epigenetic SAMHD1 Loop) ---
# Left-Bottom: Prim-HOX vs DU-HOX Single-Cell Fork
add_card(1.5, 3.2, 46.0, 24.4,
         '4. Single-Cell Bifurcation of HOX-High AML (159,751 Cells; Donor-Level LMM)',
         '#00695C', '#F2FBF9', '#00695C',
         [
             ('Donor-Level LMM Hallmarks (GSE116256): Primitive HSC/Prog NS (p>0.10);', True, '#004D40'),
             ('ONLY Differentiated GMP/ProMono/Mono/cDC retain 18–70× HOX (p=0.004–0.045)', True, '#004D40'),
             ('• Persists in NPM1-WT (16× HOXB, p=7e-26); TP53-mut shows HOXA+HOXB−', False, '#102A43'),
             ('• Open cis-lncRNAs HOXB-AS3 (23% vs 0%) & HOXA-AS3 along myeloid pseudotime', False, '#102A43'),
             ('────────────────────────────────────────────────────────────────────', False, '#80CBC4'),
             ('ARM A: Prim-HOX (HSC/Prog-like; BCL2+, HOX+)', True, '#1565C0'),
             ('  • Worst chemo CR (58.5%, mOS 7.5m) → Hypersensitive to Venetoclax (AUC 87.8)', False, '#102A43'),
             ('  • Optimal front-line: VEN+HMA or Menin-i (monitor BCL2L1/HLF/SAMHD1 escape)', False, '#1565C0'),
             ('ARM B: DU-HOX (ProMono/Mono-like; HOX+ / MCL1↑ / CDA↑ / SAMHD1↑)', True, '#B71C1C'),
             ('  • BeatAML2 (US): >2× Venetoclax resistance (AUC 179 vs 88, 13-mut adj p=5.3e-8)', False, '#102A43'),
             ('  • FIMM (Europe, 515 drugs; 78 shared r=+0.43): Direct AZA + BCL-2i dual resistance', False, '#B71C1C'),
         ], body_fs=7.9)

# Right-Bottom: Precision Rescue & Epigenetic SAMHD1 Loop
add_card(51.5, 15.6, 47.0, 12.0,
         '5. Transatlantic Mutation-Independent Rescue of DU-HOX (US + Europe)',
         '#004D40', '#ECFDF5', '#004D40',
         [
             ('Conserved Actionable Vulnerabilities (BeatAML 2.0 MV OLS + FIMM 515-Drug):', True, '#004D40'),
             ('• Direct MCL-1i (A-1210477, p=0.048) & CDK9i (AT7519, SNS-032, PHA-793887)', False, '#102A43'),
             ('• Chromatin Remodelers: HDACi (Panobinostat, Romidepsin, Entinostat) & BETi (JQ1/OTX-015)', False, '#102A43'),
             ('• Signaling Blockade: MEKi (Selumetinib, Trametinib for HOXA−HOXB+), Dasatinib (adj p=8e-4)', False, '#102A43'),
         ], body_fs=7.9)

add_card(51.5, 3.2, 47.0, 11.2,
         '6. Epigenetic SAMHD1 Self-Resistance Loop & Real-World VEN+HMA OS',
         '#B71C1C', '#FFF5F5', '#B71C1C',
         [
             ('• TCGA 450K: SAMHD1 promoter cis-methylated (β=0.40, ρ=-0.31, p=4.2e-5)', False, '#102A43'),
             ('• Paired Pre→Post AZA (GSE272173): HOXA9/B2↓ & HLF↑, BUT CDA↑ (p=0.002) & SAMHD1↑ (p=0.013)', False, '#7F1D1D'),
             ('• Real-World Finland VEN+HMA (N=74 Sorted Blasts): SAMHD1 independently worsens OS', True, '#B71C1C'),
             ('  (adj HR=1.46, p=0.012); SAMHD1+BCL2L1+BCL2 lifts OS C-index 0.573→0.666 (LRT p=0.0056)', True, '#7F1D1D'),
         ], body_fs=7.85)

# Connecting vertical/horizontal arrows
add_arrow(84.0, 30.8, 84.0, 28.0, col='#6A1B9A')
add_arrow(49.5, 30.8, 24.5, 28.0, col='#B85D00', rad=0.08)
add_arrow(47.9, 21.5, 51.1, 21.5, col='#00695C')
add_arrow(47.9, 8.8, 51.1, 8.8, col='#B71C1C')

# Bottom compact clinical footnote
ax.text(50, 1.1, 'Two-Compartment Resistance Model: Unsorted monocytic DU-HOX subclones evade Venetoclax/AZA via MCL1/CDA/SAMHD1 (rescued by MCL-1i/CDK9i/HDACi/MEKi/Dasatinib),'
        ' while sorted primitive CD34+ LSCs evade combination VEN+HMA via SAMHD1 + BCL2L1 (BCL-XL) + HLF (actionable via Cedazuridine/SAMHD1-targeting + BCL-XL inhibition).',
        ha='center', va='center', fontsize=7.6, style='italic', color='#334E68')

out_ga = os.path.join(SUB_FIG, 'Graphical_Abstract.png')
fig.savefig(out_ga, dpi=300, bbox_inches='tight')
plt.close(fig)
print('SAVED Graphical Abstract ->', out_ga)

# =============================================================================
# 2. ONLINE SUPPLEMENTARY FIGURE S3: Reviewer Sensitivity Audits
#    (A) Head-to-Head Venetoclax Benchmark, (B) VG-Hierarchy+13Mut Adjusted Drug Independence,
#    (C) Finland VEN+HMA Incremental C-index & Joint Cox
# =============================================================================
h2h = pd.read_csv(os.path.join(RES, 'haematologica_venetoclax_head2head.csv'))
mv_vg = pd.read_csv(os.path.join(RES, 'haematologica_vg_mono_adjusted_drugs.csv'))
fin_c = pd.read_csv(os.path.join(RES, 'haematologica_finland_joint_cox_cindex.csv'))

fig2 = plt.figure(figsize=(18.2, 6.0), facecolor='white')
gs2 = gridspec.GridSpec(1, 3, figure=fig2, wspace=0.52, width_ratios=[1.12, 1.15, 0.98])

# Panel A: Head-to-Head Venetoclax AUROC (All AML vs HOX-high)
ax1 = fig2.add_subplot(gs2[0, 0])
h2h_p = h2h.sort_values('AUROC_HOXhigh', ascending=True).reset_index(drop=True)
y1 = np.arange(len(h2h_p))
h = 0.36
ax1.axvline(0.5, color='#555555', ls='--', lw=0.9)
ax1.barh(y1 - h/2, h2h_p['AUROC_All'], height=h, color='#90A4AE', label='All AML (N=303)', edgecolor='#333333', lw=0.45)
ax1.barh(y1 + h/2, h2h_p['AUROC_HOXhigh'], height=h, color='#00695C', label='HOX-High AML (N=169)', edgecolor='#333333', lw=0.45)
for i, r in h2h_p.iterrows():
    ax1.text(r['AUROC_HOXhigh'] + 0.012, i + h/2, f'{r["AUROC_HOXhigh"]:.2f}', va='center', ha='left', fontsize=7.5, fontweight='bold', color='#004D40')
short_lbl = {
    'HMA_Ven_Escape (MCL1+CDA+SAMHD1-BCL2)': 'HMA_Ven_Escape\n(MCL1+CDA+SAMHD1−BCL2)',
    'DU_HOX_full (scRNA+Mech)': 'DU-HOX (Full)',
    'DU_HOX_min (10-gene)': 'DU-HOX (10-gene)',
    'van Galen Mono+ProMono vs HSC+Prog': 'VG Mono/ProMono vs Prim',
    'van Galen Monocyte-like': 'VG Monocyte-like',
    'van Galen Promono-like': 'VG ProMono-like',
    'van Galen Mono+Promono mean': 'VG Mono+ProMono Mean',
    'MCL1 - BCL2': 'MCL1 − BCL2',
    'Bulk HOXA9': 'Bulk HOXA9 (Inversed)',
}
ax1.set_yticks(y1)
ax1.set_yticklabels([short_lbl.get(x, x) for x in h2h_p['Feature']], fontsize=7.8)
ax1.set_xlim(0.15, 0.98)
ax1.set_xlabel('Venetoclax Resistance AUROC')
ax1.set_title('A. Head-to-Head Venetoclax Prediction\n(BeatAML 2.0)', fontweight='bold', loc='left', fontsize=10.2)
ax1.legend(loc='lower right', fontsize=7.6, frameon=True)
sns.despine(ax=ax1)

# Panel B: Hierarchy (VG Mono+ProMono+HSC) + 13 Mutations + ELN2017 Adjusted Residual Effects in HOX-High AML
ax2 = fig2.add_subplot(gs2[0, 1])
sel_b = [
    ('Venetoclax', 'HMA_Ven_Escape_z', 'Venetoclax (HMA_Ven_Escape)'),
    ('Selumetinib (AZD6244)', 'HMA_Ven_Escape_z', 'Selumetinib (HMA_Ven_Escape)'),
    ('Trametinib (GSK1120212)', 'HMA_Ven_Escape_z', 'Trametinib (HMA_Ven_Escape)'),
    ('Idelalisib', 'HMA_Ven_Escape_z', 'Idelalisib (HMA_Ven_Escape)'),
    ('Dasatinib', 'HMA_Ven_Escape_z', 'Dasatinib (HMA_Ven_Escape)'),
    ('Dasatinib', 'DU_HOX_full', 'Dasatinib (DU-HOX Full)'),
    ('Idelalisib', 'DU_HOX_full', 'Idelalisib (DU-HOX Full)'),
    ('Selumetinib (AZD6244)', 'DU_HOX_full', 'Selumetinib (DU-HOX Full)'),
]
b_rows = []
for dr, pr, lb in sel_b:
    sub = mv_vg[(mv_vg['Scope'] == 'HOX_high') & (mv_vg['Drug'] == dr) & (mv_vg['Predictor'] == pr)]
    if len(sub):
        r = sub.iloc[0]
        b_rows.append({'Label': lb, 'Beta': r['Beta_adj_VG_Mut_ELN'], 'SE': r['SE'], 'p': r['p_adj_VG_Mut_ELN']})
bdf = pd.DataFrame(b_rows).sort_values('Beta', ascending=True).reset_index(drop=True)
y2 = np.arange(len(bdf))
ax2.axvline(0, color='#333333', ls='--', lw=0.9)
for i, r in bdf.iterrows():
    col = '#C62828' if r['Beta'] > 0 else '#00695C'
    alpha = 0.95 if r['p'] < 0.05 else 0.50
    ax2.errorbar(r['Beta'], i, xerr=1.96*r['SE'], fmt='o', color=col, ecolor=col, elinewidth=1.8, capsize=3.0, markersize=6.5, alpha=alpha)
    ps = f'p={r["p"]:.1e}' if r['p'] < 0.001 else f'p={r["p"]:.3f}'
    tx = max(r['Beta'] + 1.96*r['SE'] + 2.0, 2.8)
    ax2.text(tx, i, f'{r["Beta"]:+.1f} ({ps})', va='center', ha='left', fontsize=7.5, color=col, fontweight='bold' if r['p'] < 0.05 else 'normal')
ax2.set_yticks(y2)
ax2.set_yticklabels(bdf['Label'], fontsize=7.8)
ax2.set_xlim(-58, 72)
ax2.set_xlabel('Adjusted AUC β (95% CI)\n[Adj: VG Mono+ProMono+HSC + 13 Muts + ELN]')
ax2.set_title('B. Residual Drug Effects Beyond\nMonocytic Deconvolution (HOX-High)', fontweight='bold', loc='left', fontsize=10.2)
sns.despine(ax=ax2)

# Panel C: Finland VEN+HMA Incremental C-index
ax3 = fig2.add_subplot(gs2[0, 2])
mod_ord = [
    ('Clinical_Base (TP53+HRkar+NPM1)', 'Clinical Base\n(TP53+HRkar\n+NPM1)'),
    ('Base + SAMHD1', 'Base +\nSAMHD1'),
    ('Base + SAMHD1 + BCL2L1', 'Base +\nSAMHD1 +\nBCL2L1'),
    ('Base + SAMHD1 + BCL2L1 + BCL2', 'Base +\nSAMHD1 +\nBCL2L1+BCL2'),
]
cvals = [fin_c[fin_c['Model'] == m]['C_index'].iloc[0] for m, _ in mod_ord]
clbls = [l for _, l in mod_ord]
x3 = np.arange(len(cvals))
cols3 = ['#90A4AE', '#1E88E5', '#E65100', '#B71C1C']
bars = ax3.bar(x3, cvals, width=0.56, color=cols3, edgecolor='#333333', lw=0.7)
for i, v in enumerate(cvals):
    ax3.text(i, v + 0.006, f'{v:.3f}', ha='center', va='bottom', fontsize=8.4, fontweight='bold', color='#102A43')
ax3.annotate('LRT χ²=6.58\np=0.010', xy=(1, cvals[1] + 0.022), xytext=(0.45, 0.70),
             fontsize=7.6, fontweight='bold', color='#1565C0', ha='center',
             arrowprops=dict(arrowstyle='->', color='#1565C0', lw=1.0))
ax3.annotate('ΔC = +0.093\nLRT χ²=12.6\np=0.0056', xy=(3, cvals[3] + 0.022), xytext=(2.25, 0.715),
             fontsize=7.6, fontweight='bold', color='#B71C1C', ha='center',
             arrowprops=dict(arrowstyle='->', color='#B71C1C', lw=1.0))
ax3.set_xticks(x3)
ax3.set_xticklabels(clbls, fontsize=7.4)
ax3.set_ylim(0.48, 0.765)
ax3.set_ylabel('Harrell\'s C-index (OS, N=74, 50 deaths)')
ax3.set_title('C. Finland VEN+HMA OS Gain\n(Sorted CD34+/CD117+ Blasts)', fontweight='bold', loc='left', fontsize=10.2)
sns.despine(ax=ax3)

fig2.suptitle('Online Supplementary Figure S3. Monocytic-Hierarchy Sensitivity Audit & Real-World VEN+HMA Incremental Prognostic Gain',
              fontsize=11.8, fontweight='bold', y=1.03)
out_s3 = os.path.join(SUB_FIG, 'Online_Supplementary_Figure_S3.png')
fig2.savefig(out_s3, dpi=300, bbox_inches='tight')
plt.close(fig2)
print('SAVED Online Supplementary Figure S3 ->', out_s3)
