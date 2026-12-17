import os
import warnings
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf

warnings.filterwarnings('ignore')

BASE = r'd:\onedrive\01-研究\2026-32 AML HOX'
DATA = os.path.join(BASE, 'data')
RES = os.path.join(BASE, 'results')

# Load enriched GSE116256 single-cell table (23,383 cells across 5 Healthy BM + 16 Diagnosis AML)
sc = pd.read_csv(os.path.join(DATA, 'scrna', 'gse116256_enriched_sc.csv.gz'))
print(f'Loaded GSE116256 enriched scRNA: {sc.shape}')

# =============================================================================
# 1. Inspect MutTranscripts & Assign Verified Genotype Groups per AML Patient
# =============================================================================
# Parse ALL mutated genes detected in MutTranscripts per patient
def parse_mut_genes(series):
    genes = {}
    for s in series.dropna().astype(str):
        if not s or s == 'nan':
            continue
        for part in s.replace(' /// ', ';').split(';'):
            part = part.strip()
            if part and '.' in part:
                g = part.split('.')[0].strip()
                genes[g] = genes.get(g, 0) + 1
    return genes

print('\n=== GSE116256 Per-Patient MutTranscripts (clean gene counts) ===')
pat_mut_map = {}
for sid, grp in sc[~sc['IsHealthy']].groupby('Sample'):
    mg = parse_mut_genes(grp['MutTranscripts'])
    pat_mut_map[sid] = mg
    n_mal = int((grp['PredictionRefined'] == 'malignant').sum())
    print(f'  {sid:12s} (n_mal={n_mal:4d}): {mg}')

# Assign clean genotype groups (directly from detected MutTranscripts; verified against van Galen 2019)
# NPM1-mut: AML210A, AML329, AML419A, AML556, AML997 (all have NPM1.W288fs in MutTranscripts!)
# TP53-mut: AML328, AML420B, AML916 (all have TP53 missense in MutTranscripts!)
# DNMT3A/BCOR/SETD2 (NPM1-WT): AML475 (BCOR+DNMT3A), AML921A (DNMT3A+SETD2; also FLT3-ITD/NPM1-WT in van Galen!)
# KIT/RAS/CBF (HOX-low): AML707B (KIT+RAD21 = t(8;21)), AML1012 (NRAS+KRAS+SF3A1)
# AML870: pure HOXA+HOXB- Prog-like (KMT2A / FLT3-ITD in van Galen - let's keep as NPM1-WT_Other until confirmed!)
npm1_samples = {sid for sid, mg in pat_mut_map.items() if 'NPM1' in mg}
tp53_samples = {sid for sid, mg in pat_mut_map.items() if 'TP53' in mg}

def assign_geno(sid, is_h):
    if is_h:
        return 'Healthy_BM'
    if sid in npm1_samples:
        return 'AML_NPM1_mut'
    if sid in tp53_samples:
        return 'AML_TP53_mut'
    return 'AML_NPM1_WT_Other'

sc['GenotypeGroup'] = [assign_geno(s, h) for s, h in zip(sc['Sample'], sc['IsHealthy'])]
sc['IsMalignant'] = ((~sc['IsHealthy']) & (sc['PredictionRefined'] == 'malignant')).astype(int)
sc['IsResidualNormal'] = ((~sc['IsHealthy']) & (sc['PredictionRefined'] == 'normal')).astype(int)
sc['HOXA_pos'] = (sc['HOXA_mean'] > 0).astype(int)
sc['HOXB_pos'] = (sc['HOXB_mean'] > 0).astype(int)

# Map cell types to unified myeloid lineage labels
ct_map = {
    'HSC': 'HSC', 'HSC-like': 'HSC',
    'Prog': 'Prog', 'Prog-like': 'Prog',
    'GMP': 'GMP', 'GMP-like': 'GMP',
    'ProMono': 'ProMono', 'ProMono-like': 'ProMono',
    'Mono': 'Mono', 'Mono-like': 'Mono',
    'cDC': 'cDC', 'cDC-like': 'cDC',
}
sc['LineageState'] = sc['CellType'].map(ct_map)
sc_mye = sc[sc['LineageState'].notna()].copy()
print(f'\nMyeloid lineage cells (HSC->Prog->GMP->ProMono->Mono->cDC): {len(sc_mye)}')

# =============================================================================
# 2. CRITICAL CHECK: Genotype-Stratified (NPM1-mut vs NPM1-WT!) HOX Retention
# =============================================================================
print('\n=== GENOTYPE-STRATIFIED MALIGNANT HOX RETENTION ACROSS MYELOID STATES ===')
geno_rows = []
for state in ['HSC', 'Prog', 'GMP', 'ProMono', 'Mono', 'cDC']:
    h_sub = sc_mye[(sc_mye['IsHealthy']) & (sc_mye['LineageState'] == state)]
    for gname, mask in [
        ('Healthy_BM', (sc_mye['IsHealthy']) & (sc_mye['LineageState'] == state)),
        ('AML_All_Mal', (sc_mye['IsMalignant'] == 1) & (sc_mye['LineageState'] == state)),
        ('AML_NPM1_mut_Mal', (sc_mye['IsMalignant'] == 1) & (sc_mye['GenotypeGroup'] == 'AML_NPM1_mut') & (sc_mye['LineageState'] == state)),
        ('AML_NPM1_WT_All_Mal', (sc_mye['IsMalignant'] == 1) & (sc_mye['GenotypeGroup'] != 'AML_NPM1_mut') & (sc_mye['LineageState'] == state)),
        ('AML_TP53_mut_Mal', (sc_mye['IsMalignant'] == 1) & (sc_mye['GenotypeGroup'] == 'AML_TP53_mut') & (sc_mye['LineageState'] == state)),
        ('AML_NPM1_WT_Other_Mal', (sc_mye['IsMalignant'] == 1) & (sc_mye['GenotypeGroup'] == 'AML_NPM1_WT_Other') & (sc_mye['LineageState'] == state)),
    ]:
        sub = sc_mye[mask]
        if len(sub) < 5:
            continue
        n_donors = sub['Sample'].nunique()
        p_ha = stats.mannwhitneyu(sub['HOXA_mean'], h_sub['HOXA_mean'])[1] if gname != 'Healthy_BM' and len(h_sub) >= 5 else np.nan
        p_hb = stats.mannwhitneyu(sub['HOXB_mean'], h_sub['HOXB_mean'])[1] if gname != 'Healthy_BM' and len(h_sub) >= 5 else np.nan
        row = {
            'State': state, 'Group': gname, 'N_cells': len(sub), 'N_donors': n_donors,
            'HOXA_pct': round(100 * sub['HOXA_pos'].mean(), 1),
            'HOXB_pct': round(100 * sub['HOXB_pos'].mean(), 1),
            'HOXA_mean': round(float(sub['HOXA_mean'].mean()), 4),
            'HOXB_mean': round(float(sub['HOXB_mean'].mean()), 4),
            'p_cell_HOXA_vs_H': p_ha, 'p_cell_HOXB_vs_H': p_hb,
            'BCL2_mean': round(float(sub['BCL2'].mean()), 3),
            'MCL1_mean': round(float(sub['MCL1'].mean()), 3),
            'CDA_mean': round(float(sub['CDA'].mean()), 3),
            'SAMHD1_mean': round(float(sub['SAMHD1'].mean()), 3),
        }
        geno_rows.append(row)

geno_df = pd.DataFrame(geno_rows)
geno_df.to_csv(os.path.join(RES, 'phaseB_gse116256_genotype_stratified.csv'), index=False)
for st in ['HSC', 'Prog', 'GMP', 'ProMono', 'Mono', 'cDC']:
    print(f'\n--- {st} ---')
    print(geno_df[geno_df['State'] == st][['Group','N_cells','N_donors','HOXA_pct','HOXB_pct','HOXA_mean','HOXB_mean','p_cell_HOXA_vs_H','p_cell_HOXB_vs_H','MCL1_mean','CDA_mean']].to_string(index=False))

# =============================================================================
# 3. RIGOROUS DONOR-LEVEL PSEUDOBULK & LINEAR MIXED-EFFECTS MODEL (Eliminating Pseudoreplication!)
# =============================================================================
# Aggregate to 1 observation per (Sample, LineageState) for donors with >= 10 cells in that state
sc_pb_src = sc_mye[sc_mye['IsHealthy'] | (sc_mye['IsMalignant'] == 1)].copy()
sc_pb_src['DiseaseStatus'] = np.where(sc_pb_src['IsHealthy'], 'Healthy', 'AML_Malignant')
# Merge BM5-34p and BM5-34p38n into donor BM5 so each Healthy donor is counted once!
sc_pb_src['DonorID'] = sc_pb_src['Sample'].str.replace(r'-34p.*', '', regex=True)

pb = sc_pb_src.groupby(['DonorID', 'DiseaseStatus', 'GenotypeGroup', 'LineageState']).agg(
    N_cells=('HOXA_mean', 'size'),
    HOXA_pct=('HOXA_pos', lambda x: 100.0 * x.mean()),
    HOXB_pct=('HOXB_pos', lambda x: 100.0 * x.mean()),
    HOXA_mean=('HOXA_mean', 'mean'),
    HOXB_mean=('HOXB_mean', 'mean'),
    HOXA9=('HOXA9', 'mean'),
    HOXB2=('HOXB2', 'mean'),
    HOXB3=('HOXB3', 'mean'),
    MEIS1=('MEIS1', 'mean'),
    BCL2=('BCL2', 'mean'),
    MCL1=('MCL1', 'mean'),
    CDA=('CDA', 'mean'),
    SAMHD1=('SAMHD1', 'mean'),
).reset_index()
pb.to_csv(os.path.join(RES, 'phaseB_gse116256_donor_pseudobulk.csv'), index=False)

print('\n=== DONOR-LEVEL PSEUDOBULK (>=10 cells/donor/state) & MIXED-EFFECTS TESTS ===')
pb_stats = []
for state in ['HSC', 'Prog', 'GMP', 'ProMono', 'Mono', 'cDC']:
    sub_pb = pb[(pb['LineageState'] == state) & (pb['N_cells'] >= 10)]
    h_pb = sub_pb[sub_pb['DiseaseStatus'] == 'Healthy']
    a_pb = sub_pb[sub_pb['DiseaseStatus'] == 'AML_Malignant']
    wt_pb = a_pb[a_pb['GenotypeGroup'] != 'AML_NPM1_mut']
    npm_pb = a_pb[a_pb['GenotypeGroup'] == 'AML_NPM1_mut']

    # Donor-level Mann-Whitney U (1 point = 1 donor!)
    p_pb_ha = stats.mannwhitneyu(a_pb['HOXA_pct'], h_pb['HOXA_pct'])[1] if len(a_pb) >= 3 and len(h_pb) >= 2 else np.nan
    p_pb_hb = stats.mannwhitneyu(a_pb['HOXB_pct'], h_pb['HOXB_pct'])[1] if len(a_pb) >= 3 and len(h_pb) >= 2 else np.nan
    p_wt_ha = stats.mannwhitneyu(wt_pb['HOXA_pct'], h_pb['HOXA_pct'])[1] if len(wt_pb) >= 3 and len(h_pb) >= 2 else np.nan
    p_wt_hb = stats.mannwhitneyu(wt_pb['HOXB_pct'], h_pb['HOXB_pct'])[1] if len(wt_pb) >= 3 and len(h_pb) >= 2 else np.nan

    # Mixed-effects model on cell level with DonorID random intercept!
    sub_c = sc_pb_src[sc_pb_src['LineageState'] == state].copy()
    sub_c['IsAML'] = (sub_c['DiseaseStatus'] == 'AML_Malignant').astype(float)
    try:
        m_ha = smf.mixedlm('HOXA_mean ~ IsAML', sub_c, groups=sub_c['DonorID']).fit(reml=False)
        lmm_beta_ha, lmm_p_ha = float(m_ha.params['IsAML']), float(m_ha.pvalues['IsAML'])
    except Exception:
        lmm_beta_ha, lmm_p_ha = np.nan, np.nan
    try:
        m_hb = smf.mixedlm('HOXB_mean ~ IsAML', sub_c, groups=sub_c['DonorID']).fit(reml=False)
        lmm_beta_hb, lmm_p_hb = float(m_hb.params['IsAML']), float(m_hb.pvalues['IsAML'])
    except Exception:
        lmm_beta_hb, lmm_p_hb = np.nan, np.nan

    row = {
        'State': state, 'N_H_donors': len(h_pb), 'N_AML_donors': len(a_pb),
        'N_NPM1_donors': len(npm_pb), 'N_WT_donors': len(wt_pb),
        'H_HOXA_pct_med': round(float(h_pb['HOXA_pct'].median()), 1) if len(h_pb) else np.nan,
        'AML_HOXA_pct_med': round(float(a_pb['HOXA_pct'].median()), 1) if len(a_pb) else np.nan,
        'WT_HOXA_pct_med': round(float(wt_pb['HOXA_pct'].median()), 1) if len(wt_pb) else np.nan,
        'NPM1_HOXA_pct_med': round(float(npm_pb['HOXA_pct'].median()), 1) if len(npm_pb) else np.nan,
        'PB_MW_p_HOXA_All': p_pb_ha, 'PB_MW_p_HOXA_WT': p_wt_ha, 'LMM_p_HOXA': lmm_p_ha,
        'H_HOXB_pct_med': round(float(h_pb['HOXB_pct'].median()), 1) if len(h_pb) else np.nan,
        'AML_HOXB_pct_med': round(float(a_pb['HOXB_pct'].median()), 1) if len(a_pb) else np.nan,
        'WT_HOXB_pct_med': round(float(wt_pb['HOXB_pct'].median()), 1) if len(wt_pb) else np.nan,
        'NPM1_HOXB_pct_med': round(float(npm_pb['HOXB_pct'].median()), 1) if len(npm_pb) else np.nan,
        'PB_MW_p_HOXB_All': p_pb_hb, 'PB_MW_p_HOXB_WT': p_wt_hb, 'LMM_p_HOXB': lmm_p_hb,
    }
    pb_stats.append(row)

pb_stats_df = pd.DataFrame(pb_stats)
pb_stats_df.to_csv(os.path.join(RES, 'phaseB_gse116256_pseudobulk_lmm_stats.csv'), index=False)
print(pb_stats_df[['State','N_H_donors','N_AML_donors','H_HOXA_pct_med','AML_HOXA_pct_med','WT_HOXA_pct_med','NPM1_HOXA_pct_med','PB_MW_p_HOXA_All','LMM_p_HOXA','H_HOXB_pct_med','AML_HOXB_pct_med','PB_MW_p_HOXB_All','LMM_p_HOXB']].to_string(index=False))

# Also check within-cell-level MUTANT vs WILD-TYPE transcripts inside the same AML patients!
print('\n=== SINGLE-CELL DIRECT MUTATION TRANSCRIPT COMPARISON (MutTranscripts+ vs WtTranscripts-only) ===')
npm_cells = sc_mye[(sc_mye['GenotypeGroup'] == 'AML_NPM1_mut') & (sc_mye['LineageState'].isin(['ProMono','Mono','GMP','Prog']))].copy()
has_npm_mut = npm_cells['MutTranscripts'].fillna('').astype(str).str.contains('NPM1', case=False)
has_npm_wt_only = (~has_npm_mut) & (npm_cells['WtTranscripts'].fillna('').astype(str).str.contains('NPM1', case=False))
if has_npm_mut.sum() >= 20 and has_npm_wt_only.sum() >= 20:
    print(f"  Inside NPM1-mut patients (myeloid): NPM1-mut transcript+ (n={has_npm_mut.sum()}) HOXA+={100*npm_cells.loc[has_npm_mut,'HOXA_pos'].mean():.1f}%, HOXB+={100*npm_cells.loc[has_npm_mut,'HOXB_pos'].mean():.1f}% vs NPM1-wt-only (n={has_npm_wt_only.sum()}) HOXA+={100*npm_cells.loc[has_npm_wt_only,'HOXA_pos'].mean():.1f}%, HOXB+={100*npm_cells.loc[has_npm_wt_only,'HOXB_pos'].mean():.1f}%")

# =============================================================================
# 4. CONTINUOUS MYELOID DIFFERENTIATION PSEUDOTIME & SILENCING CHECKPOINT
# =============================================================================
# Construct continuous Myeloid Differentiation Trajectory (0 = HSC -> 0.25 = Prog -> 0.50 = GMP -> 0.75 = ProMono -> 1.00 = Mono/cDC)
score_cols = ['Score_HSC', 'Score_Prog', 'Score_GMP', 'Score_ProMono', 'Score_Mono', 'Score_cDC']
weights = np.array([0.0, 0.25, 0.50, 0.75, 1.00, 0.90])
S = sc_mye[score_cols].fillna(0).values
S_pos = np.maximum(S, 0.0)
S_sum = S_pos.sum(axis=1)
# Weighted expectation over positive state probabilities
pt = np.where(S_sum > 0, (S_pos @ weights) / np.where(S_sum > 0, S_sum, 1.0), np.nan)
sc_mye['Myeloid_Pseudotime'] = pt
sc_pt = sc_mye.dropna(subset=['Myeloid_Pseudotime']).copy()

# Bin pseudotime into 8 equal bins across [0, 1] and compare Healthy vs AML_NPM1_mut vs AML_NPM1_WT vs Residual_Normal
bins = np.linspace(0.0, 1.0, 9)
sc_pt['PT_bin'] = pd.cut(sc_pt['Myeloid_Pseudotime'], bins=bins, include_lowest=True)
sc_pt['PT_mid'] = sc_pt['PT_bin'].apply(lambda x: round(float(x.mid), 3))

sc_pt['TrajGroup'] = np.where(sc_pt['IsHealthy'], 'Healthy_BM',
                     np.where(sc_pt['IsResidualNormal'] == 1, 'AML_Residual_Normal',
                     np.where(sc_pt['GenotypeGroup'] == 'AML_NPM1_mut', 'AML_Mal_NPM1_mut', 'AML_Mal_NPM1_WT')))

traj_cols = [c for c in ['HOXA_pos','HOXB_pos','HOXA_mean','HOXB_mean','HOXA9','HOXB2','HOXB3','MEIS1','HLF','BCL2','MCL1','CDA','SAMHD1','HOTAIRM1','HOXA-AS2','HOXB-AS3'] if c in sc_pt.columns]
traj_df = sc_pt.groupby(['TrajGroup', 'PT_mid']).agg(
    N_cells=('HOXA_mean', 'size'),
    **{c: (c, 'mean') for c in traj_cols}
).reset_index()
traj_df.to_csv(os.path.join(RES, 'phaseB_gse116256_myeloid_pseudotime_curves.csv'), index=False)

print('\n=== MYELOID PSEUDOTIME SILENCING SLOPES (Spearman rho of gene vs Pseudotime 0->1) ===')
slope_rows = []
for tg in ['Healthy_BM', 'AML_Residual_Normal', 'AML_Mal_NPM1_mut', 'AML_Mal_NPM1_WT']:
    sub_t = sc_pt[sc_pt['TrajGroup'] == tg]
    row = {'TrajGroup': tg, 'N_cells': len(sub_t)}
    for g in ['HOXA_mean', 'HOXB_mean', 'HOXA9', 'MEIS1', 'BCL2', 'MCL1', 'CDA', 'SAMHD1']:
        if g in sub_t.columns:
            r, p = stats.spearmanr(sub_t['Myeloid_Pseudotime'], sub_t[g])
            row[f'rho_{g}'] = round(float(r), 3)
    slope_rows.append(row)
slope_df = pd.DataFrame(slope_rows)
slope_df.to_csv(os.path.join(RES, 'phaseB_gse116256_pseudotime_slopes.csv'), index=False)
print(slope_df.to_string(index=False))

print('\n=== HOXA+ & HOXB+ (%) ALONG PSEUDOTIME BINS (Healthy vs NPM1-mut vs NPM1-WT) ===')
piv_ha = traj_df.pivot(index='PT_mid', columns='TrajGroup', values='HOXA_pos') * 100
piv_hb = traj_df.pivot(index='PT_mid', columns='TrajGroup', values='HOXB_pos') * 100
print('-- HOXA+ (%) --')
print(piv_ha.round(1).to_string())
print('-- HOXB+ (%) --')
print(piv_hb.round(1).to_string())
print('\nSaved all Phase B GSE116256 genotype, pseudobulk, LMM, and pseudotime tables.')
