import os
import warnings
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score
from statsmodels.stats.multitest import multipletests
from statsmodels.duration.hazard_regression import PHReg
import statsmodels.api as sm

warnings.filterwarnings('ignore')

BASE = r'd:\onedrive\01-研究\2026-32 AML HOX'
DATA = os.path.join(BASE, 'data')
RES = os.path.join(BASE, 'results')

# =============================================================================
# 1. Load BeatAML 2.0 enriched cohort + Ex Vivo Drug Probit Fits
# =============================================================================
ba = pd.read_csv(os.path.join(RES, 'beataml2_unique_enriched.csv'))
ba_dx = pd.read_csv(os.path.join(RES, 'beataml2_initdx_enriched.csv'))
drug = pd.read_csv(os.path.join(DATA, 'beataml', 'beataml_probit_curve_fits_v4_dbgap.txt'), sep='\t')

print(f'BeatAML2 unique: {ba.shape}, initdx: {ba_dx.shape}, drug fits: {drug.shape}')
print('Drug cols:', list(drug.columns))
print('Unique drugs:', drug['inhibitor'].nunique())

# Match drug sample IDs to BeatAML2 patients
ba_rna_set = set(ba['dbgap_rnaseq_sample'].dropna().astype(str))
ba_dna_set = set(ba['dbgap_dnaseq_sample'].dropna().astype(str))
ba_sub_set = set(ba['dbgap_subject_id'].dropna().astype(str))
for col in drug.columns:
    if any(k in col.lower() for k in ['sample', 'id', 'subject', 'lab']):
        s = set(drug[col].dropna().astype(str))
        print(f'  Drug col {col}: n_uniq={len(s)}, match_rna={len(s & ba_rna_set)}, match_dna={len(s & ba_dna_set)}, match_subj={len(s & ba_sub_set)}')

# Build BeatAML2 subject-level lookup (prefer exact dbgap_rnaseq_sample match, else subject match)
# First inspect first 3 rows of drug
print(drug.head(3).to_string())

# Determine best join key
join_col = None
ba_join_col = None
if 'dbgap_rnaseq_sample' in drug.columns and len(set(drug['dbgap_rnaseq_sample'].dropna().astype(str)) & ba_rna_set) > 200:
    join_col, ba_join_col = 'dbgap_rnaseq_sample', 'dbgap_rnaseq_sample'
elif 'dbgap_subject_id' in drug.columns and len(set(drug['dbgap_subject_id'].dropna().astype(str)) & ba_sub_set) > 200:
    join_col, ba_join_col = 'dbgap_subject_id', 'dbgap_subject_id'
else:
    # try matching lab_id via ba_key or clinical xlsx
    cl_full = pd.read_excel(os.path.join(DATA, 'beataml', 'beataml_wv1to4_clinical.xlsx'))
    print('Clinical full cols matching lab/inhib:', [c for c in cl_full.columns if any(k in c.lower() for k in ['inhib','lab','id','rna','subj'])])
    # check overlap with drug['dbgap_subject_id'] or drug['lab_id']
    for dc in drug.columns:
        if dc in cl_full.columns:
            ov = len(set(drug[dc].dropna().astype(str)) & set(cl_full[dc].dropna().astype(str)))
            if ov > 100:
                print(f'  Overlap drug[{dc}] with clinical[{dc}]: {ov}')

# =============================================================================
# 2. Construct Mechanistic & Deconvolution-Based DU-HOX vs Prim-HOX States
# =============================================================================
def add_du_hox_scores(df):
    d = df.copy()
    def zcol(c):
        x = pd.to_numeric(d[c], errors='coerce')
        # log1p if expression looks non-negative unlogged (BeatAML cBioPortal is already z or RPKM/TPM; check max)
        if x.max() > 50 and x.min() >= 0:
            x = np.log2(x + 1.0)
        return (x - x.mean()) / (x.std() if x.std() > 0 else 1.0)

    # Core HOX score (already standardized HOXA_score, HOXB_score; also core leukemic HOX/MEIS)
    hox_core_genes = [g for g in ['HOXA7_log','HOXA9_log','HOXA10_log','HOXB2_log','HOXB3_log','HOXB6_log'] if g in d.columns]
    if hox_core_genes:
        z_hox = pd.DataFrame({g: (d[g] - d[g].mean()) / d[g].std() for g in hox_core_genes}).mean(axis=1)
        d['HOX_core_z'] = (z_hox - z_hox.mean()) / z_hox.std()
    else:
        d['HOX_core_z'] = d['HOX_AB_mean']

    # Lineage differentiation axis from expression markers (transferable to EVERY cohort!)
    mono_genes = [g for g in ['CD14','LYZ','VCAN','S100A8','S100A9'] if g in d.columns]
    prim_genes = [g for g in ['CD34','PROM1','ADGRG1','HLF','MECOM'] if g in d.columns]
    mono_z = pd.DataFrame({g: zcol(g) for g in mono_genes}).mean(axis=1)
    prim_z = pd.DataFrame({g: zcol(g) for g in prim_genes}).mean(axis=1)
    d['Mono_expr_z'] = (mono_z - mono_z.mean()) / mono_z.std()
    d['Prim_expr_z'] = (prim_z - prim_z.mean()) / prim_z.std()
    d['Mono_vs_Prim_expr'] = d['Mono_expr_z'] - d['Prim_expr_z']
    d['Mono_vs_Prim_expr'] = (d['Mono_vs_Prim_expr'] - d['Mono_vs_Prim_expr'].mean()) / d['Mono_vs_Prim_expr'].std()

    # Van Galen deconvolution axis (when available in BeatAML2)
    if 'Promono-like' in d.columns and 'Monocyte-like' in d.columns and 'HSC-like' in d.columns:
        vg_mono = d['Promono-like'] + d['Monocyte-like']
        vg_prim = d['HSC-like'] + d['Progenitor-like']
        d['VG_Mono_vs_Prim'] = (vg_mono - vg_prim)
        d['VG_Mono_vs_Prim'] = (d['VG_Mono_vs_Prim'] - d['VG_Mono_vs_Prim'].mean()) / d['VG_Mono_vs_Prim'].std()

    # Escape axis: MCL1 - BCL2 + CDA + SAMHD1 - UCK2
    esc_parts = []
    for g, sgn in [('MCL1', 1), ('BCL2', -1), ('CDA', 1), ('SAMHD1', 1), ('UCK2', -1)]:
        if g in d.columns:
            esc_parts.append(sgn * zcol(g))
    if esc_parts:
        esc = pd.concat(esc_parts, axis=1).mean(axis=1)
        d['HMA_Ven_Escape_z'] = (esc - esc.mean()) / esc.std()

    # DU-HOX Continuous Score (high when BOTH HOX_core is retained AND cell state is Monocytic-skewed!)
    # Use soft-minimum / rank-product style + additive so a HOX-null monocytic AML doesn't score top
    # Formula: DU_HOX_cont = 0.5*(HOX_core_z + Mono_vs_Prim_expr) - 0.5*|HOX_core_z - Mono_vs_Prim_expr| = min(HOX_core_z, Mono_vs_Prim_expr)
    # Plus also save simple sum & 4-state stratification!
    d['DU_HOX_min'] = np.minimum(d['HOX_core_z'], d['Mono_vs_Prim_expr'])
    d['DU_HOX_sum'] = (d['HOX_core_z'] + d['Mono_vs_Prim_expr']) / np.sqrt(2.0)
    d['DU_HOX_full'] = (d['HOX_core_z'] + d['Mono_vs_Prim_expr'] + d['HMA_Ven_Escape_z']) / np.sqrt(3.0)
    d['Prim_HOX_min'] = np.minimum(d['HOX_core_z'], -d['Mono_vs_Prim_expr'])

    # 4-State Cell-State-Resolved HOX Classification (zero tuning: median / 0 split)
    hox_hi = d['HOX_core_z'] > 0
    mono_hi = d['Mono_vs_Prim_expr'] > 0
    d['DU_HOX_state'] = np.where(hox_hi & mono_hi, 'DU-HOX (HOX+ Mono)',
                        np.where(hox_hi & ~mono_hi, 'Prim-HOX (HOX+ Prim)',
                        np.where(~hox_hi & mono_hi, 'HOX-low Mono', 'HOX-low Prim')))
    return d

ba = add_du_hox_scores(ba)
ba_dx = add_du_hox_scores(ba_dx)

print('\nBeatAML2 Unique DU_HOX_state counts:', ba['DU_HOX_state'].value_counts().to_dict())

# =============================================================================
# 3. Verify Drug AUC Direction & Run Full 160+ Drug Vulnerability Screen
# =============================================================================
# Build clean drug matrix: subject/sample x inhibitor -> median AUC
if join_col is None:
    # fallback via dbgap_rnaseq_sample or dbgap_subject_id column inspection
    if 'dbgap_subject_id' in drug.columns:
        join_col, ba_join_col = 'dbgap_subject_id', 'dbgap_subject_id'
    else:
        raise RuntimeError('Could not identify BeatAML drug join key!')

# Aggregate if multiple specimens per subject/sample (prefer matching dbgap_rnaseq_sample when available)
drug_clean = drug[[join_col, 'inhibitor', 'auc', 'ic50']].dropna(subset=[join_col, 'inhibitor', 'auc']).copy()
drug_clean[join_col] = drug_clean[join_col].astype(str)
ba[ba_join_col] = ba[ba_join_col].astype(str)
ba_sub = ba.drop_duplicates(subset=[ba_join_col]).set_index(ba_join_col)

drug_piv = drug_clean.groupby([join_col, 'inhibitor'])['auc'].median().unstack()
common_ids = drug_piv.index.intersection(ba_sub.index)
print(f'\nMatched patients with BOTH RNA-seq and Ex Vivo Drug AUC ({join_col}): N = {len(common_ids)}')

drug_m = drug_piv.loc[common_ids]
meta_m = ba_sub.loc[common_ids]

# Sanity check Venetoclax direction!
ven_cols = [c for c in drug_m.columns if 'venetoclax' in c.lower()]
aza_cols = [c for c in drug_m.columns if 'azacitidine' in c.lower() or 'decitabine' in c.lower()]
print('Venetoclax drug columns:', ven_cols)
print('HMA drug columns:', aza_cols)

for vc in ven_cols[:5]:
    s_v = drug_m[vc].dropna()
    m_v = meta_m.loc[s_v.index]
    r_bcl2, p_bcl2 = stats.spearmanr(m_v['BCL2'], s_v, nan_policy='omit')
    r_mcl1, p_mcl1 = stats.spearmanr(m_v['MCL1'], s_v, nan_policy='omit')
    r_mono, p_mono = stats.spearmanr(m_v['Mono_vs_Prim_expr'], s_v, nan_policy='omit')
    r_du, p_du = stats.spearmanr(m_v['DU_HOX_min'], s_v, nan_policy='omit')
    r_duf, p_duf = stats.spearmanr(m_v['DU_HOX_full'], s_v, nan_policy='omit')
    r_ha, p_ha = stats.spearmanr(m_v['HOXA_score'], s_v, nan_policy='omit')
    r_hb, p_hb = stats.spearmanr(m_v['HOXB_score'], s_v, nan_policy='omit')
    r_diff, p_diff = stats.spearmanr(m_v['HOX_AB_diff'], s_v, nan_policy='omit')
    print(f'  [{vc}] (N={len(s_v)}): BCL2 rho={r_bcl2:+.3f} (p={p_bcl2:.2g}) | MCL1 rho={r_mcl1:+.3f} | Mono_vs_Prim rho={r_mono:+.3f} (p={p_mono:.2g}) | DU_HOX_min rho={r_du:+.3f} (p={p_du:.2g}) | DU_HOX_full rho={r_duf:+.3f} (p={p_duf:.2g}) | HOXA={r_ha:+.3f} HOXB={r_hb:+.3f} A-B={r_diff:+.3f}')

# Scan ALL drugs with N >= 40 tested patients!
drug_scan_rows = []
for inh in drug_m.columns:
    s = drug_m[inh].dropna()
    if len(s) < 40:
        continue
    m = meta_m.loc[s.index]

    def sp(col):
        r, p = stats.spearmanr(m[col], s, nan_policy='omit')
        return float(r), float(p)

    r_ha, p_ha = sp('HOXA_score')
    r_hb, p_hb = sp('HOXB_score')
    r_diff, p_diff = sp('HOX_AB_diff')
    r_a9, p_a9 = sp('HOXA9_z')
    r_b2, p_b2 = sp('HOXB2_z')
    r_du, p_du = sp('DU_HOX_min')
    r_duf, p_duf = sp('DU_HOX_full')
    r_mono, p_mono = sp('Mono_vs_Prim_expr')

    # Kruskal-Wallis across 4 HOX quadrants
    q_groups = [s[m['HOX_subtype'] == q].values for q in ['HOXA+HOXB+', 'HOXA+HOXB-', 'HOXA-HOXB+', 'HOXA-HOXB-']]
    if all(len(g) >= 5 for g in q_groups):
        kw_q, p_kw_q = stats.kruskal(*q_groups)
    else:
        kw_q, p_kw_q = np.nan, np.nan

    # Specific targeted contrasts (negative delta_AUC = MORE SENSITIVE in target group!)
    def mw_contrast(mask_t, mask_c):
        vt, vc_ = s[mask_t].values, s[mask_c].values
        if len(vt) >= 8 and len(vc_) >= 8:
            _, p = stats.mannwhitneyu(vt, vc_)
            return float(np.median(vt) - np.median(vc_)), float(p)
        return np.nan, np.nan

    d_AposBneg, p_AposBneg = mw_contrast(m['HOX_subtype'] == 'HOXA+HOXB-', m['HOX_subtype'] != 'HOXA+HOXB-')
    d_AnegBpos, p_AnegBpos = mw_contrast(m['HOX_subtype'] == 'HOXA-HOXB+', m['HOX_subtype'] != 'HOXA-HOXB+')
    d_AposBpos, p_AposBpos = mw_contrast(m['HOX_subtype'] == 'HOXA+HOXB+', m['HOX_subtype'] != 'HOXA+HOXB+')
    d_DU_vs_Prim, p_DU_vs_Prim = mw_contrast(m['DU_HOX_state'] == 'DU-HOX (HOX+ Mono)', m['DU_HOX_state'] == 'Prim-HOX (HOX+ Prim)')
    d_DU_vs_All, p_DU_vs_All = mw_contrast(m['DU_HOX_state'] == 'DU-HOX (HOX+ Mono)', m['DU_HOX_state'] != 'DU-HOX (HOX+ Mono)')

    drug_scan_rows.append({
        'Drug': inh, 'N': len(s),
        'Med_AUC_All': round(float(s.median()), 1),
        'Med_AUC_A+B+': round(float(s[m['HOX_subtype']=='HOXA+HOXB+'].median()), 1) if (m['HOX_subtype']=='HOXA+HOXB+').sum()>=5 else np.nan,
        'Med_AUC_A+B-': round(float(s[m['HOX_subtype']=='HOXA+HOXB-'].median()), 1) if (m['HOX_subtype']=='HOXA+HOXB-').sum()>=5 else np.nan,
        'Med_AUC_A-B+': round(float(s[m['HOX_subtype']=='HOXA-HOXB+'].median()), 1) if (m['HOX_subtype']=='HOXA-HOXB+').sum()>=5 else np.nan,
        'Med_AUC_A-B-': round(float(s[m['HOX_subtype']=='HOXA-HOXB-'].median()), 1) if (m['HOX_subtype']=='HOXA-HOXB-').sum()>=5 else np.nan,
        'Med_AUC_DU_HOX': round(float(s[m['DU_HOX_state']=='DU-HOX (HOX+ Mono)'].median()), 1) if (m['DU_HOX_state']=='DU-HOX (HOX+ Mono)').sum()>=5 else np.nan,
        'Med_AUC_Prim_HOX': round(float(s[m['DU_HOX_state']=='Prim-HOX (HOX+ Prim)'].median()), 1) if (m['DU_HOX_state']=='Prim-HOX (HOX+ Prim)').sum()>=5 else np.nan,
        'rho_HOXA': round(r_ha, 3), 'p_HOXA': p_ha,
        'rho_HOXB': round(r_hb, 3), 'p_HOXB': p_hb,
        'rho_AB_diff': round(r_diff, 3), 'p_AB_diff': p_diff,
        'rho_HOXA9': round(r_a9, 3), 'p_HOXA9': p_a9,
        'rho_HOXB2': round(r_b2, 3), 'p_HOXB2': p_b2,
        'rho_DU_HOX_min': round(r_du, 3), 'p_DU_HOX_min': p_du,
        'rho_DU_HOX_full': round(r_duf, 3), 'p_DU_HOX_full': p_duf,
        'rho_Mono_Prim': round(r_mono, 3), 'p_Mono_Prim': p_mono,
        'p_KW_4Quad': p_kw_q,
        'dAUC_A+B-_vs_rest': round(d_AposBneg, 1) if np.isfinite(d_AposBneg) else np.nan, 'p_A+B-': p_AposBneg,
        'dAUC_A-B+_vs_rest': round(d_AnegBpos, 1) if np.isfinite(d_AnegBpos) else np.nan, 'p_A-B+': p_AnegBpos,
        'dAUC_A+B+_vs_rest': round(d_AposBpos, 1) if np.isfinite(d_AposBpos) else np.nan, 'p_A+B+': p_AposBpos,
        'dAUC_DU_vs_PrimHOX': round(d_DU_vs_Prim, 1) if np.isfinite(d_DU_vs_Prim) else np.nan, 'p_DU_vs_PrimHOX': p_DU_vs_Prim,
        'dAUC_DU_vs_All': round(d_DU_vs_All, 1) if np.isfinite(d_DU_vs_All) else np.nan, 'p_DU_vs_All': p_DU_vs_All,
    })

dscan = pd.DataFrame(drug_scan_rows)
# Add BH-FDR corrections
for pcol in ['p_HOXA', 'p_HOXB', 'p_AB_diff', 'p_DU_HOX_min', 'p_DU_HOX_full', 'p_KW_4Quad', 'p_DU_vs_PrimHOX', 'p_A+B-', 'p_A-B+']:
    valid = dscan[pcol].notna()
    qcol = pcol.replace('p_', 'q_')
    dscan[qcol] = np.nan
    if valid.sum() > 0:
        dscan.loc[valid, qcol] = multipletests(dscan.loc[valid, pcol], method='fdr_bh')[1]

dscan.to_csv(os.path.join(RES, 'phaseA_beataml2_drug_scan_all.csv'), index=False)
print(f'\nScanned {len(dscan)} drugs with N>=40 patients!')

print('\n=== TOP 15 DRUGS: DU-HOX (HOX+ Mono) vs Prim-HOX (HOX+ Prim) ===')
print('  [Negative dAUC = DU-HOX MORE SENSITIVE; Positive dAUC = DU-HOX MORE RESISTANT (e.g. Venetoclax!)]')
sub_du = dscan.dropna(subset=['p_DU_vs_PrimHOX']).sort_values('p_DU_vs_PrimHOX')
print(sub_du[['Drug','N','Med_AUC_DU_HOX','Med_AUC_Prim_HOX','dAUC_DU_vs_PrimHOX','p_DU_vs_PrimHOX','q_DU_vs_PrimHOX','rho_DU_HOX_full']].head(20).to_string(index=False))

print('\n=== TOP 12 SELECTIVE VULNERABILITIES IN DU-HOX (dAUC < 0, i.e. DU-HOX MORE SENSITIVE!) ===')
sub_sens = sub_du[sub_du['dAUC_DU_vs_PrimHOX'] < 0].head(15)
print(sub_sens[['Drug','N','Med_AUC_DU_HOX','Med_AUC_Prim_HOX','dAUC_DU_vs_PrimHOX','p_DU_vs_PrimHOX','q_DU_vs_PrimHOX']].to_string(index=False))

print('\n=== TOP 15 DRUGS BY HOX 4-QUADRANT KRUSKAL-WALLIS ===')
print(dscan.dropna(subset=['p_KW_4Quad']).sort_values('p_KW_4Quad')[['Drug','N','Med_AUC_A+B+','Med_AUC_A+B-','Med_AUC_A-B+','Med_AUC_A-B-','p_KW_4Quad','q_KW_4Quad','rho_HOXA','rho_HOXB']].head(18).to_string(index=False))

print('\n=== TOP 10 SELECTIVE VULNERABILITIES IN WORST-OS QUADRANT HOXA+HOXB- (dAUC < 0) ===')
print(dscan[(dscan['dAUC_A+B-_vs_rest'] < 0) & (dscan['p_A+B-'].notna())].sort_values('p_A+B-')[['Drug','N','Med_AUC_A+B-','Med_AUC_All','dAUC_A+B-_vs_rest','p_A+B-','rho_AB_diff']].head(12).to_string(index=False))

print('\n=== TOP 10 SELECTIVE VULNERABILITIES IN MDS-RELATED QUADRANT HOXA-HOXB+ (dAUC < 0) ===')
print(dscan[(dscan['dAUC_A-B+_vs_rest'] < 0) & (dscan['p_A-B+'].notna())].sort_values('p_A-B+')[['Drug','N','Med_AUC_A-B+','Med_AUC_All','dAUC_A-B+_vs_rest','p_A-B+','rho_AB_diff']].head(12).to_string(index=False))

# Check clinically critical drugs specifically (Venetoclax, Azacitidine, Flavopiridol, JQ1, Panobinostat, Trametinib, Selumetinib, Cytarabine, Idarubicin, Gilteritinib, Quizartinib, Sorafenib, Ruxolitinib)
key_kw = ['venetoclax','azacitidine','flavopiridol','alvocidib','jq1','panobinostat','trametinib','selumetinib','cytarabine','idarubicin','sorafenib','quizartinib','gilteritinib','midostaurin','ruxolitinib','dasatinib','palbociclib','bortezomib','birabresib']
key_drugs = dscan[dscan['Drug'].str.lower().apply(lambda x: any(k in x for k in key_kw))]
print('\n=== KEY CLINICAL & TARGETED DRUGS PANEL ===')
print(key_drugs[['Drug','N','Med_AUC_A+B+','Med_AUC_A+B-','Med_AUC_A-B+','Med_AUC_A-B-','Med_AUC_DU_HOX','Med_AUC_Prim_HOX','dAUC_DU_vs_PrimHOX','p_DU_vs_PrimHOX','rho_DU_HOX_full']].to_string(index=False))

# =============================================================================
# 4. Clinical Independence of DU-HOX vs Prim-HOX in BeatAML 2.0 (OS & CR)
# =============================================================================
print('\n=== DU-HOX CLINICAL PROGNOSIS & MULTIVARIABLE COX IN BEATAML2 INITDX ===')
for st in ['DU-HOX (HOX+ Mono)', 'Prim-HOX (HOX+ Prim)', 'HOX-low Mono', 'HOX-low Prim']:
    s = ba_dx[ba_dx['DU_HOX_state'] == st]
    cr_s = s['CR_bin'].dropna()
    med_os = s['OS_months'].median()
    print(f"  {st:22s}: N={len(s):3d}, MedOS={med_os:5.1f}m, CR={100*cr_s.mean() if len(cr_s) else np.nan:5.1f}% (n={len(cr_s)}), NPM1={100*s['NPM1_mut'].mean():4.1f}%, AML_MRC={100*s['AML_MRC'].mean():4.1f}%")

# Test Venetoclax resistance prediction: AUC (Receiver Operating Characteristic) for top-tertile Venetoclax resistance
# Comparing: Bulk HOXA, Bulk HOXB, DU_HOX_min, DU_HOX_full, BCL2-MCL1, Mono_vs_Prim_expr
for vc in [c for c in ['Venetoclax', 'Azacitidine - Venetoclax', 'Azacitidine'] if c in drug_m.columns]:
    s_v = drug_m[vc].dropna()
    m_v = meta_m.loc[s_v.index]
    # Binary high resistance = top third of AUC vs bottom third (or above median)
    y_med = (s_v > s_v.median()).astype(int)
    print(f'\n--- Ex Vivo Resistance Prediction [{vc}] (N={len(s_v)}, Resistant=AUC>median) ---')
    for feat in ['HOXA_score', 'HOXB_score', 'HOX_AB_diff', 'HOXA9_z', 'Mono_vs_Prim_expr', 'DU_HOX_min', 'DU_HOX_sum', 'DU_HOX_full', 'HMA_Ven_Escape_z']:
        val = m_v[feat].dropna()
        idx = val.index
        auc_v = roc_auc_score(y_med.loc[idx], val)
        r_v, p_v = stats.spearmanr(val, s_v.loc[idx])
        print(f'  {feat:20s}: Spearman rho={r_v:+.3f} (p={p_v:.3g}) | Resistance AUROC={auc_v:.3f}')
    # Also INSIDE HOX-high patients only (HOX_core_z > 0): does DU_HOX split Venetoclax resistance?!
    hox_hi_idx = m_v[m_v['HOX_core_z'] > 0].index
    if len(hox_hi_idx) >= 30:
        s_h = s_v.loc[hox_hi_idx]
        m_h = m_v.loc[hox_hi_idx]
        v_du = s_h[m_h['DU_HOX_state'] == 'DU-HOX (HOX+ Mono)']
        v_pr = s_h[m_h['DU_HOX_state'] == 'Prim-HOX (HOX+ Prim)']
        if len(v_du) >= 10 and len(v_pr) >= 10:
            _, p_split = stats.mannwhitneyu(v_du, v_pr)
            auc_split = roc_auc_score((s_h > s_h.median()).astype(int), m_h['DU_HOX_full'])
            print(f'  >>> WITHIN HOX-HIGH AML ONLY (n={len(hox_hi_idx)}): DU-HOX MedAUC={v_du.median():.1f} (n={len(v_du)}) vs Prim-HOX MedAUC={v_pr.median():.1f} (n={len(v_pr)}), MW p={p_split:.3g}, DU_HOX_full AUROC={auc_split:.3f}!')

# Save merged BeatAML2 + key drugs table for Figure 5
key_drug_keep = [c for c in ['Venetoclax', 'Azacitidine - Venetoclax', 'Azacitidine', 'Trametinib (GSK1120212)', 'Selumetinib (AZD6244)', 'Flavopiridol', 'Panobinostat', 'JQ1', 'Cytarabine', 'Idarubicin', 'Sorafenib', 'Quizartinib (AC220)', 'Ruxolitinib (INCB018424)', 'Dasatinib'] if c in drug_m.columns]
# Also add top 5 DU-HOX-sensitive drugs dynamically
top5_du_sens = sub_sens['Drug'].head(5).tolist()
keep_all = list(dict.fromkeys(key_drug_keep + top5_du_sens))
out_ba_drug = meta_m.join(drug_m[keep_all], rsuffix='_AUC')
out_ba_drug.to_csv(os.path.join(RES, 'phaseA_beataml2_with_key_drugs.csv'))
print('\nSaved phaseA_beataml2_drug_scan_all.csv and phaseA_beataml2_with_key_drugs.csv')
