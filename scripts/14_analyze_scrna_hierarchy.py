import os, warnings
import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings('ignore')
ROOT = r'C:\Users\Shura\.gemini\antigravity\scratch\aml_hox_exploration'
SCRNA = os.path.join(ROOT, 'data', 'scrna')
RES = os.path.join(ROOT, 'results')
os.makedirs(RES, exist_ok=True)

HOXA_CORE = ['HOXA3','HOXA4','HOXA5','HOXA6','HOXA7','HOXA9','HOXA10']
HOXB_CORE = ['HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','HOXB7','HOXB8','HOXB9']

# ==============================================================================
# PART 1: GSE116256 (van Galen et al. Cell 2019: Healthy BM + Diagnosis AML)
# ==============================================================================
p116 = os.path.join(SCRNA, 'gse116256_hox_sc.csv.gz')
if os.path.exists(p116):
    df = pd.read_csv(p116)
    print(f'=== 1. GSE116256 Loaded: {df.shape} ===')
    print('Samples:', df['Sample'].nunique(), sorted(df['Sample'].unique()))
    print('Condition counts:', df['Condition'].value_counts().to_dict())
    print('PredictionRefined counts:', df['PredictionRefined'].value_counts(dropna=False).to_dict())
    print('CellType counts:', df['CellType'].value_counts(dropna=False).to_dict())

    ha = [g for g in HOXA_CORE if g in df.columns]
    hb = [g for g in HOXB_CORE if g in df.columns]
    df['HOXA_mean'] = df[ha].mean(axis=1)
    df['HOXB_mean'] = df[hb].mean(axis=1)
    df['HOXA_any'] = (df[ha].max(axis=1) > 0).astype(float)
    df['HOXB_any'] = (df[hb].max(axis=1) > 0).astype(float)
    df['HOX_AB_ratio_diff'] = df['HOXA_mean'] - df['HOXB_mean']

    # Clean compartment label: Normal_HealthyBM, ResidualNormal_in_AML, Malignant_AML
    def cell_origin(r):
        if r['Condition'] == 'Healthy_BM':
            return 'Healthy_BM'
        pr = str(r.get('PredictionRefined', ''))
        if pr == 'malignant':
            return 'AML_Malignant'
        if pr == 'normal':
            return 'AML_ResidualNormal'
        return 'AML_Unclear'
    df['Origin'] = df.apply(cell_origin, axis=1)
    # Harmonize base cell-type hierarchy (strip '-like')
    df['BaseHierarchy'] = df['CellType'].astype(str).str.replace('-like', '', regex=False)

    # 1A. Healthy BM hierarchy profile
    print('\n--- 1A. Healthy BM Single-Cell Hierarchy (Normal Physiology) ---')
    hier_order = ['HSC','Prog','GMP','ProMono','Mono','cDC','pDC','earlyEry','lateEry','ProB','B','Plasma','T','CTL','NK']
    hbm = df[df['Origin'] == 'Healthy_BM'].copy()
    show_genes = ['HOXA_mean','HOXB_mean','HOXA_any','HOXB_any','HOXA5','HOXA7','HOXA9','HOXA10','HOXB2','HOXB3','HOXB4','HOXB6','MEIS1','PBX3','HLF','BCL2','MCL1','CDA','SAMHD1']
    show_genes = [g for g in show_genes if g in hbm.columns]
    hbm_tbl = hbm.groupby('CellType')[show_genes].mean()
    hbm_tbl['N_cells'] = hbm.groupby('CellType').size()
    idx_h = [x for x in hier_order if x in hbm_tbl.index]
    hbm_tbl = hbm_tbl.loc[idx_h]
    print(hbm_tbl[['N_cells','HOXA_mean','HOXB_mean','HOXA_any','HOXB_any','HOXA9','HOXA10','HOXB2','HOXB3','HOXB4','MEIS1','BCL2','MCL1','CDA','SAMHD1']].round(3).to_string())
    hbm_tbl.to_csv(os.path.join(RES, 'gse116256_healthy_hierarchy.csv'))

    # 1B. Matched Myeloid Hierarchy: Healthy BM vs AML Residual Normal vs AML Malignant
    print('\n--- 1B. Matched Myeloid Hierarchy: Healthy BM vs AML Malignant (Differentiation-Uncoupled Retention!) ---')
    myeloid_states = ['HSC','Prog','GMP','ProMono','Mono','cDC']
    comp_rows = []
    for st in myeloid_states:
        s_h = df[(df['Origin'] == 'Healthy_BM') & (df['BaseHierarchy'] == st)]
        s_m = df[(df['Origin'] == 'AML_Malignant') & (df['BaseHierarchy'] == st)]
        s_r = df[(df['Origin'] == 'AML_ResidualNormal') & (df['BaseHierarchy'] == st)]
        if len(s_h) < 10 or len(s_m) < 10: continue
        row = {'State': st, 'N_Healthy': len(s_h), 'N_Malignant': len(s_m), 'N_ResidNorm': len(s_r)}
        for g in ['HOXA_mean','HOXB_mean','HOXA_any','HOXB_any','HOXA9','HOXA10','HOXB2','HOXB3','HOXB4','HOXB6','MEIS1','BCL2','MCL1','CDA','SAMHD1']:
            if g not in df.columns: continue
            mh, mm = s_h[g].mean(), s_m[g].mean()
            _, p = stats.mannwhitneyu(s_m[g], s_h[g])
            row[f'{g}_H'] = round(mh, 3)
            row[f'{g}_M'] = round(mm, 3)
            row[f'{g}_diff'] = round(mm - mh, 3)
            row[f'{g}_p'] = p
        comp_rows.append(row)
    df_comp = pd.DataFrame(comp_rows)
    disp_cols = ['State','N_Healthy','N_Malignant','HOXA_mean_H','HOXA_mean_M','HOXA_mean_p','HOXB_mean_H','HOXB_mean_M','HOXB_mean_p','HOXA_any_H','HOXA_any_M','HOXB_any_H','HOXB_any_M','HOXA9_H','HOXA9_M','HOXB3_H','HOXB3_M']
    print(df_comp[disp_cols].to_string(index=False))
    df_comp.to_csv(os.path.join(RES, 'gse116256_malignant_vs_healthy_matched.csv'), index=False)

    # 1C. AML Malignant Hierarchy: HOXA/HOXB vs BCL2/MCL1/CDA/SAMHD1 (HMA/Ven Resistance Axis!)
    print('\n--- 1C. AML Malignant Hierarchy: HOXA/HOXB vs Apoptosis & HMA-Resistance Genes ---')
    mal = df[df['Origin'] == 'AML_Malignant'].copy()
    mal_tbl = mal.groupby('BaseHierarchy')[['HOXA_mean','HOXB_mean','HOXA_any','HOXB_any','HOXA9','HOXB2','HOXB3','HOXB4','MEIS1','BCL2','MCL1','CDA','SAMHD1','UCK1','UCK2','CD34','CD14']].mean()
    mal_tbl['N_cells'] = mal.groupby('BaseHierarchy').size()
    mal_tbl = mal_tbl.loc[[x for x in myeloid_states if x in mal_tbl.index]]
    print(mal_tbl[['N_cells','HOXA_mean','HOXB_mean','HOXA_any','HOXB_any','MEIS1','BCL2','MCL1','CDA','SAMHD1']].round(3).to_string())
    mal_tbl.to_csv(os.path.join(RES, 'gse116256_malignant_hierarchy_hma_axis.csv'))

    # 1D. Per-Patient Malignant AML Pseudobulk Heterogeneity (HOXA vs HOXB & Dominant Hierarchy State)
    print('\n--- 1D. Per-Patient Malignant AML Heterogeneity (van Galen D0 Patients) ---')
    pat_rows = []
    for smp, gdf in mal.groupby('Sample'):
        if len(gdf) < 30: continue
        dom = gdf['BaseHierarchy'].value_counts(normalize=True)
        pat_rows.append({
            'Sample': smp, 'N_mal': len(gdf),
            'TopState': dom.index[0], 'TopPct': round(dom.iloc[0]*100, 1),
            'HSC_Prog_pct': round((dom.get('HSC',0)+dom.get('Prog',0))*100, 1),
            'Mono_ProMono_pct': round((dom.get('Mono',0)+dom.get('ProMono',0))*100, 1),
            'HOXA_mean': round(gdf['HOXA_mean'].mean(), 3),
            'HOXB_mean': round(gdf['HOXB_mean'].mean(), 3),
            'HOXA_pct': round(gdf['HOXA_any'].mean()*100, 1),
            'HOXB_pct': round(gdf['HOXB_any'].mean()*100, 1),
            'HOXA9': round(gdf['HOXA9'].mean(), 3),
            'HOXB3': round(gdf['HOXB3'].mean(), 3),
            'MEIS1': round(gdf['MEIS1'].mean(), 3),
            'BCL2': round(gdf['BCL2'].mean(), 3),
            'MCL1': round(gdf['MCL1'].mean(), 3),
            'CDA': round(gdf['CDA'].mean(), 3),
            'SAMHD1': round(gdf['SAMHD1'].mean(), 3),
        })
    df_pat = pd.DataFrame(pat_rows).sort_values('HOXA_mean', ascending=False)
    print(df_pat.to_string(index=False))
    df_pat.to_csv(os.path.join(RES, 'gse116256_patient_summary.csv'), index=False)

# ==============================================================================
# PART 2: GSE180298 (Ainciburu et al. Nat Commun 2023: Young/Elderly Healthy vs MDS CD34+)
# ==============================================================================
p180 = os.path.join(SCRNA, 'gse180298_hox_sc.csv.gz')
if os.path.exists(p180):
    print('\n=== 2. GSE180298 Loaded (Healthy Young vs Elderly vs MDS CD34+ HSPCs) ===')
    df180 = pd.read_csv(p180)
    print('GSE180298 shape:', df180.shape)
    print('Samples:', df180.groupby(['Condition','Sample']).size().to_dict())
    # Merge author metadata
    g180_dir = os.path.join(SCRNA, 'GSE180298')
    metas = []
    for mfn, cond_lbl in [('GSE180298_young_metadata.txt.gz','Young_Healthy_CD34'),
                          ('GSE180298_elderly_metadata.txt.gz','Elderly_Healthy_CD34'),
                          ('GSE180298_mds_metadata.txt.gz','MDS_CD34')]:
        mp = os.path.join(g180_dir, mfn)
        if os.path.exists(mp):
            m = pd.read_csv(mp, sep=None, engine='python')
            print(f'  Meta {mfn}: shape={m.shape}, cols={list(m.columns)[:10]}, first_idx={str(m.iloc[0,0])}')
            m['MetaCond'] = cond_lbl
            metas.append(m)
    if metas:
        # Match barcode + sample cleanly
        # Inspect barcode format in metadata vs df180
        print('  df180 Barcode[:3]:', df180['Barcode'].head(3).tolist(), 'Sample[:3]:', df180['Sample'].head(3).tolist())
        # Save condition-level summary regardless
        ha180 = [g for g in HOXA_CORE if g in df180.columns]
        hb180 = [g for g in HOXB_CORE if g in df180.columns]
        df180['HOXA_mean'] = df180[ha180].mean(axis=1)
        df180['HOXB_mean'] = df180[hb180].mean(axis=1)
        df180['HOXA_any'] = (df180[ha180].max(axis=1) > 0).astype(float)
        df180['HOXB_any'] = (df180[hb180].max(axis=1) > 0).astype(float)
        print('\n--- 2A. GSE180298 Condition-Level CD34+ Summary (Young vs Elderly vs MDS) ---')
        print(df180.groupby('Condition')[['HOXA_mean','HOXB_mean','HOXA_any','HOXB_any','HOXA5','HOXA7','HOXA9','HOXA10','HOXB2','HOXB3','HOXB4','MEIS1','HLF','BCL2','MCL1','CDA','SAMHD1']].mean().round(3).to_string())
