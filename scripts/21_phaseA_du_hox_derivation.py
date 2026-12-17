import os
import glob
import gzip
import warnings
import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings('ignore')

BASE = r'd:\onedrive\01-研究\2026-32 AML HOX'
G116_DIR = os.path.join(BASE, 'data', 'scrna', 'GSE116256')
RES = os.path.join(BASE, 'results')

HOXA_GENES = ['HOXA1','HOXA2','HOXA3','HOXA4','HOXA5','HOXA6','HOXA7','HOXA9','HOXA10','HOXA11','HOXA13']
HOXB_GENES = ['HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','HOXB7','HOXB8','HOXB9']
HOX_CORE = set(HOXA_GENES + HOXB_GENES)

# Pair all .dem.txt.gz and .anno.txt.gz files
dem_files = sorted(glob.glob(os.path.join(G116_DIR, '*.dem.txt.gz')))
anno_files = sorted(glob.glob(os.path.join(G116_DIR, '*.anno.txt.gz')))

def sample_key(p):
    bn = os.path.basename(p)
    # e.g. GSM3587963_AML556-D0.dem.txt.gz -> AML556-D0
    return bn.split('_', 1)[1].replace('.dem.txt.gz', '').replace('.anno.txt.gz', '')

dem_map = {sample_key(p): p for p in dem_files}
anno_map = {sample_key(p): p for p in anno_files}
common_samples = sorted(set(dem_map) & set(anno_map))
print(f'Found {len(common_samples)} paired GSE116256 samples: {common_samples}')

# Pass 1: Aggregate cell-group sum & sumsq across the FULL transcriptome for:
#  G1: Mal_Mono_HOXpos (Malignant ProMono-like / Mono-like with HOXA+HOXB > 0)
#  G2: Mal_Mono_HOXneg (Malignant ProMono-like / Mono-like with HOXA+HOXB == 0)
#  G3: Mal_Prim_HOXpos (Malignant HSC-like / Prog-like with HOXA+HOXB > 0)
#  G4: Healthy_Mono    (Healthy BM ProMono / Mono)
#  G5: Healthy_Prim    (Healthy BM HSC / Prog)
# Also record patient-level genotype summary from MutTranscripts!

GROUPS = ['Mal_Mono_HOXpos', 'Mal_Mono_HOXneg', 'Mal_Prim_HOXpos', 'Healthy_Mono', 'Healthy_Prim']
group_sum = None
group_nz = None
group_n = {g: 0 for g in GROUPS}
genes_ref = None

patient_mut_rows = []
cell_meta_rows = []

for sid in common_samples:
    is_healthy = sid.startswith('BM')
    anno = pd.read_csv(anno_map[sid], sep='\t')
    dem = pd.read_csv(dem_map[sid], sep='\t', index_col=0)

    if genes_ref is None:
        genes_ref = dem.index.tolist()
        n_genes = len(genes_ref)
        group_sum = {g: np.zeros(n_genes, dtype=np.float64) for g in GROUPS}
        group_nz = {g: np.zeros(n_genes, dtype=np.int64) for g in GROUPS}
    else:
        if len(dem.index) != len(genes_ref) or not (dem.index == genes_ref).all():
            dem = dem.reindex(genes_ref, fill_value=0)

    # Align cells
    common_cells = [c for c in anno['Cell'].values if c in dem.columns]
    anno = anno.set_index('Cell').loc[common_cells].reset_index()
    mat = dem[common_cells].values.astype(np.float64) # genes x cells
    tot = mat.sum(axis=0)
    denom = np.where(tot > 0, tot, 1.0)
    log_mat = np.log1p(mat / denom * 10000.0)

    # HOX presence per cell
    gene_to_idx = {g: i for i, g in enumerate(genes_ref)}
    ha_idx = [gene_to_idx[g] for g in HOXA_GENES if g in gene_to_idx]
    hb_idx = [gene_to_idx[g] for g in HOXB_GENES if g in gene_to_idx]
    hoxa_mean = log_mat[ha_idx, :].mean(axis=0)
    hoxb_mean = log_mat[hb_idx, :].mean(axis=0)
    hox_any = (mat[ha_idx + hb_idx, :].sum(axis=0) > 0)

    # Extract key genes for cell-level table (including lncRNAs & regulators!)
    extra_genes = ['HOXA9','HOXA10','HOXA7','HOXB2','HOXB3','HOXB6','MEIS1','PBX3','HLF','MECOM',
                   'BCL2','MCL1','BCL2L1','CDA','SAMHD1','UCK1','UCK2','DCK',
                   'CD34','PROM1','CD14','LYZ','VCAN','S100A8','S100A9','MPO','ELANE','GATA1','KLF1',
                   'HOTAIRM1','HOTTIP','HOXA-AS2','HOXA-AS3','HOXB-AS3','KMT2A','MEN1','DOT1L','EZH2','CTCF']
    ct = anno['CellType'].fillna('Unknown').astype(str).values
    pred = anno['PredictionRefined'].fillna('Unknown').astype(str).values if 'PredictionRefined' in anno.columns else np.array(['normal']*len(anno))
    mut_tr = anno['MutTranscripts'].fillna('').astype(str).values if 'MutTranscripts' in anno.columns else np.array(['']*len(anno))

    # Summarize detected MutTranscripts per sample
    mut_tokens = []
    for mt in mut_tr:
        if mt and mt.lower() != 'nan':
            for tok in mt.split(';'):
                tok = tok.strip()
                if tok:
                    mut_tokens.append(tok.split(':')[0].split('_')[0])
    mut_counts = pd.Series(mut_tokens).value_counts().to_dict() if mut_tokens else {}
    patient_mut_rows.append({
        'Sample': sid, 'IsHealthy': is_healthy, 'N_cells': len(anno),
        'N_malignant': int((pred == 'malignant').sum()) if not is_healthy else 0,
        'N_mut_cells': int(sum(1 for x in mut_tr if x and x.lower() != 'nan')),
        'MutTranscripts_summary': '; '.join([f'{k}({v})' for k, v in list(mut_counts.items())[:8]])
    })

    # Assign groups
    if is_healthy:
        m_mono = np.isin(ct, ['ProMono', 'Mono'])
        m_prim = np.isin(ct, ['HSC', 'Prog'])
        masks = {'Healthy_Mono': m_mono, 'Healthy_Prim': m_prim}
    else:
        is_mal = (pred == 'malignant')
        m_mono_pos = is_mal & np.isin(ct, ['ProMono-like', 'Mono-like']) & hox_any
        m_mono_neg = is_mal & np.isin(ct, ['ProMono-like', 'Mono-like']) & (~hox_any)
        m_prim_pos = is_mal & np.isin(ct, ['HSC-like', 'Prog-like']) & hox_any
        masks = {'Mal_Mono_HOXpos': m_mono_pos, 'Mal_Mono_HOXneg': m_mono_neg, 'Mal_Prim_HOXpos': m_prim_pos}

    for gname, msk in masks.items():
        cnt = int(msk.sum())
        if cnt > 0:
            group_n[gname] += cnt
            sub_m = log_mat[:, msk]
            group_sum[gname] += sub_m.sum(axis=1)
            group_nz[gname] += (sub_m > 0).sum(axis=1)

    # Save enriched cell-level metadata (with scores & cycling & muts!)
    keep_cols = [c for c in ['Cell','CellType','PredictionRefined','CyclingScore','CyclingBinary','MutTranscripts','WtTranscripts',
                             'Score_HSC','Score_Prog','Score_GMP','Score_ProMono','Score_Mono','Score_cDC','Score_earlyEry','Score_lateEry']
                 if c in anno.columns]
    df_c = anno[keep_cols].copy()
    df_c['Sample'] = sid
    df_c['IsHealthy'] = is_healthy
    df_c['HOXA_mean'] = hoxa_mean
    df_c['HOXB_mean'] = hoxb_mean
    df_c['HOX_any'] = hox_any.astype(int)
    for eg in extra_genes:
        if eg in gene_to_idx:
            df_c[eg] = log_mat[gene_to_idx[eg], :]
    cell_meta_rows.append(df_c)

print('\nGroup cell counts:', group_n)
pm_df = pd.DataFrame(patient_mut_rows)
pm_df.to_csv(os.path.join(RES, 'phaseB_gse116256_detected_muts.csv'), index=False)
print('\n=== GSE116256 Detected MutTranscripts per Sample ===')
print(pm_df[~pm_df['IsHealthy']].to_string(index=False))

cells_all = pd.concat(cell_meta_rows, ignore_index=True)
cells_all.to_csv(os.path.join(BASE, 'data', 'scrna', 'gse116256_enriched_sc.csv.gz'), index=False, compression='gzip')
print(f'Saved gse116256_enriched_sc.csv.gz: {cells_all.shape}')

# =============================================================================
# Derive De Novo Genome-Wide DU-HOX Signature
# =============================================================================
means = {g: group_sum[g] / max(group_n[g], 1) for g in GROUPS}
pcts = {g: group_nz[g] / max(group_n[g], 1) for g in GROUPS}

sig_df = pd.DataFrame({'Gene': genes_ref})
for g in GROUPS:
    sig_df[f'mean_{g}'] = means[g]
    sig_df[f'pct_{g}'] = pcts[g]

# Contrasts defining Differentiation-Uncoupled Monocytic HOX Retention (DU-HOX):
# 1. Higher in Mal_Mono_HOXpos vs Healthy_Mono (malignant retention in monocytic lineage)
# 2. Higher in Mal_Mono_HOXpos vs Mal_Prim_HOXpos (monocytic-specific rather than generic HSC/Prog)
# 3. Higher in Mal_Mono_HOXpos vs Mal_Mono_HOXneg (specifically co-enriched with HOX retention inside malignant monocytic cells!)
sig_df['diff_vs_HMono'] = sig_df['mean_Mal_Mono_HOXpos'] - sig_df['mean_Healthy_Mono']
sig_df['diff_vs_MalPrim'] = sig_df['mean_Mal_Mono_HOXpos'] - sig_df['mean_Mal_Prim_HOXpos']
sig_df['diff_vs_MalMonoNeg'] = sig_df['mean_Mal_Mono_HOXpos'] - sig_df['mean_Mal_Mono_HOXneg']
sig_df['diff_Prim_vs_Mono'] = sig_df['mean_Mal_Prim_HOXpos'] - sig_df['mean_Mal_Mono_HOXpos']

# Filter out mitochondrial / ribosomal housekeeping noise
is_noise = sig_df['Gene'].str.match(r'^(MT-|RPS|RPL|MALAT1|NEAT1|XIST)')
sig_clean = sig_df[~is_noise].copy()

# A) Top DU-HOX Retention genes: expressed >=10% in Mal_Mono_HOXpos, up vs Healthy_Mono AND up vs Mal_Mono_HOXneg
du_core = sig_clean[
    (sig_clean['pct_Mal_Mono_HOXpos'] >= 0.08) &
    (sig_clean['diff_vs_HMono'] > 0.15) &
    (sig_clean['diff_vs_MalMonoNeg'] > 0.08)
].copy()
du_core['DU_composite'] = du_core['diff_vs_HMono'] + du_core['diff_vs_MalMonoNeg'] + 0.5 * np.maximum(du_core['diff_vs_MalPrim'], -0.2)
du_core = du_core.sort_values('DU_composite', ascending=False)

# B) Top Monocytic-HOX vs Primitive-HOX divergent genes (both high in Mal_Mono_HOXpos vs Mal_Prim_HOXpos AND up vs Healthy_Mono)
du_mono_spec = sig_clean[
    (sig_clean['pct_Mal_Mono_HOXpos'] >= 0.15) &
    (sig_clean['diff_vs_MalPrim'] > 0.25) &
    (sig_clean['diff_vs_HMono'] > 0.05) &
    (sig_clean['diff_vs_MalMonoNeg'] > 0.0)
].sort_values('diff_vs_MalPrim', ascending=False)

# C) Top Primitive-HOX genes (high in Mal_Prim_HOXpos vs Mal_Mono_HOXpos AND up vs Healthy_Prim)
prim_hox = sig_clean[
    (sig_clean['pct_Mal_Prim_HOXpos'] >= 0.10) &
    (sig_clean['diff_Prim_vs_Mono'] > 0.25) &
    ((sig_clean['mean_Mal_Prim_HOXpos'] - sig_clean['mean_Healthy_Prim']) > 0.05)
].sort_values('diff_Prim_vs_Mono', ascending=False)

print('\n=== Top 30 DU-HOX Core Genes (Mal_Mono_HOX+ vs Healthy_Mono & Mal_Mono_HOX-) ===')
print(du_core[['Gene','mean_Mal_Mono_HOXpos','mean_Healthy_Mono','mean_Mal_Mono_HOXneg','mean_Mal_Prim_HOXpos','diff_vs_HMono','diff_vs_MalMonoNeg','diff_vs_MalPrim']].head(30).to_string(index=False))

print('\n=== Top 25 Monocytic-HOX vs Primitive-HOX Specific Genes ===')
print(du_mono_spec[['Gene','mean_Mal_Mono_HOXpos','mean_Mal_Prim_HOXpos','mean_Healthy_Mono','diff_vs_MalPrim','diff_vs_HMono']].head(25).to_string(index=False))

print('\n=== Top 25 Primitive-HOX Specific Genes ===')
print(prim_hox[['Gene','mean_Mal_Prim_HOXpos','mean_Mal_Mono_HOXpos','mean_Healthy_Prim','diff_Prim_vs_Mono']].head(25).to_string(index=False))

sig_clean.to_csv(os.path.join(RES, 'phaseA_gse116256_du_hox_all_genes.csv'), index=False)
du_core.head(60).to_csv(os.path.join(RES, 'phaseA_du_hox_core_signature.csv'), index=False)
du_mono_spec.head(50).to_csv(os.path.join(RES, 'phaseA_du_hox_mono_specific.csv'), index=False)
prim_hox.head(50).to_csv(os.path.join(RES, 'phaseA_prim_hox_specific.csv'), index=False)
print('\nSaved DU-HOX signature tables.')
