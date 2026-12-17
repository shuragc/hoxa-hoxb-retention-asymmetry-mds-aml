import gzip
import os
import re
import sys
import time
import urllib.request
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from importlib.machinery import SourceFileLoader

dl_mod = SourceFileLoader('dl', r'C:\Users\Shura\.gemini\antigravity\scratch\aml_hox_exploration\scripts\08_resumable_downloader.py').load_module()
resumable_download = dl_mod.resumable_download

BASE_DIR = r'C:\Users\Shura\.gemini\antigravity\scratch\aml_hox_exploration\data\scrna'
os.makedirs(BASE_DIR, exist_ok=True)

TARGET_GENES = sorted(set([
    'HOXA1','HOXA2','HOXA3','HOXA4','HOXA5','HOXA6','HOXA7','HOXA9','HOXA10','HOXA11','HOXA13',
    'HOXB1','HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','HOXB7','HOXB8','HOXB9','HOXB13',
    'HOXC4','HOXC5','HOXC6','HOXC8','HOXC9','HOXC10','HOXC11','HOXC12','HOXC13',
    'HOXD1','HOXD3','HOXD4','HOXD8','HOXD9','HOXD10','HOXD11','HOXD12','HOXD13',
    'MEIS1','MEIS2','PBX1','PBX2','PBX3','HLF','MECOM','CD34','PROM1','ADGRG1','AVP','CRHBP',
    'GATA2','MPO','ELANE','AZU1','PRTN3','LYZ','CD14','S100A8','S100A9','VCAN','FCN1','CD36',
    'GATA1','KLF1','HBB','HBA1','ITGA2B','PF4','DNTT','CD79A','CD3D','NKG7',
    'BCL2','MCL1','BCL2L1','UCK1','UCK2','DCK','CDA','SAMHD1','NPM1','DNMT3A','KMT2A','MEN1'
]))
TARGET_SET = set(TARGET_GENES)

def get_gsm_list(gse):
    url = f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}&targ=gsm&form=text&view=brief'
    req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
    with urllib.request.urlopen(req, timeout=45) as r:
        txt = r.read().decode('utf-8', errors='replace')
    blocks = txt.split('^SAMPLE = ')
    out = []
    for b in blocks[1:]:
        gsm = b.splitlines()[0].strip()
        title = re.findall(r'!Sample_title = (.*)', b)
        suppl = re.findall(r'!Sample_supplementary_file_\d+ = (.*)', b)
        out.append((gsm, title[0].strip() if title else '', [s.strip() for s in suppl]))
    return out

# ==============================================================================
# PART A: GSE116256 (van Galen 2019: ALL 6 Healthy BM + Representative & Full AML-D0)
# Priority order: 6 Healthy BM FIRST, then already-downloaded AMLs, then remaining diverse AML-D0
# ==============================================================================
print('=== PART A: GSE116256 (van Galen 2019: Healthy BM + Diagnosis AML) ===', flush=True)
g116_dir = os.path.join(BASE_DIR, 'GSE116256')
os.makedirs(g116_dir, exist_ok=True)
gsms_116 = get_gsm_list('GSE116256')

dem_map, anno_map = {}, {}
for gsm, title, suppl in gsms_116:
    for s in suppl:
        fn = s.split('/')[-1]
        if fn.endswith('.dem.txt.gz'):
            sk = fn.replace('.dem.txt.gz', '').split('_', 1)[1]
            dem_map[sk] = (gsm, fn, s)
        elif fn.endswith('.anno.txt.gz'):
            sk = fn.replace('.anno.txt.gz', '').split('_', 1)[1]
            anno_map[sk] = (gsm, fn, s)

# Priority: already downloaded AMLs + ALL Healthy BMs (BM1..BM5-34p38n) + diverse AML-D0 genotypes
# (AML419A: FLT3-ITD/NPM1/DNMT3A; AML707B: FLT3-ITD/NPM1/DNMT3A; AML921A: NPM1/FLT3/IDH2;
#  AML556: NPM1/FLT3/DNMT3A; AML328: FLT3-TKD/RUNX1/ASXL1; AML420B: TP53/complex;
#  AML329: NPM1/FLT3-ITD; AML870: TP53/NRAS; AML314: FLT3-TKD/NPM1; AML916: KMT2A/monocytic;
#  AML371: RUNX1/FLT3; AML475: RUNX1/SRSF2; AML722B: KRAS/TP53; AML997: NPM1/IDH1)
priority_keys = [
    'AML1012-D0', 'AML210A-D0',
    'BM1', 'BM2', 'BM3', 'BM4', 'BM5-34p', 'BM5-34p38n',
    'AML419A-D0', 'AML916-D0', 'AML420B-D0', 'AML328-D0',
    'AML707B-D0', 'AML870-D0', 'AML556-D0', 'AML921A-D0',
    'AML314-D0', 'AML329-D0', 'AML371-D0', 'AML475-D0', 'AML722B-D0', 'AML997-D0'
]
selected_keys = [k for k in priority_keys if k in dem_map and k in anno_map]
print(f'Queued {len(selected_keys)} samples (Healthy BM + AML-D0)', flush=True)

sc116_dfs = []
out_116 = os.path.join(BASE_DIR, 'gse116256_hox_sc.csv.gz')
for idx, sk in enumerate(selected_keys, 1):
    gsm_d, fn_d, u_d = dem_map[sk]
    gsm_a, fn_a, u_a = anno_map[sk]
    p_d = os.path.join(g116_dir, fn_d)
    p_a = os.path.join(g116_dir, fn_a)
    ok1 = resumable_download(u_a, p_a, max_retries=10, timeout=35)
    ok2 = resumable_download(u_d, p_d, max_retries=10, timeout=35)
    if not (ok1 and ok2):
        print(f'  SKIP {sk}', flush=True)
        continue
    anno = pd.read_csv(p_a, sep='\t')
    with gzip.open(p_d, 'rt', encoding='utf-8', errors='replace') as f:
        header = f.readline().rstrip('\n').split('\t')
        cells = header[1:]
        n_cells = len(cells)
        total_umi = np.zeros(n_cells, dtype=np.float64)
        gene_rows = {}
        for line in f:
            tab = line.find('\t')
            if tab < 0: continue
            gene = line[:tab]
            vals = np.fromstring(line[tab+1:], sep='\t', dtype=np.float64)
            if len(vals) != n_cells: continue
            total_umi += vals
            if gene in TARGET_SET:
                gene_rows[gene] = vals
    denom = np.where(total_umi > 0, total_umi, 1.0)
    expr_dict = {'Cell': cells, 'Sample': sk, 'Condition': 'Healthy_BM' if sk.startswith('BM') else 'AML_D0', 'TotalUMI': total_umi}
    for g in TARGET_GENES:
        arr = gene_rows.get(g, np.zeros(n_cells, dtype=np.float64))
        expr_dict[g] = np.log1p(arr / denom * 10000.0)
    df_m = pd.DataFrame(expr_dict).merge(anno, on='Cell', how='left')
    sc116_dfs.append(df_m)
    print(f'  [{idx}/{len(selected_keys)}] Parsed {sk}: {len(df_m)} cells (cumul={sum(len(x) for x in sc116_dfs)})', flush=True)
    # Save incremental checkpoint every 4 samples!
    if idx % 4 == 0 or idx == len(selected_keys):
        pd.concat(sc116_dfs, ignore_index=True).to_csv(out_116, index=False, compression='gzip')
        print(f'  >> Checkpoint saved: {out_116} ({sum(len(x) for x in sc116_dfs)} cells)', flush=True)

print('\n=== GSE116256 COMPLETE! Now starting GSE180298 (Healthy Young/Elderly + MDS CD34+ HSPCs) ===', flush=True)
g180_dir = os.path.join(BASE_DIR, 'GSE180298')
os.makedirs(g180_dir, exist_ok=True)
for mfn in ['GSE180298_young_metadata.txt.gz', 'GSE180298_elderly_metadata.txt.gz', 'GSE180298_mds_metadata.txt.gz']:
    u = f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE180nnn/GSE180298/suppl/{mfn}'
    resumable_download(u, os.path.join(g180_dir, mfn), max_retries=10, timeout=35)

gsms_180 = get_gsm_list('GSE180298')
# Prioritize 2 young, 2 elderly, 4 MDS first, then rest
def sort_180(item):
    fn = [s for s in item[2] if s.endswith('.h5')][0].lower() if any(s.endswith('.h5') for s in item[2]) else ''
    if 'mds' in fn: return (0, fn)
    if 'elderly1' in fn or 'elderly2' in fn: return (1, fn)
    if 'young1' in fn or 'young2' in fn: return (2, fn)
    return (3, fn)

gsms_180_sorted = sorted(gsms_180, key=sort_180)
sc180_dfs = []
out_180 = os.path.join(BASE_DIR, 'gse180298_hox_sc.csv.gz')
for idx, (gsm, title, suppl) in enumerate(gsms_180_sorted, 1):
    h5_urls = [s for s in suppl if s.endswith('.h5')]
    if not h5_urls: continue
    u = h5_urls[0]
    fn = u.split('/')[-1]
    p = os.path.join(g180_dir, fn)
    if not resumable_download(u, p, max_retries=12, timeout=45):
        continue
    sample_id = fn.replace('_filtered_feature_bc_matrix.h5', '').split('_', 1)[1]
    cond = 'MDS_CD34' if 'mds' in sample_id.lower() else ('Elderly_Healthy_CD34' if 'elderly' in sample_id.lower() else 'Young_Healthy_CD34')
    with h5py.File(p, 'r') as f:
        grp = f['matrix']
        mat = sp.csc_matrix((grp['data'][:], grp['indices'][:], grp['indptr'][:]), shape=grp['shape'][:])
        barcodes = [x.decode('utf-8') for x in grp['barcodes'][:]]
        feat_names = [x.decode('utf-8') for x in grp['features']['name'][:]]
    total_umi = np.asarray(mat.sum(axis=0)).ravel().astype(np.float64)
    denom = np.where(total_umi > 0, total_umi, 1.0)
    gene_to_idx = {}
    for i_g, g in enumerate(feat_names):
        if g in TARGET_SET:
            gene_to_idx.setdefault(g, []).append(i_g)
    d = {'Barcode': barcodes, 'Sample': sample_id, 'Condition': cond, 'TotalUMI': total_umi}
    for g in TARGET_GENES:
        if g in gene_to_idx:
            arr = np.asarray(mat[gene_to_idx[g], :].sum(axis=0)).ravel().astype(np.float64)
            d[g] = np.log1p(arr / denom * 10000.0)
        else:
            d[g] = 0.0
    sc180_dfs.append(pd.DataFrame(d))
    print(f'  [{idx}/{len(gsms_180_sorted)}] Parsed {sample_id} ({cond}): {len(barcodes)} cells', flush=True)
    pd.concat(sc180_dfs, ignore_index=True).to_csv(out_180, index=False, compression='gzip')

print('ALL scRNA DOWNLOADS COMPLETE!', flush=True)
