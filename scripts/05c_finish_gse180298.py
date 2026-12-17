import os, re, urllib.request
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from importlib.machinery import SourceFileLoader

dl_mod = SourceFileLoader('dl', r'C:\Users\Shura\.gemini\antigravity\scratch\aml_hox_exploration\scripts\08_resumable_downloader.py').load_module()
resumable_download = dl_mod.resumable_download

BASE_DIR = r'C:\Users\Shura\.gemini\antigravity\scratch\aml_hox_exploration\data\scrna'
G180_DIR = os.path.join(BASE_DIR, 'GSE180298')
os.makedirs(G180_DIR, exist_ok=True)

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

# Load author metadata (young, elderly, mds)
meta_list = []
for fn, cond in [('GSE180298_young_metadata.txt.gz', 'Young_Healthy'),
                 ('GSE180298_elderly_metadata.txt.gz', 'Elderly_Healthy'),
                 ('GSE180298_mds_metadata.txt.gz', 'MDS')]:
    m = pd.read_csv(os.path.join(G180_DIR, fn), sep=None, engine='python')
    m = m.reset_index().rename(columns={'index': 'CellKey'})
    m['MetaCond'] = cond
    meta_list.append(m)
meta_all = pd.concat(meta_list, ignore_index=True)
print('Loaded GSE180298 author metadata:', meta_all.shape, 'CellTypes:', meta_all['CellType'].value_counts().head(12).to_dict(), flush=True)

# Fetch GSM list
url = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE180298&targ=gsm&form=text&view=brief'
with urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent':'Mozilla/5.0'}), timeout=45) as r:
    txt = r.read().decode('utf-8', errors='replace')
samples = []
for b in txt.split('^SAMPLE = ')[1:]:
    suppl = re.findall(r'!Sample_supplementary_file_\d+ = (.*)', b)
    h5s = [s.strip() for s in suppl if s.strip().endswith('.h5')]
    if h5s:
        u = h5s[0]
        fn = u.split('/')[-1]
        sid = fn.replace('_filtered_feature_bc_matrix.h5', '').split('_', 1)[1]
        samples.append((sid, fn, u))

# Select 3 Young Healthy + 3 Elderly Healthy + ALL 4 MDS (10 samples; or prioritize 2 young + 2 elderly + 4 mds first!)
want_order = ['mds1','mds2','elderly1','young1','elderly2','young2']
smap = {sid: (sid, fn, u) for sid, fn, u in samples}
selected = [smap[k] for k in want_order if k in smap]
print('Queued GSE180298 samples:', [x[0] for x in selected], flush=True)

dfs = []
out_csv = os.path.join(BASE_DIR, 'gse180298_hox_sc.csv.gz')
for idx, (sid, fn, u) in enumerate(selected, 1):
    p = os.path.join(G180_DIR, fn)
    if not resumable_download(u, p, max_retries=12, timeout=45):
        continue
    cond = 'MDS' if 'mds' in sid else ('Elderly_Healthy' if 'elderly' in sid else 'Young_Healthy')
    with h5py.File(p, 'r') as f:
        root_k = list(f.keys())[0]
        grp = f[root_k]
        mat = sp.csc_matrix((grp['data'][:], grp['indices'][:], grp['indptr'][:]), shape=grp['shape'][:])
        barcodes = [x.decode('utf-8') for x in grp['barcodes'][:]]
        if 'gene_names' in grp:
            feat_names = [x.decode('utf-8') for x in grp['gene_names'][:]]
        elif 'features' in grp and 'name' in grp['features']:
            feat_names = [x.decode('utf-8') for x in grp['features']['name'][:]]
        else:
            raise ValueError(f'Unknown feature key in {fn}: {list(grp.keys())}')
    total_umi = np.asarray(mat.sum(axis=0)).ravel().astype(np.float64)
    denom = np.where(total_umi > 0, total_umi, 1.0)
    g2i = {}
    for i_g, g in enumerate(feat_names):
        if g in TARGET_SET:
            g2i.setdefault(g, []).append(i_g)
    # Match CellKey format: AAACCTGAGATGTGTA_mds1 (strip -1 suffix from 10x barcode)
    cell_keys = [b.split('-')[0] + '_' + sid for b in barcodes]
    d = {'CellKey': cell_keys, 'Sample': sid, 'Condition': cond, 'TotalUMI': total_umi}
    for g in TARGET_GENES:
        if g in g2i:
            arr = np.asarray(mat[g2i[g], :].sum(axis=0)).ravel().astype(np.float64)
            d[g] = np.log1p(arr / denom * 10000.0)
        else:
            d[g] = 0.0
    df_s = pd.DataFrame(d).merge(meta_all[['CellKey','UMAP1','UMAP2','CellType']], on='CellKey', how='inner')
    dfs.append(df_s)
    print(f'  [{idx}/{len(selected)}] Parsed {sid} ({cond}): raw={len(barcodes)}, matched_annotated={len(df_s)}', flush=True)
    pd.concat(dfs, ignore_index=True).to_csv(out_csv, index=False, compression='gzip')

print(f'DONE GSE180298! Total annotated CD34+ cells saved: {sum(len(x) for x in dfs)}', flush=True)
