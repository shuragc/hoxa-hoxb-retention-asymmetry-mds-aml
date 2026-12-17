import gzip
import os
import re
import time
import urllib.request
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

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

def is_valid_file(path):
    if not os.path.exists(path) or os.path.getsize(path) < 500:
        return False
    with open(path, 'rb') as f:
        head = f.read(8)
    if path.endswith('.gz'):
        return head[:2] == b'\x1f\x8b'
    if path.endswith('.h5'):
        return head[:4] == b'\x89HDF'
    return not head.startswith(b'<!')

def download_file(url, out_path, timeout=180, retries=3):
    if is_valid_file(out_path):
        return True
    if os.path.exists(out_path):
        os.remove(out_path)
    # Convert ftp:// -> https://
    if url.startswith('ftp://'):
        url = 'https://' + url[6:]
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
            tmp = out_path + '.part'
            with urllib.request.urlopen(req, timeout=timeout) as r, open(tmp, 'wb') as f:
                while True:
                    chunk = r.read(65536)
                    if not chunk:
                        break
                    f.write(chunk)
            if not is_valid_file(tmp):
                os.remove(tmp)
                raise ValueError('Magic-byte validation failed')
            os.replace(tmp, out_path)
            return True
        except Exception as e:
            print(f'  Retry {attempt} ERR {os.path.basename(out_path)}: {e}', flush=True)
            time.sleep(2)
    return False

def get_gsm_list(gse):
    url = f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}&targ=gsm&form=text&view=brief'
    req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
    with urllib.request.urlopen(req, timeout=30) as r:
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
# PART A: GSE116256 (van Galen et al. Cell 2019: 5 Healthy BM + 16 Diagnosis AML)
# ==============================================================================
print('=== PART A: GSE116256 (van Galen 2019: Healthy BM + Diagnosis AML) ===', flush=True)
g116_dir = os.path.join(BASE_DIR, 'GSE116256')
os.makedirs(g116_dir, exist_ok=True)
gsms_116 = get_gsm_list('GSE116256')

dem_map = {}
anno_map = {}
for gsm, title, suppl in gsms_116:
    for s in suppl:
        fn = s.split('/')[-1]
        if fn.endswith('.dem.txt.gz'):
            sample_key = fn.replace('.dem.txt.gz', '').split('_', 1)[1]
            dem_map[sample_key] = (gsm, fn, s)
        elif fn.endswith('.anno.txt.gz'):
            sample_key = fn.replace('.anno.txt.gz', '').split('_', 1)[1]
            anno_map[sample_key] = (gsm, fn, s)

selected_keys = sorted([k for k in dem_map if k in anno_map and (k.startswith('BM') or k.endswith('-D0'))])
print(f'Selected {len(selected_keys)} samples: {selected_keys}', flush=True)

sc116_dfs = []
for sk in selected_keys:
    gsm_d, fn_d, u_d = dem_map[sk]
    gsm_a, fn_a, u_a = anno_map[sk]
    p_d = os.path.join(g116_dir, fn_d)
    p_a = os.path.join(g116_dir, fn_a)
    ok1 = download_file(u_a, p_a, timeout=90)
    ok2 = download_file(u_d, p_d, timeout=180)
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
            if tab < 0:
                continue
            gene = line[:tab]
            vals = np.fromstring(line[tab+1:], sep='\t', dtype=np.float64)
            if len(vals) != n_cells:
                continue
            total_umi += vals
            if gene in TARGET_SET:
                gene_rows[gene] = vals
    denom = np.where(total_umi > 0, total_umi, 1.0)
    expr_dict = {'Cell': cells, 'Sample': sk, 'Condition': 'Healthy_BM' if sk.startswith('BM') else 'AML_D0', 'TotalUMI': total_umi}
    for g in TARGET_GENES:
        arr = gene_rows.get(g, np.zeros(n_cells, dtype=np.float64))
        expr_dict[g] = np.log1p(arr / denom * 10000.0)
    df_e = pd.DataFrame(expr_dict)
    df_m = df_e.merge(anno, on='Cell', how='left')
    sc116_dfs.append(df_m)
    print(f'  Parsed {sk}: {len(df_m)} cells, {len(gene_rows)} target genes', flush=True)

if sc116_dfs:
    df_116 = pd.concat(sc116_dfs, ignore_index=True)
    out_116 = os.path.join(BASE_DIR, 'gse116256_hox_sc.csv.gz')
    df_116.to_csv(out_116, index=False, compression='gzip')
    print(f'SAVED GSE116256 compact matrix: {df_116.shape} -> {out_116}', flush=True)

# ==============================================================================
# PART B: GSE180298 (Ainciburu 2023: Young Healthy + Elderly Healthy + MDS CD34+)
# ==============================================================================
print('\n=== PART B: GSE180298 (Ainciburu 2023: Healthy Young/Elderly + MDS HSPCs) ===', flush=True)
g180_dir = os.path.join(BASE_DIR, 'GSE180298')
os.makedirs(g180_dir, exist_ok=True)
for mfn in ['GSE180298_young_metadata.txt.gz', 'GSE180298_elderly_metadata.txt.gz', 'GSE180298_mds_metadata.txt.gz']:
    u = f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE180nnn/GSE180298/suppl/{mfn}'
    ok = download_file(u, os.path.join(g180_dir, mfn), timeout=90)
    print(f'  Meta {mfn}: {"OK" if ok else "FAIL"}', flush=True)

gsms_180 = get_gsm_list('GSE180298')
sc180_dfs = []
for gsm, title, suppl in gsms_180:
    h5_urls = [s for s in suppl if s.endswith('.h5')]
    if not h5_urls:
        continue
    u = h5_urls[0]
    fn = u.split('/')[-1]
    p = os.path.join(g180_dir, fn)
    if not download_file(u, p, timeout=180):
        continue
    sample_id = fn.replace('_filtered_feature_bc_matrix.h5', '').split('_', 1)[1]
    cond = 'MDS_CD34' if 'mds' in sample_id.lower() else ('Elderly_Healthy_CD34' if 'elderly' in sample_id.lower() else 'Young_Healthy_CD34')
    with h5py.File(p, 'r') as f:
        grp = f['matrix']
        data = grp['data'][:]
        indices = grp['indices'][:]
        indptr = grp['indptr'][:]
        shape = grp['shape'][:]
        barcodes = [x.decode('utf-8') for x in grp['barcodes'][:]]
        feat_names = [x.decode('utf-8') for x in grp['features']['name'][:]]
    mat = sp.csc_matrix((data, indices, indptr), shape=shape)
    total_umi = np.asarray(mat.sum(axis=0)).ravel().astype(np.float64)
    denom = np.where(total_umi > 0, total_umi, 1.0)
    gene_to_idx = {}
    for idx, g in enumerate(feat_names):
        if g in TARGET_SET:
            gene_to_idx.setdefault(g, []).append(idx)
    d = {'Barcode': barcodes, 'Sample': sample_id, 'Condition': cond, 'TotalUMI': total_umi}
    for g in TARGET_GENES:
        if g in gene_to_idx:
            idxs = gene_to_idx[g]
            arr = np.asarray(mat[idxs, :].sum(axis=0)).ravel().astype(np.float64)
            d[g] = np.log1p(arr / denom * 10000.0)
        else:
            d[g] = 0.0
    df_s = pd.DataFrame(d)
    sc180_dfs.append(df_s)
    print(f'  Parsed {sample_id} ({cond}): {len(df_s)} cells, {len(gene_to_idx)} target genes', flush=True)

if sc180_dfs:
    df_180 = pd.concat(sc180_dfs, ignore_index=True)
    out_180 = os.path.join(BASE_DIR, 'gse180298_hox_sc.csv.gz')
    df_180.to_csv(out_180, index=False, compression='gzip')
    print(f'SAVED GSE180298 compact matrix: {df_180.shape} -> {out_180}', flush=True)

print('\nALL scRNA DOWNLOADS & EXTRACTION COMPLETE!', flush=True)
