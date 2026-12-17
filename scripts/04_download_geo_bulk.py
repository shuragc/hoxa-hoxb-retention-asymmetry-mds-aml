import os
import time
import urllib.request

BASE_DIR = r'C:\Users\Shura\.gemini\antigravity\scratch\aml_hox_exploration\data\geo'
os.makedirs(BASE_DIR, exist_ok=True)

def is_valid_file(path):
    if not os.path.exists(path) or os.path.getsize(path) < 500:
        return False
    with open(path, 'rb') as f:
        head = f.read(8)
    if path.endswith('.gz'):
        return head[:2] == b'\x1f\x8b'
    if path.endswith('.soft.txt'):
        return b'^SAMPLE' in head or b'^SERIES' in head or not head.startswith(b'<!')
    return not head.startswith(b'<!')

def download_file(url, out_path, timeout=180, retries=3):
    if is_valid_file(out_path):
        print(f'  [SKIP] {os.path.basename(out_path)} ({os.path.getsize(out_path):,} B)', flush=True)
        return True
    if os.path.exists(out_path):
        os.remove(out_path)
    for attempt in range(1, retries + 1):
        try:
            t0 = time.time()
            req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
            tmp = out_path + '.part'
            with urllib.request.urlopen(req, timeout=timeout) as r, open(tmp, 'wb') as f:
                total = 0
                while True:
                    chunk = r.read(65536)
                    if not chunk:
                        break
                    f.write(chunk)
                    total += len(chunk)
            if not is_valid_file(tmp):
                os.remove(tmp)
                raise ValueError('Downloaded file failed magic-byte validation')
            os.replace(tmp, out_path)
            print(f'  OK: {os.path.basename(out_path)} ({total:,} B in {time.time()-t0:.1f}s)', flush=True)
            return True
        except Exception as e:
            print(f'  Attempt {attempt} ERR ({os.path.basename(out_path)}): {e}', flush=True)
            time.sleep(2)
    return False

def gse_prefix(gse):
    return gse[:-3] + 'nnn'

# 1. RNA-seq cohorts: GSM metadata via acc.cgi + count/TPM tables via official ftp.ncbi.nlm.nih.gov
RNASEQ = [
    ('GSE114922', 'GSE114922_TPM_table.txt.gz'),
    ('GSE274999', 'GSE274999_oralAZA-STAR-counts.txt.gz'),
    ('GSE272173', 'GSE272173_count.txt.gz'),
    ('GSE289786', 'GSE289786_RJAML_AzaVen_Cohort1_110_Cohort2_32_RawCount.txt.gz'),
    ('GSE270621', 'GSE270621_raw_counts.txt.gz'),
]

print('=== PHASE 1: RNA-seq Matrices + Metadata (NCBI FTP) ===', flush=True)
for gse, fname in RNASEQ:
    gdir = os.path.join(BASE_DIR, gse)
    os.makedirs(gdir, exist_ok=True)
    meta_url = f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}&targ=gsm&form=text&view=brief'
    download_file(meta_url, os.path.join(gdir, f'{gse}_gsm_meta.soft.txt'), timeout=60)
    mat_url = f'https://ftp.ncbi.nlm.nih.gov/geo/series/{gse_prefix(gse)}/{gse}/suppl/{fname}'
    download_file(mat_url, os.path.join(gdir, fname), timeout=180)

# 2. Microarray cohorts (smallest -> largest) + platform annotations if needed
MICROARRAYS = [
    ('GSE77750', 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE77nnn/GSE77750/matrix/GSE77750_series_matrix.txt.gz'),
    ('GSE58831', 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE58nnn/GSE58831/matrix/GSE58831_series_matrix.txt.gz'),
    ('GSE19429', 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE19nnn/GSE19429/matrix/GSE19429_series_matrix.txt.gz'),
    ('GSE15061', 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE15nnn/GSE15061/matrix/GSE15061_series_matrix.txt.gz'),
]

print('\n=== PHASE 2: Microarray Series Matrices (NCBI FTP, smallest to largest) ===', flush=True)
for gse, url in MICROARRAYS:
    gdir = os.path.join(BASE_DIR, gse)
    os.makedirs(gdir, exist_ok=True)
    fn = url.split('/')[-1]
    download_file(url, os.path.join(gdir, fn), timeout=240)

print('\nALL BULK GEO DOWNLOADS COMPLETE!', flush=True)
