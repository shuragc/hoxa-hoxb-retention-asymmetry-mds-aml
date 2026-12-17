import os, re, tarfile, urllib.request
from importlib.machinery import SourceFileLoader

BASE = r'd:\onedrive\01-研究\2026-32 AML HOX'
dl_mod = SourceFileLoader('dl', os.path.join(BASE, 'scripts', '19_download_phase_ab_assets.py')).load_module()
resumable_download = dl_mod.resumable_download

G281_DIR = os.path.join(BASE, 'data', 'geo', 'GSE281562')
os.makedirs(G281_DIR, exist_ok=True)

# 1. Save full GSM metadata for all 83 MDS AZA patients
meta_p = os.path.join(G281_DIR, 'GSE281562_gsm_meta.soft.txt')
if not os.path.exists(meta_p):
    u_m = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE281562&targ=gsm&form=text&view=brief'
    with urllib.request.urlopen(urllib.request.Request(u_m, headers={'User-Agent':'Mozilla/5.0'}), timeout=45) as r:
        txt = r.read().decode('utf-8', errors='replace')
    with open(meta_p, 'w', encoding='utf-8') as f:
        f.write(txt)
    print(f'Saved GSE281562 metadata ({len(txt):,} chars)', flush=True)

# 2. Download 23.9 MB GSE281562_RAW.tar
tar_p = os.path.join(G281_DIR, 'GSE281562_RAW.tar')
ok = resumable_download(
    'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE281nnn/GSE281562/suppl/GSE281562_RAW.tar',
    tar_p, max_retries=12, timeout=45
)
if ok:
    raw_dir = os.path.join(G281_DIR, 'counts')
    os.makedirs(raw_dir, exist_ok=True)
    with tarfile.open(tar_p, 'r') as tf:
        tf.extractall(raw_dir)
        print(f'Extracted {len(tf.getnames())} featureCounts files into {raw_dir}', flush=True)
