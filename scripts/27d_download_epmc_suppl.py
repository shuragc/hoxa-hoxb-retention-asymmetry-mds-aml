import os, urllib.request, zipfile, io, pandas as pd

BASE = r'd:\onedrive\01-研究\2026-32 AML HOX'
SUP = os.path.join(BASE, 'data', 'supplements')
os.makedirs(SUP, exist_ok=True)

def download_epmc_suppl(pmcid, label):
    u = f'https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/supplementaryFiles'
    out_zip = os.path.join(SUP, f'{label}_{pmcid}_suppl.zip')
    if os.path.exists(out_zip) and os.path.getsize(out_zip) > 1000:
        print(f'[SKIP] {out_zip}')
    else:
        print(f'Downloading EuropePMC suppl ZIP for {label} ({pmcid})...', flush=True)
        req = urllib.request.Request(u, headers={'User-Agent': 'Mozilla/5.0'})
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                dat = r.read()
            print(f'  Got {len(dat):,} bytes, magic={dat[:4]}', flush=True)
            if dat[:2] == b'PK':
                with open(out_zip, 'wb') as f:
                    f.write(dat)
            else:
                print('  Not a zip:', dat[:200])
                return
        except Exception as e:
            print(f'  EPMC err {pmcid}: {e}', flush=True)
            return
    with zipfile.ZipFile(out_zip) as zf:
        names = zf.namelist()
        print(f'  ZIP contents ({len(names)}): {names}', flush=True)
        sub_dir = os.path.join(SUP, f'{label}_{pmcid}')
        os.makedirs(sub_dir, exist_ok=True)
        for nm in names:
            if nm.lower().endswith(('.xlsx', '.xls', '.csv', '.tsv', '.txt')):
                zf.extract(nm, sub_dir)
                print(f'    Extracted {nm}', flush=True)

download_epmc_suppl('PMC4338540', 'Gerstung2015_GSE58831')
download_epmc_suppl('PMC12765840', 'Jin2025_GSE289786')
