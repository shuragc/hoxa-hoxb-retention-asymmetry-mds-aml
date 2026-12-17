import urllib.request, re, os, pandas as pd

BASE = r'd:\onedrive\01-研究\2026-32 AML HOX'
u = 'https://www.nature.com/articles/ncomms6901'
req = urllib.request.Request(u, headers={'User-Agent': 'Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36'})
with urllib.request.urlopen(req, timeout=25) as r:
    html = r.read().decode('utf-8', errors='replace')
links = list(dict.fromkeys(re.findall(r'https://static-content\.springer\.com/esm/[^"\'\s<>]+', html)))
print(f'Found {len(links)} Nature ESM links:')
for lk in links:
    print(' ', lk)
# Download the first .xlsx (Supplementary Data 1: Clinical and sequencing data!)
for lk in links:
    if lk.endswith('.xlsx') or lk.endswith('.xls'):
        req2 = urllib.request.Request(lk, headers={'User-Agent': 'Mozilla/5.0', 'Referer': u})
        try:
            with urllib.request.urlopen(req2, timeout=30) as r2:
                dat = r2.read()
            print(f'Fetched {lk.split("/")[-1]}: {len(dat):,} B, magic={dat[:4]}')
            if dat[:2] == b'PK':
                out = os.path.join(BASE, 'data', 'geo', 'GSE58831', lk.split('/')[-1])
                with open(out, 'wb') as f: f.write(dat)
                xl = pd.ExcelFile(out)
                print('  >>> SAVED!', out, 'Sheets:', xl.sheet_names)
                for sh in xl.sheet_names[:3]:
                    df = xl.parse(sh, nrows=3)
                    print('   Sheet', sh, 'cols:', list(df.columns)[:20])
        except Exception as e:
            print('  Err:', e)
