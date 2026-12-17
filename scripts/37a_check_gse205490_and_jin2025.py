import os, re, json, urllib.request

# 1. Check GSE205490 individual GSM supplementary file URLs and sizes
u_g = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE205490&targ=gsm&form=text&view=brief'
with urllib.request.urlopen(urllib.request.Request(u_g, headers={'User-Agent':'Mozilla/5.0'}), timeout=25) as r:
    txt = r.read().decode('utf-8', errors='replace')
print('=== GSE205490 Individual GSM Files ===')
gsm_urls = []
for b in txt.split('^SAMPLE = ')[1:]:
    t = re.findall(r'!Sample_title = (.*)', b)
    sup = re.findall(r'!Sample_supplementary_file_\d+ = (.*)', b)
    print('Sample:', t[0].strip() if t else '')
    for s in sup:
        s_u = s.strip().replace('ftp://', 'https://')
        try:
            req = urllib.request.Request(s_u, method='HEAD', headers={'User-Agent':'Mozilla/5.0'})
            with urllib.request.urlopen(req, timeout=15) as r2:
                cl = r2.headers.get('Content-Length')
                sz = f'{int(cl)/1e6:.2f}MB' if cl and cl.isdigit() else str(cl)
        except Exception as e:
            sz = f'err:{e}'
        print(f'  {sz:>10}  {s_u}')
        gsm_urls.append(s_u)

# 2. Check CrossRef / OpenAlex / PMC S3 for 10.1016/j.xcrm.2025.102461 (Jin 2025 Cell Rep Med, CC-BY) PII & mmc2.xlsx!
print('\n=== Checking Jin 2025 (10.1016/j.xcrm.2025.102461) Open-Access mmc2.xlsx ===')
try:
    req = urllib.request.Request('https://api.crossref.org/works/10.1016/j.xcrm.2025.102461', headers={'User-Agent':'Mozilla/5.0'})
    with urllib.request.urlopen(req, timeout=20) as r:
        cr = json.loads(r.read().decode())['message']
    pii = cr.get('alternative-id', [''])[0]
    print('CrossRef PII:', pii, '| license:', [x.get('URL') for x in cr.get('license', [])])
    if pii:
        for cand in [
            f'https://ars.els-cdn.com/content/image/1-s2.0-{pii}-mmc2.xlsx',
            f'https://www.cell.com/cms/10.1016/j.xcrm.2025.102461/attachment/mmc2.xlsx',
        ]:
            try:
                req2 = urllib.request.Request(cand, headers={'User-Agent':'Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36'})
                with urllib.request.urlopen(req2, timeout=20) as r2:
                    dat = r2.read()
                print(f'  FETCHED {cand}: {len(dat):,} B, magic={dat[:4]}')
                if dat[:2] == b'PK':
                    out = r'd:\onedrive\01-研究\2026-32 AML HOX\data\geo\GSE289786\Jin2025_mmc2_clinical.xlsx'
                    with open(out, 'wb') as f: f.write(dat)
                    import pandas as pd
                    xl = pd.ExcelFile(out)
                    print('  >>> SAVED Jin2025_mmc2_clinical.xlsx! Sheets:', xl.sheet_names)
                    for sh in xl.sheet_names[:3]:
                        df = pd.read_excel(out, sheet_name=sh, nrows=3)
                        print('   Sheet', sh, 'shape_head:', df.shape, 'cols:', list(df.columns)[:15])
                    break
            except Exception as e:
                print('  Cand err:', cand, e)
except Exception as e:
    print('CrossRef err:', e)
