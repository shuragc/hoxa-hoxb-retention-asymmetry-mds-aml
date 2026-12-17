import os, re, urllib.request, pandas as pd

BASE = r'd:\onedrive\01-研究\2026-32 AML HOX'
SUP = os.path.join(BASE, 'data', 'supplements')
os.makedirs(SUP, exist_ok=True)

def try_fetch_pmc(pmcid, label):
    # Fetch PMC HTML page to discover exact supplementary file hrefs (Open Access articles!)
    for host in [f'https://pmc.ncbi.nlm.nih.gov/articles/{pmcid}/', f'https://europepmc.org/article/PMC/{pmcid}']:
        try:
            req = urllib.request.Request(host, headers={'User-Agent': 'Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36'})
            with urllib.request.urlopen(req, timeout=25) as r:
                html = r.read().decode('utf-8', errors='replace')
            # find xlsx / xls / csv / tsv / zip links
            links = re.findall(r'href="([^"]*(?:\.xlsx|\.xls|\.csv|\.tsv|bin/[^"]+|MOESM[^"]+|mmc\d+[^"]*)[^"]*)"', html, re.I)
            links = list(dict.fromkeys(links))
            print(f'[{label} {pmcid}] host={host[:35]} -> found {len(links)} suppl links:')
            for lk in links[:12]:
                print('  ', lk)
            if links:
                return links
        except Exception as e:
            print(f'[{label} {pmcid}] {host[:35]} err: {e}')
    return []

# Also test PMC Open Access AWS S3 bucket (publicly documented NCBI PMC OA S3!)
def check_pmc_s3(pmcid, label):
    # NCBI PMC OA S3 XML or file listing: https://pmc-oa-opendata.s3.amazonaws.com/?prefix=oa_comm/
    # Direct bin URL on pmc.ncbi.nlm.nih.gov
    if pmcid == 'PMC4338540':
        cands = [
            'https://pmc.ncbi.nlm.nih.gov/articles/instance/4338540/bin/ncomms6901-s2.xlsx',
            'https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4338540/bin/ncomms6901-s2.xlsx',
        ]
        for u in cands:
            try:
                req = urllib.request.Request(u, headers={'User-Agent': 'Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36'})
                with urllib.request.urlopen(req, timeout=25) as r:
                    dat = r.read()
                print(f'  Direct fetch {u}: len={len(dat)}, magic={dat[:4]}')
                if dat[:2] == b'PK':
                    out = os.path.join(BASE, 'data', 'geo', 'GSE58831', 'ncomms6901-s2.xlsx')
                    with open(out, 'wb') as f: f.write(dat)
                    xl = pd.ExcelFile(out)
                    print('  >>> SAVED ncomms6901-s2.xlsx! Sheets:', xl.sheet_names)
                    return True
            except Exception as e:
                print('  Direct err:', u, e)
    return False

check_pmc_s3('PMC4338540', 'Gerstung2015')
try_fetch_pmc('PMC4338540', 'Gerstung2015')
try_fetch_pmc('PMC12765840', 'Jin2025_RJAML')
try_fetch_pmc('PMC6058238', 'Pellagatti2018_BloodAdv')
