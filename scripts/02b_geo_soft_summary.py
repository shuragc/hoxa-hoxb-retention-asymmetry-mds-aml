import urllib.request, time, re

gses = [
    'GSE15061', 'GSE13159', 'GSE58831', 'GSE19429', 'GSE114922',
    'GSE77750', 'GSE274999', 'GSE272173', 'GSE281562', 'GSE289786', 'GSE270621',
    'GSE116256', 'GSE180298', 'GSE205490', 'GSE185381'
]

for gse in gses:
    url = f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}&targ=self&form=text&view=brief'
    try:
        req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
        with urllib.request.urlopen(req, timeout=15) as r:
            txt = r.read().decode('utf-8', errors='replace')
        title = re.findall(r'!Series_title = (.*)', txt)
        suppl = re.findall(r'!Series_supplementary_file = (.*)', txt)
        samples = re.findall(r'!Series_sample_id = (.*)', txt)
        gpl = re.findall(r'!Series_platform_id = (.*)', txt)
        print(f'=== {gse} (n={len(samples)}, GPL={",".join(gpl)}) ===', flush=True)
        if title: print('  Title:', title[0], flush=True)
        for s in suppl:
            print('  Suppl:', s.split('/')[-1], flush=True)
    except Exception as e:
        print(f'=== {gse} ERR: {e} ===', flush=True)
    time.sleep(0.35)
