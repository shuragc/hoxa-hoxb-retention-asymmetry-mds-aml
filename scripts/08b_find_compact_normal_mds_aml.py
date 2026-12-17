import urllib.request, re, time

gses = [
    'GSE111085', 'GSE145733', 'GSE18366', 'GSE30195', 'GSE107968',
    'GSE128910', 'GSE9476', 'GSE42519', 'GSE24759', 'GSE63569',
    'GSE107400', 'GSE19429', 'GSE58831', 'GSE15061'
]
for gse in gses:
    url = f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}&targ=self&form=text&view=brief'
    try:
        req = urllib.request.Request(url, headers={'User-Agent':'Mozilla/5.0'})
        with urllib.request.urlopen(req, timeout=15) as r:
            txt = r.read().decode('utf-8', errors='replace')
        title = re.findall(r'!Series_title = (.*)', txt)
        suppl = re.findall(r'!Series_supplementary_file = (.*)', txt)
        n = len(re.findall(r'!Series_sample_id = (.*)', txt))
        gpl = re.findall(r'!Series_platform_id = (.*)', txt)
        print(f'{gse} (n={n}, GPL={",".join(g.strip() for g in gpl)}): {title[0].strip() if title else ""}', flush=True)
        for s in suppl:
            print('   suppl:', s.strip().split('/')[-1], flush=True)
    except Exception as e:
        print(f'{gse} ERR: {e}', flush=True)
    time.sleep(0.25)
