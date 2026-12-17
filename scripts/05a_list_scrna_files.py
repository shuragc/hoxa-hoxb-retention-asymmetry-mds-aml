import urllib.request, re

def list_gse_gsm_files(gse):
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

for gse in ['GSE116256', 'GSE180298']:
    print(f'\n=== {gse} ===', flush=True)
    rows = list_gse_gsm_files(gse)
    print(f'Total GSMs: {len(rows)}', flush=True)
    for gsm, title, suppl in rows[:30]:
        fnames = [s.split('/')[-1] for s in suppl]
        print(f'  {gsm} | {title[:55]} | {fnames}', flush=True)
    if len(rows) > 30:
        print(f'  ... ({len(rows)-30} more)', flush=True)
