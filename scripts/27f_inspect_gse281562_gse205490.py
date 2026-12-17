import urllib.request, re

for gse in ['GSE281562', 'GSE205490']:
    u = f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}&targ=gsm&form=text&view=brief'
    with urllib.request.urlopen(urllib.request.Request(u, headers={'User-Agent':'Mozilla/5.0'}), timeout=30) as r:
        txt = r.read().decode('utf-8', errors='replace')
    blocks = txt.split('^SAMPLE = ')[1:]
    print(f'=== {gse}: {len(blocks)} samples ===')
    for b in blocks[:4]:
        t = re.findall(r'!Sample_title = (.*)', b)
        ch = re.findall(r'!Sample_characteristics_ch1 = (.*)', b)
        sup = re.findall(r'!Sample_supplementary_file_\d+ = (.*)', b)
        print('  Title:', t[0].strip() if t else '')
        print('  Chars:', [c.strip() for c in ch][:8])
        print('  Suppl:', [s.strip().split('/')[-1] for s in sup][:4])
