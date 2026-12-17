import os, re, urllib.request
import pandas as pd
from scipy import stats

base = r'd:\onedrive\01-研究\2026-32 AML HOX'
ba = pd.read_csv(os.path.join(base, 'results', 'beataml2_unique_enriched.csv'))
print('=== BeatAML 2.0 (n=613) Epigenetic Regulators vs HOXA, HOXB, HOXA-HOXB Asymmetry ===')
for g in ['DNMT1','DNMT3A','DNMT3B','TET2','EZH2','KMT2A','MEN1','DOT1L','ASXL1_x','MEIS1','PBX3','HLF','MECOM']:
    if g in ba.columns:
        ra, pa = stats.spearmanr(ba[g], ba['HOXA_score'], nan_policy='omit')
        rb, pb = stats.spearmanr(ba[g], ba['HOXB_score'], nan_policy='omit')
        rd, pd_ = stats.spearmanr(ba[g], ba['HOX_AB_diff'], nan_policy='omit')
        print(f'  {g:10s}: HOXA={ra:+.3f} | HOXB={rb:+.3f} | A-B_asym={rd:+.3f} (p={pd_:.3g})')
print('\nDNMT3B median by HOX Quadrant:')
print(ba.groupby('HOX_subtype')['DNMT3B'].median().round(3).to_dict())
_, p_dnmt = stats.mannwhitneyu(ba[ba['HOX_subtype']=='HOXA+HOXB-']['DNMT3B'].dropna(),
                               ba[ba['HOX_subtype']!='HOXA+HOXB-']['DNMT3B'].dropna())
print(f'DNMT3B HOXA+HOXB- vs rest MW p = {p_dnmt:.3g}')

for gse in ['GSE205490', 'GSE185381', 'GSE198052', 'GSE235923', 'GSE281562']:
    try:
        u = f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}&targ=self&form=text&view=brief'
        with urllib.request.urlopen(urllib.request.Request(u, headers={'User-Agent':'Mozilla/5.0'}), timeout=20) as r:
            txt = r.read().decode('utf-8', errors='replace')
        t = re.findall(r'!Series_title = (.*)', txt)
        sup = re.findall(r'!Series_supplementary_file = (.*)', txt)
        ns = len(re.findall(r'!Series_sample_id = (.*)', txt))
        t_str = t[0].strip() if t else ''
        print(f'\n[{gse}] n={ns} | {t_str}')
        for s in sup[:5]:
            s_u = s.strip().replace('ftp://', 'https://')
            try:
                req = urllib.request.Request(s_u, method='HEAD', headers={'User-Agent':'Mozilla/5.0'})
                with urllib.request.urlopen(req, timeout=10) as r2:
                    cl = r2.headers.get('Content-Length')
                    sz = f'{int(cl)/1e6:.1f}MB' if cl and cl.isdigit() else str(cl)
            except Exception as e:
                sz = f'err:{e}'
            fn = s_u.split('/')[-1]
            print(f'  {sz:>10}  {fn}')
    except Exception as e:
        print(f'ERR {gse}:', e)
