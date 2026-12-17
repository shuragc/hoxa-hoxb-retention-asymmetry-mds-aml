import concurrent.futures
import gzip
import io
import json
import re
import urllib.request

def fetch_bytes(url, max_bytes=None, timeout=15):
    req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read(max_bytes) if max_bytes else r.read()

def fetch_json(url, timeout=15):
    return json.loads(fetch_bytes(url, timeout=timeout).decode('utf-8'))

def inspect_geo(gse):
    prefix = gse[:-3] + 'nnn'
    base = f'https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse}'
    info = {'gse': gse, 'suppl': [], 'matrix': [], 'sample_chars': []}
    for sub in ['suppl/', 'matrix/']:
        try:
            html = fetch_bytes(f'{base}/{sub}', max_bytes=120000, timeout=12).decode('utf-8', errors='replace')
            files = re.findall(r'href="([^"?/][^"]*)"', html)
            files = [f for f in files if not f.startswith('http') and f != '../']
            info['suppl' if sub == 'suppl/' else 'matrix'] = files[:20]
        except Exception as e:
            info['suppl' if sub == 'suppl/' else 'matrix'] = [f'ERR: {e}']
    if info['matrix'] and not str(info['matrix'][0]).startswith('ERR'):
        mfile = info['matrix'][0]
        try:
            req = urllib.request.Request(f'{base}/matrix/{mfile}', headers={'User-Agent': 'Mozilla/5.0', 'Range': 'bytes=0-65535'})
            with urllib.request.urlopen(req, timeout=12) as r:
                raw = r.read(65536)
            d = gzip.GzipFile(fileobj=io.BytesIO(raw))
            lines = []
            try:
                for _ in range(100):
                    line = d.readline().decode('utf-8', errors='replace').strip()
                    if not line:
                        break
                    if line.startswith(('!Sample_title', '!Sample_characteristics_ch1', '!Sample_source_name_ch1', '!Series_overall_design')):
                        parts = line.split('\t')
                        lines.append(parts[0] + ': ' + ' | '.join(parts[1:6]))
                    if line.startswith('!series_matrix_table_begin'):
                        lines.append('HAS_MATRIX_TABLE')
                        break
            except Exception:
                pass
            info['sample_chars'] = lines
        except Exception as e:
            info['sample_chars'] = [f'ERR: {e}']
    return info

candidates = [
    'GSE15061', 'GSE13159', 'GSE58831', 'GSE19429', 'GSE114922', 'GSE111085',
    'GSE77750', 'GSE281562', 'GSE274999', 'GSE272173', 'GSE289786', 'GSE270621', 'GSE315856',
    'GSE116256', 'GSE180298', 'GSE205490', 'GSE185381'
]

print('=== INSPECTING GEO CANDIDATES (parallel) ===', flush=True)
out = {}
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
    futs = {ex.submit(inspect_geo, g): g for g in candidates}
    for fut in concurrent.futures.as_completed(futs):
        g = futs[fut]
        info = fut.result()
        out[g] = info

for gse in candidates:
    info = out[gse]
    print(f"\n--- {gse} ---", flush=True)
    print("  Matrix:", info['matrix'][:3], flush=True)
    print("  Suppl:", info['suppl'][:6], flush=True)
    for c in info['sample_chars'][:6]:
        print("  Meta:", c[:150], flush=True)

print('\n=== INSPECTING cBioPortal STUDIES ===', flush=True)
cbio = {}
for sid in ['aml_ohsu_2022', 'aml_ohsu_2018', 'laml_tcga_pan_can_atlas_2018']:
    try:
        profs = fetch_json(f'https://www.cbioportal.org/api/studies/{sid}/molecular-profiles')
        clin = fetch_json(f'https://www.cbioportal.org/api/studies/{sid}/clinical-attributes')
        cbio[sid] = {
            'profiles': [(p['molecularProfileId'], p['molecularAlterationType'], p['datatype']) for p in profs],
            'clinical_attrs': [(c['clinicalAttributeId'], c['displayName'], c['patientAttribute']) for c in clin]
        }
        print(f"\n--- cBioPortal: {sid} ---", flush=True)
        print("  Profiles:", [p[0] for p in cbio[sid]['profiles']], flush=True)
        interesting = [c[0] for c in cbio[sid]['clinical_attrs'] if any(k in (c[0]+' '+c[1]).lower() for k in ['os_', 'surv', 'vital', 'blast', 'wbc', 'hgb', 'hemo', 'plt', 'plat', 'anc', 'neut', 'mds', 'eln', 'fab', 'treat', 'aza', 'decit', 'venet', 'resp', 'cyto', 'diagnosis', 'group', 'status', 'sample_type', 'normal', 'prior', 'regimen'])]
        print("  Key clinical attrs:", interesting[:35], flush=True)
    except Exception as e:
        print(f"  ERR {sid}: {e}", flush=True)

with open(r'C:\Users\Shura\.gemini\antigravity\scratch\aml_hox_exploration\candidate_inspection.json', 'w', encoding='utf-8') as f:
    json.dump({'geo': out, 'cbioportal': cbio}, f, indent=2, ensure_ascii=False)
print('\nDone inspecting candidates.', flush=True)
