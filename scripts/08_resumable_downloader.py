import os
import sys
import time
import urllib.request

ROOT = r'C:\Users\Shura\.gemini\antigravity\scratch\aml_hox_exploration\data'

def is_valid(path):
    if not os.path.exists(path) or os.path.getsize(path) < 500:
        return False
    with open(path, 'rb') as f:
        head = f.read(8)
    if path.endswith('.gz'):
        return head[:2] == b'\x1f\x8b'
    if path.endswith('.h5'):
        return head[:4] == b'\x89HDF'
    if path.endswith('.xlsx'):
        return head[:2] == b'PK'
    return not head.startswith(b'<!')

def resumable_download(url, out_path, max_retries=12, timeout=35):
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    if is_valid(out_path):
        print(f'[SKIP] {os.path.basename(out_path)} ({os.path.getsize(out_path):,} B)', flush=True)
        return True
    if os.path.exists(out_path):
        os.remove(out_path)
    if url.startswith('ftp://'):
        url = 'https://' + url[6:]

    part = out_path + '.part'
    # Validate existing .part magic bytes if present
    if os.path.exists(part) and os.path.getsize(part) > 8:
        with open(part, 'rb') as f:
            h = f.read(8)
        if (out_path.endswith('.gz') and h[:2] != b'\x1f\x8b') or (out_path.endswith('.xlsx') and h[:2] != b'PK') or (out_path.endswith('.h5') and h[:4] != b'\x89HDF'):
            os.remove(part)

    total_expected = None
    t_start = time.time()
    for attempt in range(1, max_retries + 1):
        offset = os.path.getsize(part) if os.path.exists(part) else 0
        headers = {'User-Agent': 'Mozilla/5.0'}
        if offset > 0:
            headers['Range'] = f'bytes={offset}-'
        try:
            req = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                status = getattr(r, 'status', 200)
                cl = r.headers.get('Content-Length')
                if status == 200:
                    offset = 0
                    mode = 'wb'
                    if cl: total_expected = int(cl)
                elif status == 206:
                    mode = 'ab'
                    cr = r.headers.get('Content-Range', '')
                    if '/' in cr and cr.split('/')[-1].isdigit():
                        total_expected = int(cr.split('/')[-1])
                    elif cl:
                        total_expected = offset + int(cl)
                else:
                    mode = 'wb'
                with open(part, mode) as f:
                    got = offset
                    last_log = time.time()
                    while True:
                        chunk = r.read(32768)
                        if not chunk:
                            break
                        f.write(chunk)
                        got += len(chunk)
                        if time.time() - last_log > 15:
                            spd = (got / 1024.0) / max(time.time() - t_start, 0.1)
                            tot_s = f'/{total_expected/1e6:.2f}MB' if total_expected else ''
                            print(f'   ... {os.path.basename(out_path)}: {got/1e6:.2f}{tot_s} ({spd:.0f} KB/s)', flush=True)
                            last_log = time.time()
            # Check completion
            cur_sz = os.path.getsize(part) if os.path.exists(part) else 0
            if total_expected and cur_sz < total_expected:
                print(f'   [PARTIAL] {os.path.basename(out_path)} {cur_sz:,}/{total_expected:,}, resuming...', flush=True)
                continue
            if not is_valid(part):
                os.remove(part)
                raise ValueError('Magic-byte validation failed')
            os.replace(part, out_path)
            el = time.time() - t_start
            print(f'[OK]   {os.path.basename(out_path)} ({cur_sz:,} B in {el:.1f}s, {(cur_sz/1024)/max(el,0.1):.0f} KB/s)', flush=True)
            return True
        except Exception as e:
            cur_sz = os.path.getsize(part) if os.path.exists(part) else 0
            print(f'   [Retry {attempt}/{max_retries}] {os.path.basename(out_path)} @ {cur_sz:,}B: {e}', flush=True)
            time.sleep(2)
    print(f'[FAIL] {os.path.basename(out_path)}', flush=True)
    return False

TIER1_HMA_AND_MDS = [
    # BeatAML 2.0 van Galen deconvolved hierarchy scores (55 KB!)
    ('https://raw.githubusercontent.com/biodev/beataml2.0_data/main/beataml2_manuscript_vg_cts.xlsx',
     os.path.join(ROOT, 'beataml', 'beataml2_manuscript_vg_cts.xlsx')),
    # HMA cohorts (small & high-value!)
    ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE272nnn/GSE272173/suppl/GSE272173_count.txt.gz',
     os.path.join(ROOT, 'geo', 'GSE272173', 'GSE272173_count.txt.gz')),
    ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE270nnn/GSE270621/suppl/GSE270621_raw_counts.txt.gz',
     os.path.join(ROOT, 'geo', 'GSE270621', 'GSE270621_raw_counts.txt.gz')),
    ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE274nnn/GSE274999/suppl/GSE274999_oralAZA-STAR-counts.txt.gz',
     os.path.join(ROOT, 'geo', 'GSE274999', 'GSE274999_oralAZA-STAR-counts.txt.gz')),
    ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE289nnn/GSE289786/suppl/GSE289786_RJAML_AzaVen_Cohort1_110_Cohort2_32_RawCount.txt.gz',
     os.path.join(ROOT, 'geo', 'GSE289786', 'GSE289786_RJAML_AzaVen_Cohort1_110_Cohort2_32_RawCount.txt.gz')),
    ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE77nnn/GSE77750/matrix/GSE77750_series_matrix.txt.gz',
     os.path.join(ROOT, 'geo', 'GSE77750', 'GSE77750_series_matrix.txt.gz')),
    # Healthy vs MDS RNA-seq (compact count table!)
    ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE114nnn/GSE114922/suppl/GSE114922_Count_table.txt.gz',
     os.path.join(ROOT, 'geo', 'GSE114922', 'GSE114922_Count_table.txt.gz')),
    # Compact Normal human hematopoiesis hierarchy (HSC->MPP->CMP->GMP->MEP->PMN, n=34, GPL570)
    ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE42nnn/GSE42519/matrix/GSE42519_series_matrix.txt.gz',
     os.path.join(ROOT, 'geo', 'GSE42519', 'GSE42519_series_matrix.txt.gz')),
    # Compact Normal vs MDS vs AML CD34+ (n=41) & Normal vs AML (n=64)
    ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE18nnn/GSE18366/matrix/GSE18366_series_matrix.txt.gz',
     os.path.join(ROOT, 'geo', 'GSE18366', 'GSE18366_series_matrix.txt.gz')),
    ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE9nnn/GSE9476/matrix/GSE9476_series_matrix.txt.gz',
     os.path.join(ROOT, 'geo', 'GSE9476', 'GSE9476_series_matrix.txt.gz')),
    # Healthy CD34+ vs MDS CD34+ with clinical/cytopenias/survival (n=176, GPL570)
    ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE58nnn/GSE58831/matrix/GSE58831_series_matrix.txt.gz',
     os.path.join(ROOT, 'geo', 'GSE58831', 'GSE58831_series_matrix.txt.gz')),
    # Full MILE Normal BM vs MDS vs AML (n=870, GPL570 - large, downloaded last)
    ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE15nnn/GSE15061/matrix/GSE15061_series_matrix.txt.gz',
     os.path.join(ROOT, 'geo', 'GSE15061', 'GSE15061_series_matrix.txt.gz')),
]

if __name__ == '__main__':
    print('=== RUNNING RANGE-RESUMABLE DOWNLOADER (TIER 1 & 2: HMA + NORMAL/MDS/AML) ===', flush=True)
    for url, out in TIER1_HMA_AND_MDS:
        resumable_download(url, out)
    print('=== TIER 1 & 2 DOWNLOADS COMPLETE ===', flush=True)
