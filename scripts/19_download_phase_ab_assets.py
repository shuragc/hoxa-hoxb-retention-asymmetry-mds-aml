import os
import re
import time
import urllib.request

BASE = r'd:\onedrive\01-研究\2026-32 AML HOX'
DATA = os.path.join(BASE, 'data')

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

def resumable_download(url, out_path, max_retries=15, timeout=45):
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    if is_valid(out_path):
        print(f'[SKIP] {os.path.basename(out_path)} ({os.path.getsize(out_path):,} B)', flush=True)
        return True
    if os.path.exists(out_path):
        os.remove(out_path)
    if url.startswith('ftp://'):
        url = 'https://' + url[6:]

    part = out_path + '.part'
    if os.path.exists(part) and os.path.getsize(part) > 8:
        with open(part, 'rb') as f:
            h = f.read(8)
        if (out_path.endswith('.gz') and h[:2] != b'\x1f\x8b') or (out_path.endswith('.h5') and h[:4] != b'\x89HDF') or h.startswith(b'<!'):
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
                    if cl:
                        total_expected = int(cl)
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
                        chunk = r.read(65536)
                        if not chunk:
                            break
                        f.write(chunk)
                        got += len(chunk)
                        if time.time() - last_log > 20:
                            spd = ((got - offset) / 1024.0) / max(time.time() - t_start, 0.1)
                            tot_s = f'/{total_expected/1e6:.2f}MB' if total_expected else ''
                            print(f'   ... {os.path.basename(out_path)}: {got/1e6:.2f}{tot_s} ({spd:.0f} KB/s)', flush=True)
                            last_log = time.time()
            cur_sz = os.path.getsize(part) if os.path.exists(part) else 0
            if total_expected and cur_sz < total_expected:
                print(f'   [PARTIAL] {os.path.basename(out_path)} {cur_sz:,}/{total_expected:,}, resuming...', flush=True)
                continue
            if not is_valid(part):
                os.remove(part)
                raise ValueError('Magic-byte validation failed')
            os.replace(part, out_path)
            el = time.time() - t_start
            print(f'[OK]   {os.path.basename(out_path)} ({cur_sz:,} B in {el:.1f}s)', flush=True)
            return True
        except Exception as e:
            cur_sz = os.path.getsize(part) if os.path.exists(part) else 0
            print(f'   [Retry {attempt}/{max_retries}] {os.path.basename(out_path)} @ {cur_sz:,}B: {e}', flush=True)
            time.sleep(2)
    print(f'[FAIL] {os.path.basename(out_path)}', flush=True)
    return False

if __name__ == '__main__':
    print('=== STEP 1: BeatAML 2.0 Ex Vivo Drug AUC ===', flush=True)
    resumable_download(
        'https://media.githubusercontent.com/media/biodev/beataml2.0_data/main/beataml_probit_curve_fits_v4_dbgap.txt',
        os.path.join(DATA, 'beataml', 'beataml_probit_curve_fits_v4_dbgap.txt')
    )

    print('=== STEP 2: Remaining GSE180298 Donors (mds3, mds4, elderly3, young3, young4, young5) ===', flush=True)
    url = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE180298&targ=gsm&form=text&view=brief'
    with urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'}), timeout=45) as r:
        txt = r.read().decode('utf-8', errors='replace')
    smap = {}
    for b in txt.split('^SAMPLE = ')[1:]:
        suppl = re.findall(r'!Sample_supplementary_file_\d+ = (.*)', b)
        h5s = [s.strip() for s in suppl if s.strip().endswith('.h5')]
        if h5s:
            u = h5s[0]
            fn = u.split('/')[-1]
            sid = fn.replace('_filtered_feature_bc_matrix.h5', '').split('_', 1)[1]
            smap[sid] = (fn, u)

    order = ['mds3', 'mds4', 'elderly3', 'young3', 'young4', 'young5']
    g180_dir = os.path.join(DATA, 'scrna', 'GSE180298')
    for sid in order:
        if sid in smap:
            fn, u = smap[sid]
            resumable_download(u, os.path.join(g180_dir, fn), max_retries=15, timeout=45)
        else:
            print(f'[WARN] {sid} not found in GSM list: {list(smap.keys())}', flush=True)
    print('=== PHASE A/B ASSET DOWNLOADS COMPLETE ===', flush=True)
