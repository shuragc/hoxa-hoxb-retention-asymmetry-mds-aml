import os, json, urllib.request
import numpy as np
import pandas as pd
from scipy import stats

BASE = r'd:\onedrive\01-研究\2026-32 AML HOX'
DATA = os.path.join(BASE, 'data')
RES = os.path.join(BASE, 'results')

# 1. Fetch exact dataset_gene_probes_values query template from ucscXena/xenaPython GitHub!
xq_url = 'https://raw.githubusercontent.com/ucscXena/xenaPython/master/xenaPython/dataset_gene_probes_values.xq'
try:
    with urllib.request.urlopen(urllib.request.Request(xq_url, headers={'User-Agent':'Mozilla/5.0'}), timeout=15) as r:
        xq_txt = r.read().decode('utf-8')
    print('Fetched dataset_gene_probes_values.xq:\n', xq_txt)
except Exception as e:
    print('xq fetch err:', e)
    # Try listing xenaPython repo queries
    u_api = 'https://api.github.com/repos/ucscXena/xenaPython/contents/xenaPython'
    with urllib.request.urlopen(urllib.request.Request(u_api, headers={'User-Agent':'Mozilla/5.0'}), timeout=15) as r:
        items = json.loads(r.read().decode())
    print('xenaPython files:', [x['name'] for x in items])
    # Also fetch xenaQuery.py
    u_py = 'https://raw.githubusercontent.com/ucscXena/xenaPython/master/xenaPython/xenaQuery.py'
    with urllib.request.urlopen(urllib.request.Request(u_py, headers={'User-Agent':'Mozilla/5.0'}), timeout=15) as r:
        py_txt = r.read().decode('utf-8')
    for i, line in enumerate(py_txt.splitlines()):
        if 'gene_probe' in line.lower() or 'probemap' in line.lower() or 'dataset_gene' in line.lower():
            print(f'  L{i+1}: {line}')
