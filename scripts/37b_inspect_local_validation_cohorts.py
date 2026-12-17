import os, zipfile
import pandas as pd

# 1. Inspect Jin 2025 RJAML clinical Excel (142 Aza+Ven!)
jin_p = r'd:\onedrive\01-研究\2026-32 AML HOX\data\geo\GSE289786\Jin2025_mmc2_clinical.xlsx'
raw_j = pd.read_excel(jin_p, header=None)
print('=== Jin2025 mmc2 top 6 rows ===')
print(raw_j.head(6).to_string())

# 2. Inspect Finland_VENHMA
fin_dir = r'D:\onedrive\03-仓储\09_大件\Finland_VENHMA'
for fn in ['File1_Cohort_annotation_113pts.xlsx', 'File2_Log2CPM_filteredgenes_74pts.xlsx']:
    p = os.path.join(fin_dir, fn)
    if os.path.exists(p):
        xl = pd.ExcelFile(p)
        print(f'\n=== Finland_VENHMA {fn} sheets: {xl.sheet_names} ===')
        for sh in xl.sheet_names[:2]:
            d = pd.read_excel(p, sheet_name=sh, nrows=4)
            print(f'  Sheet {sh} shape_head={d.shape} cols={list(d.columns)[:16]}')

# 3. Inspect FIMM_AML_Malani2022 (515 drugs + RNA-seq!)
fimm_dir = r'D:\onedrive\03-仓储\09_大件\FIMM_AML_Malani2022'
for fn in ['File_2_Drug_library_515D.xlsx', 'File_3.1_Drug_response_sDSS_164S_17Healthy.xlsx', 'File_0_Common_sample_annotation_252S.xlsx', 'File_1.1_Clinical_summary_186_Patients.xlsx']:
    p = os.path.join(fimm_dir, fn)
    if os.path.exists(p):
        xl = pd.ExcelFile(p)
        print(f'\n=== FIMM {fn} sheets: {xl.sheet_names} ===')
        d = pd.read_excel(p, sheet_name=xl.sheet_names[0], nrows=4)
        print(f'  cols={list(d.columns)[:15]}')
        if 'Drug_library' in fn:
            dl = pd.read_excel(p)
            c0 = dl.columns[0]
            # check for S63845, AZD5991, Venetoclax, Azacitidine, Decitabine, Panobinostat, Trametinib, Selumetinib, Dinaciclib, Flavopiridol, Alvocidib, OTX-015, JQ1, Pinometostat, EPZ-5676, MI-2, MI-503
            all_d = ' '.join(dl.astype(str).values.ravel())
            hits = [k for k in ['Venetoclax','Azacitidine','Decitabine','S63845','AZD5991','A-1210477','UMI-77','Navitoclax','Panobinostat','Trametinib','Selumetinib','Alvocidib','Flavopiridol','Dinaciclib','SNS-032','AT7519','JQ1','OTX','Birabresib','Dasatinib','Idelalisib','Rapamycin','Pinometostat','EPZ','MI-','Menin'] if k.lower() in all_d.lower()]
            print('  FIMM 515-drug key hits:', hits)

# Check RNA-seq zip contents in FIMM
z_p = os.path.join(fimm_dir, 'FIMM_AML_Zenodo7274740_RNAseq.zip')
if os.path.exists(z_p):
    with zipfile.ZipFile(z_p) as zf:
        print('  FIMM RNAseq zip files:', zf.namelist()[:12])
