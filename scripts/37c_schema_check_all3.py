import os, zipfile
import pandas as pd

# 1. Jin2025 full columns & sample ID alignment with GSE289786 raw counts
jin_p = r'd:\onedrive\01-研究\2026-32 AML HOX\data\geo\GSE289786\Jin2025_mmc2_clinical.xlsx'
jin = pd.read_excel(jin_p, header=1)
print('=== Jin2025 RJAML (shape=%s) ===' % (jin.shape,))
print('Cols:', list(jin.columns))
print('ResponseGroup:', jin['ResponseGroup'].value_counts(dropna=False).to_dict())
print('Sample IDs head:', jin['PatientID'].head(8).tolist())
g289 = pd.read_csv(r'd:\onedrive\01-研究\2026-32 AML HOX\results\phaseA_gse289786_du_hox_scores.csv', nrows=5)
print('GSE289786 expr index head:', g289.iloc[:, 0].tolist())
# Also inspect GSE289786 meta title vs description (AML_Patient_001 -> pt001!)
g289_m = pd.read_csv(r'd:\onedrive\01-研究\2026-32 AML HOX\results\gse289786_azaven_processed.csv', nrows=5)
print('GSE289786 processed cols:', list(g289_m.columns)[:12])
print(g289_m.iloc[:5, :6].to_string())

# 2. Finland_VENHMA
fin_dir = r'D:\onedrive\03-仓储\09_大件\Finland_VENHMA'
f1 = pd.read_excel(os.path.join(fin_dir, 'File1_Cohort_annotation_113pts.xlsx'))
f2 = pd.read_excel(os.path.join(fin_dir, 'File2_Log2CPM_filteredgenes_74pts.xlsx'), nrows=4)
print('\n=== Finland_VENHMA ===')
print('File1 shape:', f1.shape, 'cols:', list(f1.columns))
print(f1.head(3).to_string())
print('File2 shape_head:', f2.shape, 'cols[:10]:', list(f2.columns)[:10])

# 3. FIMM_AML_Malani2022
fimm_dir = r'D:\onedrive\03-仓储\09_大件\FIMM_AML_Malani2022'
f_ann = pd.read_excel(os.path.join(fimm_dir, 'File_0_Common_sample_annotation_252S.xlsx'))
f_drg = pd.read_excel(os.path.join(fimm_dir, 'File_3.1_Drug_response_sDSS_164S_17Healthy.xlsx'), nrows=4)
f_lib = pd.read_excel(os.path.join(fimm_dir, 'File_2_Drug_library_515D.xlsx'))
print('\n=== FIMM_AML_Malani2022 ===')
print('Sample annot shape:', f_ann.shape, 'cols:', list(f_ann.columns))
print('Drug sDSS cols[:10]:', list(f_drg.columns)[:10])
print('Drug lib shape:', f_lib.shape, 'cols:', list(f_lib.columns)[:8])
dnames = f_lib[f_lib.columns[1]].astype(str).tolist() if f_lib.shape[1] > 1 else f_lib[f_lib.columns[0]].astype(str).tolist()
for kw in ['venetoclax','azacitidine','decitabine','s63845','azd5991','a-1210477','navitoclax','panobinostat','trametinib','selumetinib','alvocidib','flavopiridol','dinaciclib','sns-032','at7519','jq1','otx','birabresib','dasatinib','idelalisib','rapamycin','everolimus','pinometostat','epz','menin','mi-']:
    m = [x for x in dnames if kw in x.lower()]
    if m: print(f'  FIMM drug match [{kw}]: {m[:5]}')
with zipfile.ZipFile(os.path.join(fimm_dir, 'FIMM_AML_Zenodo7274740_RNAseq.zip')) as zf:
    print('  FIMM RNAseq zip:', zf.namelist()[:10])
