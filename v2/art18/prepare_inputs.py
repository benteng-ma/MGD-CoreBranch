"""Extract only, for maintainers. The included inputs/ are sufficient for render.py."""
from pathlib import Path
from zipfile import ZipFile
import sys,io,json,hashlib
import pandas as pd
wd=Path(__file__).resolve().parent
out=wd/'inputs'
out.mkdir(exist_ok=True)
b=Path(sys.argv[1]) # 03_final_package/MGD_Sensitivity_2026-12-24
book=Path(sys.argv[2]) # 03_final_package/MGD_CoreBranch_BiologyDirect_v1.1.0_INITIAL_SUBMISSION_READY_v4/Additional_file_3.xlsx
rows=[]
def h(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def note(n,f,key,caption):
 rows.append(dict(input=n,sha256=h(out/n),origin=f.parent.name+'/'+f.name,source_sha256=h(f),archive_member_or_sheet=key,columns=caption))
code=b/'Supplementary_Code.zip'
with ZipFile(code) as z:
 for key in z.namelist():
  if '/figure1/inputs/' in key and key.endswith('.csv') and 'interpretation' not in key:
   n=Path(key).name
   (out/n).write_bytes(z.read(key))
   note(n,code,key,'original table')
for sheet in ['Awat2_state_composition','Awat2_state_defense','Hsd3b6_FDR_UP','Hsd3b6_FDR_DOWN','CrossModel_overlap','Awat2_WTref_GSEA_summary']:
 d=pd.read_excel(book, sheet_name=sheet,engine='openpyxl')
 if sheet=='CrossModel_overlap':
  d=d[['Gene','Hsd3b6_log2FC','Awat2_KO_above_all_WT']]
 n=sheet+'.tsv'
 d.to_csv(out/n,sep='\t',index=False,lineterminator='\n')
 note(n,book,sheet,list(d.columns))
results=b/'Supplementary_Results.zip'
with ZipFile(results) as z:
 for key in z.namelist():
  if 'DUAL_AXIS_CLASS_PROFILES_V3' in key or 'UVB_LIPID_CLASS_SUMMARY' in key:
   d=pd.read_csv(io.BytesIO(z.read(key)),sep='\t',float_precision='round_trip')
   if 'DUAL_AXIS_CLASS_PROFILES_V3' in key:
    d=d[d.profile_label.isin(['UVB','MR_by_UVB'])][['dataset','contrast','profile_label','module_class','class_effect']]
    n='rat_class_effects.tsv'
   else:
    d=d[['lipid_class','species_count','median_log2_UVB_to_control_ratio','positive_species_count','negative_species_count']]
    n='rat_lipids.tsv'
   d.to_csv(out/n,sep='\t',index=False,lineterminator='\n')
   note(n,results,key,list(d.columns))
assert len(rows)==12
(wd/'sources.json').write_text(json.dumps(rows,indent=2),encoding='utf8')

