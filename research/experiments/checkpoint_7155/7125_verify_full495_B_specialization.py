from pathlib import Path
import json,gzip,subprocess,hashlib
source=Path('work/6602_original_nine_all495_Pf_flat_B_source.bin');expected=json.load(open('work/6602_all_original_Pf_general_nine_binding.json'));assert hashlib.file_digest(source.open('rb'),'sha256').hexdigest()==expected['new_full_source_sha256'];m=json.load(gzip.open('work/7114_full495_conditional_B_fixed_kappa3_column_units.json.gz','rt'))
with open('work/7125_full495_B_column_units.txt','w')as f:
 print(1203,3,file=f)
 for c in m['columns']:print(c['key'],c['QQscalar'],*c['factor_powers'],file=f)
with open('work/7125_full495_B_all_entry_binding.txt','w')as f:r=subprocess.run(['work/7068_independent_original_raw_kappa3_export',str(source),'work/7114_full495_conditional_B_fixed_kappa3_raw_univariate.bin.gz','work/7125_full495_B_column_units.txt','work/7125_full495_B_all_entry_binding.json'],stdout=f,stderr=subprocess.STDOUT)
assert r.returncode==0
print(json.load(open('work/7125_full495_B_all_entry_binding.json'))['status'])
