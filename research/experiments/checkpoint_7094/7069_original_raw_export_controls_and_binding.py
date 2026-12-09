from pathlib import Path
import gzip,json,struct,subprocess,hashlib,time
start=time.monotonic()
def meta(prefix):
 m=json.load(gzip.open(prefix+'_column_units.json.gz','rt'));ns=sum(c['source']for c in m['columns']);nt=len(m['columns'])-ns;dest=prefix+'_units_for_independent.txt'
 with open(dest,'w')as f:
  print(ns,nt,file=f)
  for c in m['columns']:print(c['key'],c['QQscalar'],*c['factor_powers'],file=f)
 return dest
raw=bytearray(struct.pack('<IIII',0x4153344B,0,2,1));cols=[(1,{16:{257:1,256:-1,1:-6,0:6},256:{256:1,0:-2}}),(2,{16:{1:1,0:-3},256:{1:1,0:-3}}),(6000,{16:{257:1,0:1},256:{256:3,0:1}})]
for key,c in cols:
 raw+=struct.pack('<II',key,len(c))
 for row,d in sorted(c.items()):
  raw+=struct.pack('<QI',row,len(d))
  for e,v in sorted(d.items(),reverse=True):b=str(v).encode();raw+=struct.pack('<II',e,len(b))+b
fixture=Path('work/7069_original_raw_fixture.bin');fixture.write_bytes(raw);prefix='work/7069_original_raw_control'
with open(prefix+'.txt','w')as f:subprocess.run(['work/7065_specialize_original_raw_kappa3',str(fixture),prefix],check=True,stdout=f,stderr=subprocess.STDOUT)
with open(prefix+'_independent.txt','w')as f:subprocess.run(['work/7068_independent_original_raw_kappa3_export',str(fixture),prefix+'_raw_univariate.bin.gz',meta(prefix),prefix+'_independent.json'],check=True,stdout=f,stderr=subprocess.STDOUT)
r=json.load(open(prefix+'_report.json'));assert r['zero_specialized_entry_records']==2 and r['sources']==2 and r['targets']==1
root=Path('work/6319_three_L_residual_source.bin');expected=json.load(open('work/6702_fresh_global_original_L_residual_binding.json'));sha=hashlib.file_digest(root.open('rb'),'sha256').hexdigest();assert sha==expected['PL_residual_binary_sha256']
prefix='work/7066_original_root_fixed_kappa3'
with open('work/7069_original_root_all_entry_binding.txt','w')as f:subprocess.run(['work/7068_independent_original_raw_kappa3_export',str(root),prefix+'_raw_univariate.bin.gz',meta(prefix),'work/7069_original_root_all_entry_binding.json'],check=True,stdout=f,stderr=subprocess.STDOUT)
q={'status':'PASS_ORIGINAL_RAW_KAPPA3_EXPORT_CONTROLS_AND_ALL_ACTUAL_ORIGINAL_ROOT_COEFFICIENTS_INTEGER_BINDING','original_root_sha256':sha,'root_is_full_byte_identical_to_fresh_original_N54_C228_Q15_Pf495_and817_unit_prefix_build6702':True,'original_source_binding_report':'work/6702_fresh_global_original_L_residual_binding.json','source_binding_report_sha256':hashlib.sha256(Path('work/6702_fresh_global_original_L_residual_binding.json').read_bytes()).hexdigest(),'controls_mixed_original_variables_and_identically_zero_source_column':True,'all_entry_integer_binding':'work/7069_original_root_all_entry_binding.json','scope':'Direct original817-prefix PL root route, bypasses ALL later bivariate global unit-completion/unknown-pivot/row-projection stages. Original L and flat6 NOT assumed.','seconds':time.monotonic()-start};Path('work/7069_original_root_source_binding_summary.json').write_text(json.dumps(q,indent=2)+'\n');print(q['status'],q['seconds'])
