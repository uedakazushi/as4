from pathlib import Path
import struct,json,gzip,subprocess
sourcecols=[(1,[{256:1,0:1},{257:1,1:1,256:2,0:2}]),(2,[{256:1,0:2},{257:1,1:2,256:2,0:4}])]
def write(path,bad=False):
 raw=bytearray(struct.pack('<IIII',0x41533456,13,2,1));columns=sourcecols+[(6000,[{0:1},{1:1,0:3 if bad else 2}])]
 for key,col in columns:
  raw+=struct.pack('<II',key,2)
  for word,poly in zip([16,256],col):
   raw+=struct.pack('<QI',word,1)+b'1'+bytes(13*8)+struct.pack('<I',len(poly))
   for e,c in poly.items():
    bs=str(c).encode();raw+=struct.pack('<II',e,len(bs))+bs
 Path(path).write_bytes(raw)
def run(source,prefix):
 with open(prefix+'.txt','w')as log:r=subprocess.run(['work/6811_exact_redundant_row_reduction',source,'work/6812_pair.txt',prefix],stdout=log,stderr=subprocess.STDOUT)
 assert r.returncode==0,(prefix,Path(prefix+'.txt').read_text());return json.load(open(prefix+'_report.json'))
Path('work/6812_pair.txt').write_text('1\n2 16 256\n');write('work/6812_nonunit_multiplier_module.bin');write('work/6812_changed_actual_target_module.bin',True)
a=run('work/6812_nonunit_multiplier_module.bin','work/6812_nonunit_multiplier_reduced');assert a['removed_rows']==[256]and a['new_word_rows']==1
relation=a['relations'][0];assert relation['valid']and relation['rho_unknown_numerator']=='k+2'and not relation['rho_is_known_unit']and relation['all_augmented_columns_independent_ZZ_checked']==3 and relation['actual_target_row_plus_one_rejected']
b=run('work/6812_changed_actual_target_module.bin','work/6812_changed_actual_target_rejected');assert not b['removed_rows']and b['new_word_rows']==2 and b['rejected_finite_candidate_pairs']==1
# rho=0 at k=-2 is INSIDE the declared localization, e.g tau=3. No rho inverse.
k,t=-2,3;sf=[k,t,t-2,t-4,k*k-k*t+2*k+1,k-1,k+1,(k+5)*t-6*k+6,(5*k+1)*t+6*k-6,k-2,2*k-1,k-8,8*k-1];assert all(sf)and k+2==0
assert[(k+2)*(t+1),(k+2)*(t+2),k+2]==[0,0,0]
r=dict(status='PASS_EXACT_NONUNIT_ROW_MULTIPLIER_DELETION_ALL_SOURCE_TARGET_ZZ_IDENTITIES_ZERO_SPECIALIZATION_AND_CHANGED_TARGET_NEGATIVE',rho='k+2',rho_is_not_a_unit=True,all_source_and_target_columns_checked=True,actual_target_plus_one_rejected=True,changed_actual_target_prevents_row_deletion=True,valid_even_at_rho_zero_inside_declared_base={'kappa':k,'tau':t},scope='Exact localized-module row-deletion controls only, not classification.')
Path('work/6812_exact_row_reduction_controls.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'])
