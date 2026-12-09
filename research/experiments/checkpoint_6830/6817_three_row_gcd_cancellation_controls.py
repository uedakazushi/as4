from pathlib import Path
import struct,json,subprocess
rows=[16,256,4096]
def write(path,bad=False):
 columns=[(1,[{0:1},{},{0:1}]),(2,[{},{256:1,0:1},{256:1,0:1}]),(6000,[{0:1},{256:1,0:1},{256:1,0:3 if bad else 2}])]
 raw=bytearray(struct.pack('<IIII',0x41533456,13,2,1))
 for key,col in columns:
  active=[(word,poly)for word,poly in zip(rows,col)if poly];raw+=struct.pack('<II',key,len(active))
  for word,poly in active:
   raw+=struct.pack('<QI',word,1)+b'1'+bytes(13*8)+struct.pack('<I',len(poly))
   for e,c in poly.items():
    bs=str(c).encode();raw+=struct.pack('<II',e,len(bs))+bs
 Path(path).write_bytes(raw)
def run(source,prefix):
 with open(prefix+'.txt','w')as log:r=subprocess.run(['work/6816_exact_gcd_cancelled_three_row_reduction',source,'work/6817_triple.txt',prefix],stdout=log,stderr=subprocess.STDOUT)
 assert r.returncode==0,(prefix,Path(prefix+'.txt').read_text());return json.load(open(prefix+'_report.json'))
Path('work/6817_triple.txt').write_text('1\n16 256 4096 1 2\n');write('work/6817_gcd_rankdrop_source.bin');write('work/6817_changed_actual_target_source.bin',True)
a=run('work/6817_gcd_rankdrop_source.bin','work/6817_gcd_rankdrop_reduced');assert a['removed_rows']==[4096]and a['new_word_rows']==2
r=a['relations_in_deletion_order'][0];assert r['valid']and r['cancelled_common_unknown_polynomial']=='tau+1'and r['all_augmented_columns_independent_ZZ_checked']==3 and r['actual_target_deleted_row_plus_one_rejected']
assert r['retained_rows']==[16,256]and all(v['QQscalar']=='1'and v['unknown_numerator']=='1'and not any(v['known_factor_powers'])for v in r['rho'])
b=run('work/6817_changed_actual_target_source.bin','work/6817_changed_actual_target_rejected');assert not b['removed_rows']and b['rejected_finite_candidates']==1
k,t=3,-1;sf=[k,t,t-2,t-4,k*k-k*t+2*k+1,k-1,k+1,(k+5)*t-6*k+6,(5*k+1)*t+6*k-6,k-2,2*k-1,k-8,8*k-1];assert all(sf)and t+1==0
r=dict(status='PASS_EXACT_COMMON_UNKNOWN_FACTOR_CANCELLATION_THREE_ROW_REDUCTION_AT_ACTUAL_RANK_DROP_AND_CHANGED_TARGET_REJECTED',cancelled_unknown_factor='tau+1',factor_zero_specialization_inside_declared_base={'kappa':k,'tau':t},source_rank_drops_at_factor_zero=True,deleted_row_coefficient_after_cancellation_is_one=True,source_and_target_reconstruction_identity_valid_at_factor_zero=True,all_augmented_columns_independent_ZZ_checked=True,actual_target_plusone_rejected=True,changed_actual_target_prevents_deletion=True,scope='Exact localized-module syzygy implementation controls, not a global AS4 theorem.')
Path('work/6817_three_row_gcd_cancellation_controls.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'])
