from pathlib import Path
import struct,json,subprocess,gzip
cases=[]
def fixture(path,bad=False):
 raw=bytearray(struct.pack('<IIII',0x41533456,13,2,1))
 for key in [1,2,6000]:
  raw+=struct.pack('<II',key,2)
  for word in [16,256]:
   ep=[0]*13;poly={257:1,3:1,768:1}if key==1 else{256:1,3:1,768:1}
   if key==6000:
    if bad and word==256:poly={257:1,256:-1,0:1}
    else:poly={0:1};ep[1]=ep[5]=1
   raw+=struct.pack('<QI',word,1)+b'1'+struct.pack('<13q',*ep)+struct.pack('<I',len(poly))
   for e,c in sorted(poly.items(),reverse=True):b=str(c).encode();raw+=struct.pack('<II',e,len(b))+b
 Path(path).write_bytes(raw)
for bad in [False,True]:
 name='changed_target'if bad else'positive';source='work/7009_'+name+'.bin';fixture(source,bad);prefix='work/7009_'+name+'_new'
 with open(prefix+'.txt','w')as f:r=subprocess.run(['work/7006_shifted_known_unit_completion_prefix',source,prefix,'5','-','compact-only','-','auto'],stdout=f,stderr=subprocess.STDOUT)
 assert r.returncode==0,(name,Path(prefix+'.txt').read_text());q=json.load(open(prefix+'_report.json'));assert q['unit_pivots']==q['completion_events']==1 and q['all_targets_zero']==(not bad)
 w=json.load(open(prefix+'_auto_unitizer_0_row_witness.json'))['witness'];assert w['QQ_target_known_factor_index']==-3 and w['QQ_target_is_shifted_known_factor']and w['nonzero_weights']==2
 op=json.load(open(prefix+'_unitizer_0_applied.json'));assert op['all_column_rows_independent_ZZ_verified']==2 and op['actual_nonpivot_plus_one_rejected']and op['source_span_preserved_by_known_unit_determinant']
 raw=gzip.decompress(Path(prefix+'_factorized.bin.gz').read_bytes())
 if not bad:assert struct.unpack('<IIIIII',raw)==(0x41533456,13,0,1,6000,0)
 cases.append(dict(case=name,target_unit_polynomial=w['QQ_target_polynomial'],all_targets_zero=q['all_targets_zero'],completion_events=1,pivots=1))
# The previous monomial + SINGLE-factor helper does not find this known-unit PRODUCT.
prefix='work/7009_positive_old_bounded_method'
with open(prefix+'.txt','w')as f:r=subprocess.run(['work/7001_RREF_unit_product_completion_prefix','work/7009_positive.bin',prefix,'5','-','compact-only','-','auto'],stdout=f,stderr=subprocess.STDOUT)
assert r.returncode==0;q=json.load(open(prefix+'_report.json'));assert q['completion_events']==q['unit_pivots']==0 and not q['all_targets_zero']
out=dict(status='PASS_NEW_SHIFTED_KNOWN_FACTOR_COMPLETION_TO_ZERO_ACTUAL_TARGET_PLUS_ONE_NONZERO_PREVIOUS_RREF_BASIS_UNIT_PRODUCT_BOUNDED_METHOD_DOES_NOT_COMPLETE',cases=cases,previous_method_completion_events=0,previous_method_pivots=0,previous_method_still_nonzero=True,unknown_factors_not_inverted=True,scope='Exact differential small-module controls. Previous bounded search noncompletion is not a nonmembership claim. No real AS classification claim.')
Path('work/7009_shifted_known_unit_full_engine_controls.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'])
