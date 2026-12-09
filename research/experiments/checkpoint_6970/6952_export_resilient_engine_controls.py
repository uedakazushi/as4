from pathlib import Path
import json,struct,gzip,subprocess,hashlib
records=[]
def write_fixture(path,bad=False):
 raw=bytearray(struct.pack('<IIII',0x41533456,13,2,1))
 for key in [1,2,6000]:
  raw+=struct.pack('<II',key,2)
  for word in [16,256]:
   ep=[0]*13;poly={1:1,256:1}if key==1 else{256:1,0:1}
   if key==6000:poly={0:1};ep[0 if bad and word==256 else 5]=1
   raw+=struct.pack('<QI',word,1)+b'1'+struct.pack('<13q',*ep)+struct.pack('<I',len(poly))
   for e,c in sorted(poly.items(),reverse=True):b=str(c).encode();raw+=struct.pack('<II',e,len(b))+b
 Path(path).write_bytes(raw)
for bad in [False,True]:
 name='changed_target'if bad else'positive';source='work/6952_'+name+'.bin';write_fixture(source,bad);prefix='work/6952_'+name+'_completion'
 with open(prefix+'.txt','w')as log:r=subprocess.run(['work/6951_export_resilient_known_factor_prefix',source,prefix,'5','-','compact-only','-','auto'],stdout=log,stderr=subprocess.STDOUT)
 assert r.returncode==0,(name,Path(prefix+'.txt').read_text());q=json.load(open(prefix+'_report.json'));assert q['completion_events']==1 and q['unit_pivots']==1 and q['all_targets_zero']==(not bad)
 witness=json.load(open(prefix+'_auto_unitizer_0_row_witness.json'))['witness'];assert witness['QQ_target_known_factor_index']==5 and witness['QQ_target_is_known_factor_and_source_weights_divided_by_it']
 op=json.load(open(prefix+'_unitizer_0_applied.json'));assert op['source_span_preserved_by_known_unit_determinant']and op['all_column_rows_independent_ZZ_verified']==2 and op['actual_nonpivot_plus_one_rejected']
 raw=gzip.decompress(Path(prefix+'_factorized.bin.gz').read_bytes());magic,units,ns,nt=struct.unpack_from('<IIII',raw);assert(magic,units,nt)==(0x41533456,13,1)
 if not bad:assert ns==0 and struct.unpack_from('<II',raw,16)==(6000,0)and len(raw)==24
 records.append(dict(case=name,all_targets_zero=q['all_targets_zero'],known_factor_index=5,completion_events=1,pivots=1))
for name in ['positive','changed_target']:
 prefix='work/6952_'+name+'_completion';pre=json.load(open(prefix+'_pre_export_arithmetic_checkpoint.json'));assert pre['completed_unit_pivots']==1 and pre['completion_events']==1 and pre['only_uniform_R13_membership_conclusions_authorized'];assert Path(prefix+'_pivots.txt').exists()and not Path(prefix+'_factorized.bin.gz.incomplete').exists()and Path(prefix+'_factorized.bin.gz').exists()
out=dict(status='PASS_EXPORT_RESILIENT_KNOWN_FACTOR_ENGINE_FULL_ZERO_CHANGED_TARGET_NONZERO_OPERATOR_TRACE_BEFORE_EXPORT_AND_FINAL_FILE_CONTROLS',cases=records,pre_export_trace_saved=True,incomplete_suffix_absent_after_success=True,scope='Exact low-dimensional controls. Real interrupted export remains FAILED; fresh real retry must be checked separately.')
Path('work/6952_export_resilient_engine_controls.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'])
