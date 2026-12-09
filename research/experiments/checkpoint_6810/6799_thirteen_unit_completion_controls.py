from pathlib import Path
import gzip,json,subprocess,struct
exe='work/6798_thirteen_known_unit_completion_prefix'
def run(exe,source,prefix,weight='-',auto=False):
 args=[exe,source,'work/'+prefix,'20','-','compact-only',weight]+(['auto']if auto else[])
 with open('work/'+prefix+'.txt','w')as log:r=subprocess.run(args,stdout=log,stderr=subprocess.STDOUT)
 assert r.returncode==0,(prefix,Path('work/'+prefix+'.txt').read_text())
 return json.load(open('work/'+prefix+'_report.json'))
r=run(exe,'work/6757_toy_module_source.bin','6799_auto_single',auto=True);assert r['all_targets_zero']and r['unit_pivots']==1
def strip_zero_new_unit_coordinates(data):
 magic,count,ns,nt=struct.unpack_from('<IIII',data);assert magic==0x41533456 and count==13;at=16;out=bytearray(struct.pack('<IIII',0x41533455,0,ns,nt))
 for _ in range(ns+nt):
  key,nr=struct.unpack_from('<II',data,at);out+=data[at:at+8];at+=8
  for _ in range(nr):
   word,nq=struct.unpack_from('<QI',data,at);out+=data[at:at+12+nq];at+=12+nq
   ex=struct.unpack_from('<13q',data,at);assert ex[9:]==(0,0,0,0);out+=data[at:at+72];at+=104
   nn=struct.unpack_from('<I',data,at)[0];out+=data[at:at+4];at+=4
   for _ in range(nn):
    e,nc=struct.unpack_from('<II',data,at);out+=data[at:at+8+nc];at+=8+nc
 assert at==len(data);return bytes(out)
assert strip_zero_new_unit_coordinates(gzip.decompress(Path('work/6799_auto_single_factorized.bin.gz').read_bytes()))==Path('work/6757_completed_toy_factorized.bin').read_bytes()
rows=[16,256,4096,65536];cols=[(1,[{1:1,0:2},{256:1,0:1},{},{}]),(2,[{1:1,0:3},{256:1,0:2},{},{}]),(3,[{},{},{1:1,0:2},{256:1,0:1}]),(4,[{},{},{1:1,0:3},{256:1,0:2}]),(6000,[{0:1},{0:1},{},{}]),(6001,[{},{},{0:1},{0:1}])]
raw=bytearray(struct.pack('<IIII',0x4153344B,0,4,2))
for key,col in cols:
 active=[(row,poly)for row,poly in zip(rows,col)if poly];raw+=struct.pack('<II',key,len(active))
 for row,poly in active:
  raw+=struct.pack('<QI',row,len(poly))
  for e,c in poly.items():
   bs=str(c).encode();raw+=struct.pack('<II',e,len(bs))+bs
source=Path('work/6799_double_stall_source.bin');source.write_bytes(raw)
r=run(exe,str(source),'6799_auto_double',auto=True);assert r['all_targets_zero']and r['unit_pivots']==2
applied=[json.load(open(f'work/6799_auto_double_unitizer_{i}_applied.json'))for i in range(2)]
assert [d['before_completed_pivots']for d in applied]==[0,1]and all(d['all_column_rows_independent_ZZ_verified']==2 and d['actual_nonpivot_plus_one_rejected']for d in applied)
manual=exe
r1=run(manual,str(source),'6799_manual_first','work/6799_auto_double_auto_unitizer_0_weights.txt');assert not r1['all_targets_zero']and r1['unit_pivots']==1
r2=run(manual,'work/6799_manual_first_factorized.bin.gz','6799_manual_second','work/6799_auto_double_auto_unitizer_1_weights.txt');assert r2['all_targets_zero']and r2['unit_pivots']==1
assert gzip.decompress(Path('work/6799_auto_double_factorized.bin.gz').read_bytes())==gzip.decompress(Path('work/6799_manual_second_factorized.bin.gz').read_bytes())
report=dict(status='PASS_AUTOMATIC_ONE_AND_TWO_EXACT_STALL_COMPLETIONS_ALL_BYTES_MATCH_MANUAL_SINGLE_EVENT_REPLAYS',single_completion_all_bytes_match_old_control=True,double_independent_blocks_require_two_completions=True,all_applied_full_column_ZZ_checks_and_nonpivot_negatives=True,completion_event_positions=[0,1],automatic_output_all_bytes_identical_to_two_separate_external_witness_replays=True,scope='Exact localized-module implementation controls only; not AS4 classification.')
Path('work/6799_automatic_completion_controls.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'])
