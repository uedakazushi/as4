from pathlib import Path
import json,struct,gzip,subprocess,hashlib
records=[]
for name in ['positive','changed_target']:
 old='work/6952_'+name+'_completion';events='work/6975_'+name+'_events.txt';Path(events).write_text('1\n0 '+old+'_auto_unitizer_0_weights.txt\n');prefix='work/6975_'+name+'_literal_replay'
 with open(prefix+'.txt','w')as f:r=subprocess.run(['work/6972_row_projected_literal_completion_prefix','work/6952_'+name+'.bin',prefix,'5',old+'_pivots.txt','compact-only','-','-', '-',events],stdout=f,stderr=subprocess.STDOUT)
 assert r.returncode==0,(name,Path(prefix+'.txt').read_text());a=gzip.decompress(Path(old+'_factorized.bin.gz').read_bytes());b=gzip.decompress(Path(prefix+'_factorized.bin.gz').read_bytes());assert a==b
 q=json.load(open(prefix+'_report.json'));assert q['completion_events']==1 and q['unit_pivots']==1 and q['all_targets_zero']==(name=='positive');records.append(dict(case=name,all_raw_bytes_match_previous_verified_control=True,all_targets_zero=q['all_targets_zero']))
# A deliberately wrong prescribed source must be rejected AFTER the fixed completion is applied.
Path('work/6975_wrong_prescribed.txt').write_text('0 1\n1 16\n')
with open('work/6975_wrong_prescribed.txt.log','w')as f:r=subprocess.run(['work/6972_row_projected_literal_completion_prefix','work/6952_positive.bin','work/6975_wrong_prescribed_result','5','work/6975_wrong_prescribed.txt','compact-only','-','-','-','work/6975_positive_events.txt'],stdout=f,stderr=subprocess.STDOUT)
assert r.returncode!=0
rowfile=Path('work/6975_duplicate_rows_projection.txt');rowfile.write_text('1\n2\n256\n16\n1\n1\n'+' '.join(['0']*13)+'\n');source=Path('work/6942_codec_old1_factorized.bin.gz');prefix='work/6975_row_projection_zero_step'
with open(prefix+'.txt','w')as f:r=subprocess.run(['work/6972_row_projected_literal_completion_prefix',str(source),prefix,'0','-','compact-only','-','-',str(rowfile),'-'],stdout=f,stderr=subprocess.STDOUT)
assert r.returncode==0,Path(prefix+'.txt').read_text();op=json.load(open(prefix+'_row_projection_0_applied.json'));assert op['all_augmented_columns_independent_ZZ_checked']==3 and op['actual_target_coordinate_plus_one_rejected']and op['changed_target_coordinate_was_nonzero'];q=json.load(open(prefix+'_report.json'));assert q['unit_pivots']==0 and q['completion_events']==0 and q['residual_rows']==1
raw=gzip.decompress(source.read_bytes());at=16;filtered=bytearray(raw[:16]);bad=bytearray(raw);changed=False
for j in range(3):
 key,n=struct.unpack_from('<II',raw,at);at+=8;kept=[]
 for _ in range(n):
  start=at;word,nq=struct.unpack_from('<QI',raw,at);at+=12;qstart=at;at+=nq+104;nn=struct.unpack_from('<I',raw,at)[0];at+=4
  for h in range(nn):ex,nc=struct.unpack_from('<II',raw,at);at+=8+nc
  if word!=256:kept.append(raw[start:at])
  elif key==6000:assert raw[qstart:qstart+nq]==b'1';bad[qstart]=ord('2');changed=True
 filtered+=struct.pack('<II',key,len(kept))+b''.join(kept)
assert at==len(raw)and bytes(filtered)==gzip.decompress(Path(prefix+'_factorized.bin.gz').read_bytes())and changed
Path('work/6975_changed_target_duplicate_rows.bin').write_bytes(bad)
with open('work/6975_changed_target_row_projection.txt','w')as f:r=subprocess.run(['work/6972_row_projected_literal_completion_prefix','work/6975_changed_target_duplicate_rows.bin','work/6975_changed_target_row_projection','0','-','compact-only','-','-',str(rowfile),'-'],stdout=f,stderr=subprocess.STDOUT)
assert r.returncode!=0
out=dict(status='PASS_LITERAL_COMPLETION_EVENT_REPLAY_ALL_RAW_BYTES_POSITIVE_AND_CHANGED_TARGET_CONTROLS_WRONG_PIVOT_REJECTED_AND_INITIAL_ROW_PROJECTION_ALL_BYTES_CHANGED_TARGET_REJECTED',event_replay_cases=records,initial_row_projection_all_retained_entry_bytes_match_independent_filter=True,initial_row_projection_all_augmented_ZZ_and_actual_negative=True,actual_changed_target_blocks_row_projection=True,wrong_prescribed_completed_source_rejected=True,scope='Small exact reconstruction controls. Real old-prefix regeneration and real combined row-projecting prefix not yet run.')
Path('work/6975_literal_event_and_row_projection_controls.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'])
