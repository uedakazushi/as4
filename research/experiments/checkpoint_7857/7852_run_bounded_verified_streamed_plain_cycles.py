from pathlib import Path
import json,datetime,time,subprocess,sys,shutil
limit=int(sys.argv[1])if len(sys.argv)>1 else 3;started=time.monotonic()
for _ in range(limit):
 state=json.load(open('research/STATE.json'))['last_checkpoint'];pushed=datetime.datetime.fromisoformat(state['last_successful_push_at_utc'].replace('Z','+00:00'));age=(datetime.datetime.now(datetime.timezone.utc)-pushed).total_seconds()
 if age>=16*60:print('STOP_PREPARE_CHECKPOINT_BEFORE_ANOTHER_LONG_STREAM_CYCLE',round(age,1),flush=True);break
 c=json.load(open('work/7800_verified_S21_original_L_batch_chain.json'))
 if c['all_targets_zero']:print('STOP_THREE_TARGETS_ZERO_ORIGINAL_AS_BINDING_REQUIRED',flush=True);break
 parent=c['active_prefix'];cert=c['active_literal_replay_certificate'];size=Path(parent+'_matrix.bin.gz').stat().st_size;free=shutil.disk_usage('/tmp').free
 if free<size*1.25+32*1024*1024:print('STOP_STORAGE_REVIEW_REQUIRED_BEFORE_OUTPUT',size,free,flush=True);break
 index=max(x['index']for x in c['cycles'])+1
 print('START_STREAMED_PLAIN_CYCLE',index,'push_age_seconds',round(age,1),flush=True)
 with open(f'work/7800_cycle{index:02d}_streamed_plain_run.txt','w')as f:
  q=subprocess.run([sys.executable,'work/7851_run_verified_streamed_plain_S21_cycle.py',str(index),parent,cert],stdout=f,stderr=subprocess.STDOUT)
 if q.returncode:print('STOP_CYCLE_NEEDS_REVIEW_PARENT_NOT_ASSUMED_CHANGED',index,q.returncode,flush=True);break
 d=json.load(open('work/7800_verified_S21_original_L_batch_chain.json'));r=d['cycles'][-1];assert r['index']==index
 print('FULLY_REPLAYED_AND_RESTORED_STREAMED_CYCLE',index,'Gauss_total',d['completed_unit_pivots_from_original_PL_root'],'sources',r['output_sources'],'rows',r['output_rows'],'targets_zero',r['all_targets_zero'],'seconds',round(r['seconds'],1),flush=True)
print('BOUNDED_STREAM_DRIVER_RETURNED',round(time.monotonic()-started,1),flush=True)
