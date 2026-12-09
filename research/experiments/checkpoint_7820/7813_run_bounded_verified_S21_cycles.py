from pathlib import Path
import datetime,json,subprocess,sys,time,shutil
limit=int(sys.argv[1]) if len(sys.argv)>1 else 6
chainpath=Path('work/7800_verified_S21_original_L_batch_chain.json')
started=time.monotonic()
for _ in range(limit):
 if Path('work/7813_pause_after_current').exists():print('STOP_REVIEW_AFTER_COMPLETED_CYCLE',flush=True);break
 s=json.load(open('research/STATE.json'))['last_checkpoint']
 pushed=datetime.datetime.fromisoformat(s['last_successful_push_at_utc'].replace('Z','+00:00'))
 age=(datetime.datetime.now(datetime.timezone.utc)-pushed).total_seconds()
 if age>=20*60:print('STOP_CHECKPOINT_DUE',age,flush=True);break
 c=json.loads(chainpath.read_text())
 if c['all_targets_zero']:print('STOP_TARGETS_ZERO_NEEDS_ORIGINAL_AS_BINDING',flush=True);break
 n=max(x['index'] for x in c['cycles'])+1
 parent=c['active_prefix'];cert=c['active_literal_replay_certificate']
 size=Path(parent+'_matrix.bin.gz').stat().st_size;free=shutil.disk_usage('/tmp').free
 if free < size*1.6+20*1024*1024:print('STOP_STORAGE_REVIEW_BEFORE_LARGER_OUTPUT',size,free,flush=True);break
 print('START_VERIFIED_CYCLE',n,'push_age_seconds',round(age,1),flush=True)
 with open(f'work/7800_cycle{n:02d}_candidate_run.txt','w') as f:
  subprocess.run([sys.executable,'work/7809_run_verified_candidate_S21_original_L_cycle.py',str(n),parent,cert,'20','45'],stdout=f,stderr=subprocess.STDOUT,check=True)
 d=json.loads(chainpath.read_text());r=d['cycles'][-1]
 print('VERIFIED_CYCLE',n,'pivots_total',d['completed_unit_pivots_from_original_PL_root'],'sources',r['output_sources'],'rows',r['output_rows'],'targets_zero',r['all_targets_zero'],'seconds',round(r['seconds'],1),flush=True)
 if r['completed_steps']==0:print('STOP_NO_COMPLETED_STEP_REVIEW_REQUIRED',flush=True);break
print('BOUNDED_DRIVER_RETURNED',round(time.monotonic()-started,1),flush=True)
