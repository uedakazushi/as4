from pathlib import Path
import hashlib,json,subprocess,datetime
bound=json.load(open('work/6751_prefix_state_bindings.json'))['states'];removed=[]
for r in bound[1:]:
 p=Path(r['prefix']+'_factorized.bin');assert p.exists()and not subprocess.check_output(['git','ls-files',str(p)])
 assert subprocess.run(['git','check-ignore','-q',str(p)]).returncode==0
 for root in ['research_inputs','code']:
  q=subprocess.run(['rg','-l','-F',p.name,root],capture_output=True,text=True);assert q.returncode==1,(p,q.stdout)
 assert hashlib.file_digest(p.open('rb'),'sha256').hexdigest()==r['binary_sha256']
 removed.append(dict(r,reason='Superseded completed exploratory prefix, regenerable from retained 6721 input using archived engines and prescribed pivot sequences. All reports, logs, source, target scales, exact byte comparison records retained. No frozen math witness or input reference.'));p.unlink()
Path('work/6752_removed_superseded_factorized_states.json').write_text(json.dumps(dict(status='CHECKED_SUPERSEDED_EXPLORATORY_CACHE_CLEANUP',time_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),retained_current='work/6750_parallel_global_L_continuation_factorized.bin',removed=removed),indent=2)+'\n');print('removed',len(removed),'bytes',sum(r['bytes']for r in removed))
