from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
import json,subprocess,time
start=time.monotonic();paths=json.load(open('work/7364_24_prime_input_paths.json'));paths=paths[1:];results=[]
def run(path):
 base=json.load(open(path));P=base['prime'];prefix='work/7378_six_point_raw_d2_p'+str(P)
 with open(prefix+'.txt','w')as f:subprocess.run(['.venv/bin/python','work/7374_restrict_cached_kernel_at_new_points.py',path,prefix],stdout=f,stderr=subprocess.STDOUT,check=True,timeout=300)
 d=json.load(open(prefix+'.json'));return dict(prime=P,path=prefix+'.json',rank=d['modular_rank'],nullity=d['modular_nullity'])
with ThreadPoolExecutor(max_workers=3)as pool:
 for fut in as_completed([pool.submit(run,p)for p in paths]):
  r=fut.result();results.append(r);Path('work/7378_prime_restriction_progress.json').write_text(json.dumps(dict(completed=results,seconds=time.monotonic()-start),indent=2)+'\n');print('DONE_PRIME',r['prime'],r['rank'],r['nullity'],flush=True)
Path('work/7378_all_restricted_paths.json').write_text(json.dumps(['work/7376_degree2_raw_cached_restriction.json']+[r['path']for r in sorted(results,key=lambda x:x['prime'])],indent=2)+'\n')
