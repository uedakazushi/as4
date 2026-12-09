import os,subprocess,resource,time,json,random
from pathlib import Path
from itertools import combinations
from concurrent.futures import ThreadPoolExecutor
text=Path('work/596_full_pfaffians.sing').read_text();start=text.split('ideal J=',1)[0];parts=text.split('ideal J=',1)[1].split(';',1)[0].split(',');assert len(parts)==497
ix=list(combinations(range(12),8));ks=[sum(j<6 for j in w)for w in ix];rng=random.Random(613);mandatory=[j for j,k in enumerate(ks)if k==6];cases={'opposite30':[j for j,k in enumerate(ks)if k in[2,6]],'five135':[j for j,k in enumerate(ks)if k in[5,6]],'four240':[j for j,k in enumerate(ks)if k in[4,6]],'random75':sorted(set(mandatory)|set(rng.sample([j for j,k in enumerate(ks)if k!=6],60)))}
env=os.environ.copy();env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu'
def run(item):
 name,which=item;path=Path('work/613_'+name+'.sing');path.write_text(start+'ideal J='+','.join([parts[j]for j in which]+parts[-2:])+';\nideal G=slimgb(J);\nprint("SIZE");size(G);print("DIM");dim(G);\nwrite("work/613_'+name+'_basis.txt",string(G));\nprint("COMPLETED");quit;\n')
 def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 tm=time.monotonic()
 with Path('work/613_'+name+'.log').open('w')as f:
  try:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],stdout=f,stderr=subprocess.STDOUT,env=env,preexec_fn=limit,timeout=30);rc=r.returncode
  except subprocess.TimeoutExpired:rc=124
 out=Path('work/613_'+name+'.log').read_text();rec={'case':name,'count':len(which),'indices':which,'seconds':round(time.monotonic()-tm,3),'exit_code':rc,'completed':'COMPLETED'in out};print({k:v for k,v in rec.items()if k!='indices'},flush=True);return rec
with ThreadPoolExecutor(max_workers=2)as ex:reports=list(ex.map(run,cases.items()))
Path('work/613_subset_report.json').write_text(json.dumps(reports,indent=2)+'\n')
