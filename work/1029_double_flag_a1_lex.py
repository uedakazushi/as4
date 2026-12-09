import os,subprocess,resource,time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
folder=Path('work/1029_double_flag_a1_lex');folder.mkdir(exist_ok=True);jobs=[]
for name in('v7zero_nzero','v7zero_none','Fzero_v7one','Fzero_v7v11zero'):
 pp=Path('work/1027_double_flag_a1_torus')/('double3_flag_a_eps1_'+name+'_basis.txt');polys=pp.read_text().strip();variables=['v2','v4','v5','v10','v11','h'];script='ring r=0,('+','.join(variables)+'),lp;ideal J='+polys+';ideal G=std(J);print("DIM");dim(G);write("'+str((folder/(name+'_basis.txt')).resolve())+'",string(G));print("LEX_COMPLETED");quit;\n';p=folder/(name+'.sing');p.write_text(script);jobs.append((name,p))
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
def run(job):
 name,p=job;t=time.monotonic()
 try:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(p)],env=env,preexec_fn=limit,capture_output=True,text=True,timeout=55);out=r.stdout+'\n'+r.stderr
 except subprocess.TimeoutExpired:out='TIMEOUT'
 (folder/(name+'.stdout')).write_text(out);return name,round(time.monotonic()-t,2),out[:300]
with ThreadPoolExecutor(max_workers=2)as pool:
 for f in as_completed([pool.submit(run,j)for j in jobs]):print(f.result(),flush=True)
