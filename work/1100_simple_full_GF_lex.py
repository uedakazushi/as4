import os,subprocess,resource
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
folder=Path('work/1100_simple_full_GF_lex');folder.mkdir(exist_ok=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
def run(j):
 G=Path('work/1096_simple_full_GF_components/component'+str(j)+'_basis.txt').read_text().strip();target=folder/('component'+str(j)+'_basis.txt');target.unlink(missing_ok=True);names=[str('v'+str(k))for k in range(15)if k not in(0,2,8)]+['h','v8'];script='ring r=1009,('+','.join(names)+'),lp;option(redSB);option(redTail);ideal G=interred(std(ideal('+G+')));print("SIZE");ncols(G);write("'+str(target.resolve())+'",string(G));print("LEX_DONE");quit;';path=folder/('component'+str(j)+'.sing');path.write_text(script)
 def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','--cpus=1','-q',str(path)],env=env,capture_output=True,text=True,timeout=45,preexec_fn=limit);print(j,r.stdout,r.stderr,flush=True);assert r.returncode==0 and'LEX_DONE'in r.stdout and not r.stderr.strip()and not any(x.lstrip().startswith('?')for x in r.stdout.splitlines())
with ThreadPoolExecutor(max_workers=2)as pool:
 for f in as_completed([pool.submit(run,j)for j in(1,2,3)]):f.result()
