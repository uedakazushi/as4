import os,subprocess,resource
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
folder=Path('work/1110_lambda2_low_QQ_components');folder.mkdir(exist_ok=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
def run(name):
 for p in folder.glob(name+'*_basis.txt'):p.unlink()
 source=Path('work/1105_lambda2_low_torus_scan/simple3_lambda2_low_v5one_'+name+'.sing').read_text();ring=source.split('ideal J=')[0];G=Path('work/1105_lambda2_low_torus_scan/simple3_lambda2_low_v5one_'+name+'_basis.txt').read_text().strip();script='LIB "primdec.lib";'+ring+'option(redSB);option(redTail);ideal G=std(ideal('+G+'));list L=minAssGTZ(G);print("COMPONENTS");size(L);ideal H;for(int j=1;j<=size(L);j++){H=interred(std(L[j]));print("COMPONENT");j;dim(H);ncols(H);write("'+str(folder.resolve())+'/'+name+'_component"+string(j)+"_basis.txt",string(H));}print("QQ_COMPONENTS_DONE");quit;';path=folder/(name+'.sing');path.write_text(script)
 def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','--cpus=1','-q',str(path)],env=env,capture_output=True,text=True,timeout=45,preexec_fn=limit);print(name,r.stdout,r.stderr,flush=True);assert r.returncode==0 and'QQ_COMPONENTS_DONE'in r.stdout and not r.stderr.strip()and not any(x.lstrip().startswith('?')for x in r.stdout.splitlines())
with ThreadPoolExecutor(max_workers=2)as pool:
 for f in as_completed([pool.submit(run,j)for j in('off1','off6','single')]):f.result()
