import os,subprocess,resource
from pathlib import Path
folder=Path('work/1103_lambda2_GF_components');folder.mkdir(exist_ok=True)
for p in folder.glob('*_basis.txt'):p.unlink()
G=Path('work/1094_simple_lambda2_refinement/simple3_lambda2_v0one_v2one_basis.txt').read_text().strip();ring=Path('work/1094_simple_lambda2_refinement/simple3_lambda2_v0one_v2one.sing').read_text().split('ideal J=')[0];script='LIB "primdec.lib";'+ring+'ideal G=std(ideal('+G+'));list L=minAssGTZ(G);print("COMPONENTS");size(L);ideal H;for(int j=1;j<=size(L);j++){H=std(L[j]);print("COMPONENT");j;dim(H);ncols(H);write("'+str(folder.resolve())+'/component"+string(j)+"_basis.txt",string(H));}print("COMPONENTS_DONE");quit;';path=folder/'components.sing';path.write_text(script);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','--cpus=1','-q',str(path)],env=env,capture_output=True,text=True,timeout=55,preexec_fn=limit);print(r.stdout);print('RC',r.returncode,'STDERR',r.stderr);assert r.returncode==0 and'COMPONENTS_DONE'in r.stdout and not r.stderr.strip()and not any(x.lstrip().startswith('?')for x in r.stdout.splitlines())
