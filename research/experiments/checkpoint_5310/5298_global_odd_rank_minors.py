from pathlib import Path
import json,time,sys,os,subprocess,resource
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from itertools import combinations
st=time.monotonic();data=json.load(open('work/5296_global_Q_even_relations.json'));ctx=fmpq_mpoly_ctx.get(('E','H','C','x','y'));E,H,C,x,y=ctx.gens();O=[[fmpq_mpoly(q.replace('**','^'),ctx)for q in row]for row in data['odd_matrix']];mins=[]
for ix in combinations(range(6),3):
 a,b,c=[O[i]for i in ix];d=a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]);assert d;mins.append(d)
g=mins[0]
for d in mins[1:]:g=g.gcd(d)
print('ALL20_ODD_MINORS_GCD',str(g),'termcounts',[len(p)for p in mins],time.monotonic()-st,flush=True)
ctx2=fmpq_mpoly_ctx.get(('t','E','H','C','x','y'));t,*other=ctx2.gens();II=[p.compose(*other)for p in mins]+[t*other[0]-1];base=Path('work/5298_global_odd_rank_Eunit_GF');base.with_suffix('.json').write_text(json.dumps({'variables':ctx2.names(),'sources':[str(p)for p in II],'odd_minors_gcd':str(g)},indent=2)+'\n')
script='ring r=65537,('+','.join(ctx2.names())+'),dp;\nshort=0;\nideal I='+',\n'.join(str(p)for p in II)+';\nideal B=std(I);\nprint("ODD_RANK_BASIS_SIZE "+string(size(B)));\nprint("ODD_RANK_DIM "+string(dim(B)));\nprint(B);\nquit;\n';base.with_suffix('.sing').write_text(script)
env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu:/workspace/as4/work/msolve_runtime/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu/singular/MOD',SINGULARPATH='/workspace/as4/work/singular_runtime/root/usr/share/singular/LIB')
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 r=subprocess.run(['work/singular_runtime/root/usr/bin/Singular','-q',str(base.with_suffix('.sing'))],env=env,capture_output=True,text=True,timeout=35,preexec_fn=limit);base.with_suffix('.stdout').write_text(r.stdout);base.with_suffix('.stderr').write_text(r.stderr);print('ODD_RANK_EUNIT_GF_EXIT',r.returncode,time.monotonic()-st,r.stdout[:400],flush=True)
except subprocess.TimeoutExpired as ex:
 base.with_suffix('.stdout').write_bytes(ex.stdout or b'');base.with_suffix('.stderr').write_bytes(ex.stderr or b'');print('ODD_RANK_EUNIT_GF_TIMEOUT35',time.monotonic()-st,flush=True)
