from pathlib import Path
import json,sys,os,subprocess,time,resource
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();s=json.load(open('work/5378_alternate_kernel_even_reduction.json'));old=fmpq_mpoly_ctx.get(tuple(s['variables']));t,I,B,H,y=old.gens();z=old.constant(0);L=(B**4-2*B**3*y+B*B*y*y-4*B)*t*t+1
G=[]
for q in s['sources'][:15]:
 q=fmpq_mpoly(q,old)
 if not q:continue
 n=max(ex[1]for ex in q.monoms());out=z
 for ex,c in q.to_dict().items():ee=list(ex);ee[2]+=n-ee[1];ee[1]=0;out+=old.from_dict({tuple(ee):c})
 a,b=divmod(out,L);assert not b and all(ex[0]==ex[1]==0 for ex in a.monoms());G.append(a)
ctx=fmpq_mpoly_ctx.get(('z','B','H','y'));zz,BB,HH,yy=ctx.gens();zero=ctx.constant(0);GG=[a.compose(zero,zero,BB,HH,yy)for a in G];GG+=[zz*(BB**3-1)-1]
base=Path('work/5380_alternate_Q_coefficient_unit');base.with_suffix('.json').write_text(json.dumps({'variables':ctx.names(),'sources':list(map(str,GG))},indent=2)+'\n')
script='ring rr=0,('+','.join(ctx.names())+'),dp;\nshort=0;\noption(redSB);\nideal II='+',\n'.join(map(str,GG))+';\nmatrix TT=lift(II,ideal(1));\npoly answer=0;\nfor(int row=1;row<=ncols(II);row++){answer=answer+II[row]*TT[row,1];}\nif(answer==1){print("PASS_Q_COEFFICIENTS_UNIT");for(int row=1;row<=nrows(TT);row++){print("COEF "+string(row)+" "+string(TT[row,1]));}}else{print("NOT_UNIT");}\nquit;\n';base.with_suffix('.sing').write_text(script)
env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu:/workspace/as4/work/msolve_runtime/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu/singular/MOD',SINGULARPATH='/workspace/as4/work/singular_runtime/root/usr/share/singular/LIB')
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 r=subprocess.run(['work/singular_runtime/root/usr/bin/Singular','-q',str(base.with_suffix('.sing'))],env=env,capture_output=True,text=True,timeout=20,preexec_fn=limit);base.with_suffix('.stdout').write_text(r.stdout);base.with_suffix('.stderr').write_text(r.stderr);print('COEFFICIENT_UNIT_EXIT',r.returncode,time.monotonic()-st,r.stdout[:250],r.stderr[-200:],flush=True)
except subprocess.TimeoutExpired as ex:
 base.with_suffix('.stdout').write_bytes(ex.stdout or b'');base.with_suffix('.stderr').write_bytes(ex.stderr or b'');print('COEFFICIENT_UNIT_TIMEOUT20',time.monotonic()-st,flush=True)
