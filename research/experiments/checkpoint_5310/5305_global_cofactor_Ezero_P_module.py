from pathlib import Path
import json,sys,time,os,subprocess,resource
from flint import fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code')
from first_I_resonant_Sunit_marked_root_necessity import sources_from_original
st=time.monotonic();old=fmpq_mpoly_ctx.get(('A','H','C','D','f','j','p','w','x','y'));src,PPP=sources_from_original('.',old)
ctx=fmpq_mpoly_ctx.get(('f','j','p','E','H','C','x','y'));f,j,p,E,H,C,x,y=ctx.gens();images=[2*H*(y-2*H-C)-2*E,H,C,E-H*C,f,j,p,H*y*y-4*H**3-2*H*(H+y)*C-3-2*H*E,x,y];Q=[q.compose(*images)for q in src[:15]];P=PPP.compose(*images)
base=fmpq_mpoly_ctx.get(('E','H','C','x','y'));ee,hh,cc,xx,yy=base.gens();zero=base.constant(0);mons=[(0,0,0),(2,0,0),(1,1,0),(1,0,1),(0,2,0),(0,1,1),(0,0,2)];lookup={m:i for i,m in enumerate(mons)}
def vector(poly):
 rows=[{}for _ in mons]
 for m,a in poly.to_dict().items():
  assert m[:3]in lookup;rows[lookup[m[:3]]][m[3:]]=a
 return [base.from_dict(r)for r in rows]
source=[vector(Q[k])for k in [1,3,7,8,9,11,12]]
for k in [0,2,4,5,6,14]:
 for odd in [f,j,p]:source.append(vector(Q[k]*odd))
# Cofactors of all twenty 3x3 minors of the original six odd equations.
dat=json.load(open('work/5298_global_odd_rank_Eunit_GF.json'));oo=fmpq_mpoly_ctx.get(tuple(dat['variables']));tt,oe,oh,oc,ox,oy=oo.gens();G=(ox*oy-1)*(oh**3-oy*oh**2+ox*oh-1)
for txt in dat['sources'][:-1]:
 pp=fmpq_mpoly(txt,oo);q=pp//G;assert pp==q*G
 bb=base.from_dict({m[1:]:a for m,a in q.to_dict().items()})
 for z in range(7):source.append([bb if k==z else zero for k in range(7)])
source.extend([[ee if k==z else zero for k in range(7)]for z in range(7)])
target=vector(P);prefix=Path('work/5305_global_odd_J_P_module');prefix.with_suffix('.json').write_text(json.dumps({'variables':base.names(),'basis_odd_monomials':mons,'source_vectors':[[str(p)for p in row]for row in source],'target_vector':[str(p)for p in target]},indent=2)+'\n')
script='ring r=0,('+','.join(base.names())+'),dp;\nshort=0;\nmodule II='+',\n'.join('['+','.join(str(p)for p in v)+']'for v in source)+';\nmodule goal=['+','.join(str(p)for p in target)+'];\nprint("MODULE_LIFT_BEGIN");\nmatrix TT=lift(II,goal);\nvector check=0;for(int j=1;j<=ncols(II);j++){check=check+II[j]*TT[j,1];}\nif(check==goal[1]){print("PASS_QQ_GLOBAL_ODD_COFACTOR_P_MODULE");for(int j=1;j<=nrows(TT);j++){if(TT[j,1]!=0){print("COEF "+string(j)+" "+string(TT[j,1]));}}}else{print("FAILED_TARGET_MODULE");print(check-goal[1]);}\nquit;\n';prefix.with_suffix('.sing').write_text(script)
env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu:/workspace/as4/work/msolve_runtime/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu/singular/MOD',SINGULARPATH='/workspace/as4/work/singular_runtime/root/usr/share/singular/LIB')
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 r=subprocess.run(['work/singular_runtime/root/usr/bin/Singular','-q',str(prefix.with_suffix('.sing'))],env=env,capture_output=True,text=True,timeout=45,preexec_fn=limit);prefix.with_suffix('.stdout').write_text(r.stdout);prefix.with_suffix('.stderr').write_text(r.stderr);print('COFACTOR_P_MODULE_EXIT',r.returncode,time.monotonic()-st,r.stdout[:250],flush=True)
except subprocess.TimeoutExpired as ex:
 prefix.with_suffix('.stdout').write_bytes(ex.stdout or b'');prefix.with_suffix('.stderr').write_bytes(ex.stderr or b'');print('COFACTOR_P_MODULE_TIMEOUT45',time.monotonic()-st,flush=True)
