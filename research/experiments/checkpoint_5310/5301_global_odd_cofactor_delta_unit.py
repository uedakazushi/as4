from pathlib import Path
import json,time,os,subprocess,resource,sys
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();prime=int(sys.argv[1]);data=json.load(open('work/5298_global_odd_rank_Eunit_GF.json'));old=fmpq_mpoly_ctx.get(tuple(data['variables']));t,E,H,C,x,y=old.gens();G=(x*y-1)*(H**3-y*H*H+x*H-1);mins=[fmpq_mpoly(q,old)for q in data['sources'][:-1]];co=[p//G for p in mins];assert all(p==q*G for p,q in zip(mins,co));delta=x*x*y*y-4*x**3-4*y**3+18*x*y-27;II=co+[t*delta-1];base=Path('work/5301_odd_cofactor_Delta_unit_'+str(prime));base.with_suffix('.json').write_text(json.dumps({'variables':old.names(),'sources':[str(p)for p in II],'common_factor':str(G)},indent=2)+'\n')
script='ring r='+str(prime)+',('+','.join(old.names())+'),dp;\nshort=0;\nideal II='+',\n'.join(str(p)for p in II)+';\n'
if prime:script+='ideal B=std(II);\nprint("COFACTOR_BASIS_SIZE "+string(size(B)));\nprint("COFACTOR_DIM "+string(dim(B)));\nprint(B);\n'
else:script+='matrix TT=lift(II,ideal(1));\npoly ck=0;for(int j=1;j<=ncols(II);j++){ck=ck+II[j]*TT[j,1];}\nif(ck==1){print("PASS_QQ_ODD_COFACTOR_DELTA_UNIT");for(int j=1;j<=nrows(TT);j++){print("COEF "+string(j)+" "+string(TT[j,1]));}}else{print("FAILED_QQ_COFACTOR");}\n'
script+='quit;\n';base.with_suffix('.sing').write_text(script);env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu:/workspace/as4/work/msolve_runtime/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu/singular/MOD',SINGULARPATH='/workspace/as4/work/singular_runtime/root/usr/share/singular/LIB')
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 r=subprocess.run(['work/singular_runtime/root/usr/bin/Singular','-q',str(base.with_suffix('.sing'))],env=env,capture_output=True,text=True,timeout=35,preexec_fn=limit);base.with_suffix('.stdout').write_text(r.stdout);base.with_suffix('.stderr').write_text(r.stderr);print('ODD_COFACTOR_DELTA_EXIT',prime,r.returncode,time.monotonic()-st,r.stdout[:250],flush=True)
except subprocess.TimeoutExpired as ex:
 base.with_suffix('.stdout').write_bytes(ex.stdout or b'');base.with_suffix('.stderr').write_bytes(ex.stderr or b'');print('ODD_COFACTOR_DELTA_TIMEOUT35',prime,time.monotonic()-st,flush=True)
