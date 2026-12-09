from pathlib import Path
import json,sys,time,os,subprocess,resource
from flint import fmpq_mpoly_ctx
sys.path.insert(0,'code')
from first_I_tzero_Szero_Hunit_exclusion import fresh_Szero_sources
st=time.monotonic();prime=int(sys.argv[1]);old,Q,Phi,P=fresh_Szero_sources('.');ctx=fmpq_mpoly_ctx.get(('z','f','j','p','w','x','y'));z,f,j,p,w,x,y=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1);im=[-2*one,zero,zero,one,f,j,p,w,x,y];II=[q.compose(*im)for q in Q+Phi];II=[q for q in II if q];PP=P.compose(*im);II+=[z*PP-1];base=Path('work/5332_Szero_H0_C0_D1_'+str(prime));base.with_suffix('.json').write_text(json.dumps({'variables':ctx.names(),'sources':[str(q)for q in II],'P':str(PP)},indent=2)+'\n')
script='ring r='+str(prime)+',('+','.join(ctx.names())+'),dp;\nshort=0;\nideal II='+',\n'.join(str(q)for q in II)+';\n'
if prime:script+='ideal B=std(II);print("CZERO_BASIS_SIZE "+string(size(B)));print("CZERO_DIM "+string(dim(B)));print(B);\n'
else:script+='matrix TT=lift(II,ideal(1));poly ck=0;for(int a=1;a<=ncols(II);a++){ck=ck+II[a]*TT[a,1];}\nif(ck==1){print("PASS_QQ_SZERO_H0_C0_D1_PUNIT_EMPTY");for(int a=1;a<=nrows(TT);a++){if(TT[a,1]!=0){print("COEF "+string(a)+" "+string(TT[a,1]));}}}else{print("CZERO_UNIT_FAILED");}\n'
script+='quit;\n';base.with_suffix('.sing').write_text(script);env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu:/workspace/as4/work/msolve_runtime/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu/singular/MOD',SINGULARPATH='/workspace/as4/work/singular_runtime/root/usr/share/singular/LIB')
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 r=subprocess.run(['work/singular_runtime/root/usr/bin/Singular','-q',str(base.with_suffix('.sing'))],env=env,capture_output=True,text=True,timeout=35,preexec_fn=limit);base.with_suffix('.stdout').write_text(r.stdout);base.with_suffix('.stderr').write_text(r.stderr);print('SZERO_C0_UNIT_EXIT',prime,r.returncode,time.monotonic()-st,r.stdout[:200],flush=True)
except subprocess.TimeoutExpired as ex:
 base.with_suffix('.stdout').write_bytes(ex.stdout or b'');base.with_suffix('.stderr').write_bytes(ex.stderr or b'');print('SZERO_C0_UNIT_TIMEOUT35',prime,time.monotonic()-st,flush=True)
