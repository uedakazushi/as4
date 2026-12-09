from pathlib import Path
import json,time,sys,os,subprocess,resource
from flint import fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code')
from first_I_resonant_Sunit_marked_root_necessity import sources_from_original
st=time.monotonic();prime=int(sys.argv[1]);target=sys.argv[2];old=fmpq_mpoly_ctx.get(('A','H','C','D','f','j','p','w','x','y'));src,P=sources_from_original('.',old);ctx=fmpq_mpoly_ctx.get(('z','t','E','H','C','x','y'));z,t,E,H,C,x,y=ctx.gens();zero=ctx.constant(0);images=[2*H*(y-2*H-C)-2*E,H,C,E-H*C,zero,zero,zero,H*y*y-4*H**3-2*H*(H+y)*C-3-2*H*E,x,y];II=[q.compose(*images)for q in src[:30]];II=[q for q in II if q];PP=P.compose(*images);tt=H**3-y*H*H+x*H-1 if target=='Hcubic'else (8*x**3-x*x*y*y-70*x*y+8*y**3+343 if target=='Gamma'else E);II+=[z*PP-1,t*tt-1];base=Path('work/5304_global_allodd_zero_'+target+'_'+str(prime));base.with_suffix('.json').write_text(json.dumps({'variables':ctx.names(),'sources':[str(q)for q in II],'P':str(PP),'target':str(tt)},indent=2)+'\n')
script='ring r='+str(prime)+',('+','.join(ctx.names())+'),dp;\nshort=0;\nideal II='+',\n'.join(str(q)for q in II)+';\n'
if prime:script+='ideal B=std(II);\nprint("ALLODD_ZERO_BASIS_SIZE "+string(size(B)));\nprint("ALLODD_ZERO_DIM "+string(dim(B)));\nprint(B);\n'
else:script+='matrix TT=lift(II,ideal(1));\npoly ck=0;for(int j=1;j<=ncols(II);j++){ck=ck+II[j]*TT[j,1];}\nif(ck==1){print("PASS_QQ_ALLODD_ZERO_UNIT");for(int j=1;j<=nrows(TT);j++){if(TT[j,1]!=0){print("COEF "+string(j)+" "+string(TT[j,1]));}}}else{print("FAILED_ALLODD_ZERO_UNIT");}\n'
script+='quit;\n';base.with_suffix('.sing').write_text(script);env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu:/workspace/as4/work/msolve_runtime/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu/singular/MOD',SINGULARPATH='/workspace/as4/work/singular_runtime/root/usr/share/singular/LIB')
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 r=subprocess.run(['work/singular_runtime/root/usr/bin/Singular','-q',str(base.with_suffix('.sing'))],env=env,capture_output=True,text=True,timeout=35,preexec_fn=limit);base.with_suffix('.stdout').write_text(r.stdout);base.with_suffix('.stderr').write_text(r.stderr);print('ALLODD_ZERO_EXIT',target,prime,r.returncode,time.monotonic()-st,r.stdout[:180],flush=True)
except subprocess.TimeoutExpired as ex:
 base.with_suffix('.stdout').write_bytes(ex.stdout or b'');base.with_suffix('.stderr').write_bytes(ex.stderr or b'');print('ALLODD_ZERO_TIMEOUT35',target,prime,time.monotonic()-st,flush=True)
