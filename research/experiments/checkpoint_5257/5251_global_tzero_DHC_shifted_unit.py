from pathlib import Path
import json,sys,time,os,subprocess,resource
from flint import fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code')
from first_I_resonant_Sunit_marked_root_necessity import sources_from_original
st=time.monotonic();prime=int(sys.argv[1]);original=fmpq_mpoly_ctx.get(('A','H','C','D','f','j','p','w','x','y'));source,P=sources_from_original('.',original)
ctx=fmpq_mpoly_ctx.get(('z','t','E','H','C','f','j','p','x','y'));z,t,E,H,C,f,j,p,x,y=ctx.gens();A=2*H*(y-2*H-C)-2*E;D=E-H*C;w=H*y*y-4*H**3-2*H*(H+y)*C-3-2*H*E
images=[A,H,C,D,f,j,p,w,x,y];II=[q.compose(*images)for q in source[:30]];PP=P.compose(*images);II+=[z*PP-1,t*E-1];assert not 3*II[3]-2*II[12]+II[13]*3/2 and not II[10]
base=Path('work/5251_global_tzero_DHC_unit_'+str(prime));base.with_suffix('.json').write_text(json.dumps({'variables':ctx.names(),'sources':[str(q)for q in II],'P':str(PP),'Gamma_equation_NOT_imposed':True},indent=2)+'\n')
script='ring rr='+str(prime)+',('+','.join(ctx.names())+'),dp;\nshort=0;\noption(redSB);\nideal II='+',\n'.join(str(q)for q in II)+';\nprint("GLOBAL_TZERO_DHC_UNIT_BEGIN");\nmatrix TT=lift(II,ideal(1));\npoly check=0;\nfor(int row=1;row<=ncols(II);row++){check=check+II[row]*TT[row,1];}\nif(check==1){print("PASS_GLOBAL_TZERO_DHC_UNIT");for(int row=1;row<=nrows(TT);row++){print("COEF "+string(row)+" "+string(TT[row,1]));}}else{print("UNIT_FAILED");}\nquit;\n';base.with_suffix('.sing').write_text(script)
env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu:/workspace/as4/work/msolve_runtime/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu/singular/MOD',SINGULARPATH='/workspace/as4/work/singular_runtime/root/usr/share/singular/LIB')
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 r=subprocess.run(['work/singular_runtime/root/usr/bin/Singular','-q',str(base.with_suffix('.sing'))],env=env,capture_output=True,text=True,timeout=45,preexec_fn=limit);base.with_suffix('.stdout').write_text(r.stdout);base.with_suffix('.stderr').write_text(r.stderr);print('GLOBAL_TZERO_DHC_UNIT_EXIT',prime,r.returncode,time.monotonic()-st,r.stdout[:450],r.stderr[-250:],flush=True)
except subprocess.TimeoutExpired as ex:
 base.with_suffix('.stdout').write_bytes(ex.stdout or b'');base.with_suffix('.stderr').write_bytes(ex.stderr or b'');print('GLOBAL_TZERO_DHC_UNIT_TIMEOUT45',prime,time.monotonic()-st,flush=True)
