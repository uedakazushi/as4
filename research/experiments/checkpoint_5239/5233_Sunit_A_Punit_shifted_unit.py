from pathlib import Path
import sys,json,os,time,subprocess,resource
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();prime=int(sys.argv[1]);data=json.load(open('work/5193_Sunit_original_setup.json'));old=fmpq_mpoly_ctx.get(tuple(data['variables']));ctx=fmpq_mpoly_ctx.get(('z','t','E','H','C','f','j','p','x','y'));z,t,E,H,C,f,j,p,x,y=ctx.gens();A=E+2*H*(y-2*H-C);images=[A,H,C,-H*C,f,j,p,A*H+A*y/2-H*C*y-3,x,y];II=[fmpq_mpoly(q,old).compose(*images)for q in data['sources']];P=fmpq_mpoly(data['P'],old).compose(*images);II+=[z*P-1,t*E-1];base=Path('work/5233_Sunit_A_shifted_unit_'+str(prime))
base.with_suffix('.json').write_text(json.dumps({'variables':['z','t','E','H','C','f','j','p','x','y'],'sources':[str(q)for q in II],'P':str(P)},indent=2)+'\n')
script='ring rr='+str(prime)+',('+','.join(ctx.names())+'),dp;\nshort=0;\noption(redSB);\nideal II='+',\n'.join(str(q)for q in II)+';\nprint("SHIFTED_PUNIT_UNIT_LIFT_BEGIN");\nmatrix TT=lift(II,ideal(1));\npoly check=0;\nfor(int row=1;row<=ncols(II);row++){check=check+II[row]*TT[row,1];}\nif(check==1){print("PASS_SUNIT_A_SHIFTED_PUNIT_UNIT");for(int row=1;row<=nrows(TT);row++){print("COEF "+string(row)+" "+string(TT[row,1]));}}else{print("UNIT_FAILED");}\nquit;\n';base.with_suffix('.sing').write_text(script)
env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu:/workspace/as4/work/msolve_runtime/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu/singular/MOD',SINGULARPATH='/workspace/as4/work/singular_runtime/root/usr/share/singular/LIB')
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 r=subprocess.run(['work/singular_runtime/root/usr/bin/Singular','-q',str(base.with_suffix('.sing'))],env=env,capture_output=True,text=True,timeout=45,preexec_fn=limit);base.with_suffix('.stdout').write_text(r.stdout);base.with_suffix('.stderr').write_text(r.stderr);print('SHIFTED_PUNIT_UNIT_LIFT_EXIT',prime,r.returncode,time.monotonic()-st,r.stdout[:450],r.stderr[-250:],flush=True)
except subprocess.TimeoutExpired as ex:
 base.with_suffix('.stdout').write_bytes(ex.stdout or b'');base.with_suffix('.stderr').write_bytes(ex.stderr or b'');print('SHIFTED_PUNIT_UNIT_LIFT_TIMEOUT45',prime,time.monotonic()-st,flush=True)
