from pathlib import Path
import json,os,subprocess,resource,time,sys
from flint import fmpq_mpoly_ctx,fmpq_mpoly
mode=sys.argv[1];st=time.monotonic();d=json.load(open('work/5251_global_tzero_DHC_unit_0.json'));old=fmpq_mpoly_ctx.get(tuple(d['variables']))
if mode=='zero':
 ctx=fmpq_mpoly_ctx.get(('z','t','E','H','C','j','p','x','y'));z,t,E,H,C,j,p,x,y=ctx.gens();images=[z,t,E,H,C,ctx.constant(0),j,p,x,y]
else:
 ctx=fmpq_mpoly_ctx.get(tuple(d['variables'])+('v',));images=list(ctx.gens()[:10]);v=ctx.gen(10)
I=[fmpq_mpoly(q,old).compose(*images)for q in d['sources']]
if mode!='zero':I.append(v*ctx.gen(5)-1)
base=Path('work/5255_global_DHC_f'+mode+'_QQ');base.with_suffix('.json').write_text(json.dumps({'variables':ctx.names(),'sources':[str(q)for q in I]},indent=2)+'\n')
script='ring rr=0,('+','.join(ctx.names())+'),dp;\nshort=0;\noption(redSB);\nideal II='+',\n'.join(str(q)for q in I)+';\nprint("FCHART_UNIT_BEGIN");\nmatrix TT=lift(II,ideal(1));\npoly check=0;\nfor(int row=1;row<=ncols(II);row++){check=check+II[row]*TT[row,1];}\nif(check==1){print("PASS_GLOBAL_DHC_FCHART_UNIT");for(int row=1;row<=nrows(TT);row++){print("COEF "+string(row)+" "+string(TT[row,1]));}}else{print("UNIT_FAILED");}\nquit;\n';base.with_suffix('.sing').write_text(script)
env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu:/workspace/as4/work/msolve_runtime/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu/singular/MOD',SINGULARPATH='/workspace/as4/work/singular_runtime/root/usr/share/singular/LIB')
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 r=subprocess.run(['work/singular_runtime/root/usr/bin/Singular','-q',str(base.with_suffix('.sing'))],env=env,capture_output=True,text=True,timeout=45,preexec_fn=limit);base.with_suffix('.stdout').write_text(r.stdout);base.with_suffix('.stderr').write_text(r.stderr);print('GLOBAL_DHC_FCHART_UNIT_EXIT',mode,r.returncode,time.monotonic()-st,r.stdout[:600],r.stderr[-200:],flush=True)
except subprocess.TimeoutExpired as ex:
 base.with_suffix('.stdout').write_bytes(ex.stdout or b'');base.with_suffix('.stderr').write_bytes(ex.stderr or b'');print('GLOBAL_DHC_FCHART_UNIT_TIMEOUT45',mode,time.monotonic()-st,flush=True)
