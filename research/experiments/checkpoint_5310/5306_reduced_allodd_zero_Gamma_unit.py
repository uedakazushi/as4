from pathlib import Path
import json,time,sys,os,subprocess,resource
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();prime=int(sys.argv[1]);dat=json.load(open('work/5300_Hroot_jp_Q_remainders.json'));old=fmpq_mpoly_ctx.get(tuple(dat['variables']));ctx=fmpq_mpoly_ctx.get(('C','z','t','H','I','y'));C,z,t,H,I,y=ctx.gens();zero=ctx.constant(0);images=[C,zero,zero,H,I,y];unit=H*I-1
def red(q):return divmod(q,unit)[1]
Q=red(fmpq_mpoly(dat['Q'][1],old).compose(*images)*I)/(-8);assert Q.monoms()[0]==(2,0,0,0,0,0)and Q.leading_coefficient()==1
ph=[red(divmod(fmpq_mpoly(q,old).compose(*images),Q)[1])for q in dat['Phi']];P=red(divmod(fmpq_mpoly(dat['P'],old).compose(*images),Q)[1]);x=I+y*H-H*H;GH=red(H**3*(8*x**3-x*x*y*y-70*x*y+8*y**3+343));II=[Q]+[q for q in ph if q]+[unit,z*P-1,t*GH-1];base=Path('work/5306_reduced_allodd_Gamma_'+str(prime));base.with_suffix('.json').write_text(json.dumps({'variables':ctx.names(),'sources':[str(q)for q in II],'P_remainder':str(P),'Gamma_H':str(GH),'Phi_remainders':[str(q)for q in ph],'monic_Q':str(Q)},indent=2)+'\n')
script='ring r='+str(prime)+',('+','.join(ctx.names())+'),dp;\nshort=0;\nideal II='+',\n'.join(str(q)for q in II)+';\n'
if prime:script+='ideal B=std(II);\nprint("REDUCED_GAMMA_BASIS_SIZE "+string(size(B)));\nprint(B);\n'
else:script+='matrix TT=lift(II,ideal(1));poly ck=0;for(int j=1;j<=ncols(II);j++){ck=ck+II[j]*TT[j,1];}\nif(ck==1){print("PASS_QQ_REDUCED_ALLODD_GAMMA_UNIT");for(int j=1;j<=nrows(TT);j++){if(TT[j,1]!=0){print("COEF "+string(j)+" "+string(TT[j,1]));}}}else{print("FAILED_REDUCED_GAMMA_UNIT");}\n'
script+='quit;\n';base.with_suffix('.sing').write_text(script);env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu:/workspace/as4/work/msolve_runtime/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu/singular/MOD',SINGULARPATH='/workspace/as4/work/singular_runtime/root/usr/share/singular/LIB')
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 r=subprocess.run(['work/singular_runtime/root/usr/bin/Singular','-q',str(base.with_suffix('.sing'))],env=env,capture_output=True,text=True,timeout=35,preexec_fn=limit);base.with_suffix('.stdout').write_text(r.stdout);base.with_suffix('.stderr').write_text(r.stderr);print('REDUCED_ALLODD_GAMMA_EXIT',prime,r.returncode,time.monotonic()-st,r.stdout[:180],flush=True)
except subprocess.TimeoutExpired as ex:
 base.with_suffix('.stdout').write_bytes(ex.stdout or b'');base.with_suffix('.stderr').write_bytes(ex.stderr or b'');print('REDUCED_ALLODD_GAMMA_TIMEOUT35',prime,time.monotonic()-st,flush=True)
