import sys,json,time,os,subprocess,resource
from pathlib import Path
from flint import fmpq_mpoly_ctx,fmpq_mpoly
mode=sys.argv[1];data=json.loads(Path('work/1443_lambda3_onezero_finite_generic_Pfactor_colon_report.json').read_text());names=data['variables']+['yy','zz','ww'];ctx=fmpq_mpoly_ctx.get(names,ordering='lex');V=dict(zip(names,ctx.gens()));Q=[fmpq_mpoly(q,ctx)for q in data['constraints']];Pfac=[fmpq_mpoly(q,ctx)for q,e in data['P_factors']];assert len(Pfac)==2 and all(e==1 for q,e in data['P_factors']);base=fmpq_mpoly(data['base'],ctx);Q.extend([V['yy']*base-1,V['zz']*Pfac[0]-1,V['ww']*Pfac[1]-1]);order=['ww','zz','yy','v8','v9','v10','v13','r','ell'];name='work/1451_lambda3_onezero_factored_integer_'+mode;
from flint import fmpz
QQ=[]
for qq in Q:
 den=fmpz(1)
 for co in qq.coeffs():den=den.lcm(co.denominator)
 qq=qq*den;assert all(co.denominator==1 for co in qq.coeffs());QQ.append(qq)
Q=QQ;env=dict(os.environ);start=time.monotonic()
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
if mode=='QQ':
 script='ring T=0,('+','.join(order)+'),dp;ideal J='+','.join(map(str,Q))+';ideal G=slimgb(J);print("FACTORED_ONEZERO_GB");ncols(G);G;quit;';Path(name+'.sing').write_text(script);env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';cmd=['/workspace/as4-cas/root/usr/bin/Singular','-q',name+'.sing']
else:
 Path(name+'.in').write_text(','.join(order)+'\n1009\n'+',\n'.join(map(str,Q))+'\n');env['LD_LIBRARY_PATH']='/workspace/as4-msolve/root/usr/lib/x86_64-linux-gnu:/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';Path(name+'.out').unlink(missing_ok=True);cmd=['/workspace/as4-msolve/root/usr/bin/msolve','-f',name+'.in','-o',name+'.out','-t','1','-v','2','-g','2','-l','2','-c','0']
try:
 rr=subprocess.run(cmd,capture_output=True,text=True,env=env,timeout=90,preexec_fn=limit);Path(name+'.stdout').write_text(rr.stdout);Path(name+'.stderr').write_text(rr.stderr);print('FACTORED_ONEZERO_DONE',mode,rr.returncode,'SECONDS',time.monotonic()-start,'TAIL',rr.stdout[-1200:],flush=True)
except subprocess.TimeoutExpired as ex:
 Path(name+'.stdout').write_bytes(ex.stdout or b'');Path(name+'.stderr').write_bytes(ex.stderr or b'');print('FACTORED_ONEZERO_TIMEOUT',mode,flush=True)
