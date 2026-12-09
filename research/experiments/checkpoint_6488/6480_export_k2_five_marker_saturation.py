from pathlib import Path
import json,os,subprocess,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();old=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(5))+('k','tau'));ctx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(5))+('tau',));d=json.load(open('work/5936_five_after_quadric_K_model.json'));m=json.load(open('work/5940_five_all258_three_PL.json'))
def spec(s):
 dd={}
 for e,c in fmpq_mpoly(s,old).to_dict().items():ee=e[:5]+(e[6],);dd[ee]=dd.get(ee,0)+c*2**int(e[5])
 return ctx.from_dict(dd)
Q=list(map(spec,d['quadrics']));Phi=list(map(spec,d['Phi33']));P=spec(d['P']);markers=list(map(spec,m['target_linears']));assert all(P for _ in [0]);I=[p for p in Q+Phi if p];prefix='work/6480_k2_five_marker_field'
lines=['ring R=(0,tau),(zz,w0,w1,w2,w3,w4),dp;','option(redSB);','ideal I='+','.join(map(str,I))+';','poly P='+str(P)+';','ideal J=I,1-zz*P;','print("K2_FIVE_SATURATION_LOADED");','ideal G=slimgb(J);','print("K2_FIVE_SATURATION_GB");','size(G);','dim(G);','G;']
for i,marker in enumerate(markers):
 lines.extend(['poly M'+str(i)+'='+str(marker)+';','print("MARKER_REMAINDERS_'+str(i)+'");'])
 for power in [1,2,3,4]:lines.append('reduce(M'+str(i)+'^'+str(power)+',G);')
lines.append('quit;');Path(prefix+'.sing').write_text('\n'.join(lines)+'\n');Path(prefix+'_input.json').write_text(json.dumps({'status':'BOUNDED_CAS_DISCOVERY_INPUT_ONLY_NOT_MEMBERSHIP_PROOF','quadrics':list(map(str,Q)),'Phi33':list(map(str,Phi)),'P':str(P),'marker_linears':list(map(str,markers)),'scope':'Conditional five-space only; sourcebinding/unitcontents/fullsixnecessaryseparate. CoefficientfieldQQ(tau)calculationdoesNOTcloseparameterpoles.','seconds':time.monotonic()-st},indent=2)+'\n')
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-tools/singular-deps/root/usr/lib/x86_64-linux-gnu:/workspace/as4-tools/flint-deps/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-tools/singular-deps/root/usr/lib/x86_64-linux-gnu/singular/MOD';env['SINGULARPATH']='/workspace/as4-tools/singular-deps/root/usr/share/singular/LIB'
with open(prefix+'.txt','w')as f:r=subprocess.run(['timeout','45','/workspace/as4-tools/singular-deps/root/usr/bin/Singular','-q',prefix+'.sing'],env=env,stdout=f,stderr=subprocess.STDOUT)
Path(prefix+'_run.json').write_text(json.dumps({'status':'CAS_DISCOVERY_RETURNED_NOT_NATIVE_PROOF'if r.returncode==0 else'BOUNDED_CAS_DISCOVERY_TIMEOUT_OR_FAILURE_NOT_AS_CONCLUSION','exit_code':r.returncode,'seconds':time.monotonic()-st},indent=2)+'\n');print('BOUNDED_K2_FIVE_CAS_DISCOVERY_EXIT',r.returncode,'seconds',time.monotonic()-st,flush=True)
