from pathlib import Path
import os,json,subprocess,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
started=time.monotonic();ctx=fmpq_mpoly_ctx.get(('k','tau','unused'));k,tau,_=ctx.gens();units=[k,tau,k-1,tau-4];S=k*tau*(k-1)*(tau-4)
records=json.load(open('work/6526_six_bivariate_marker_actual_domains.json'))['records']
records+= [dict(prefix='6531',**json.load(open('work/6531_actual_joint_domain.json'))),dict(prefix='6533',**json.load(open('work/6533_actual_joint_domain.json')))]
reduced=[];meta=[]
for r in records:
    D=fmpq_mpoly(r['D'],ctx);unit,factors=D.factor();p=ctx.constant(1)
    for f,e in factors:
        if any(f.gcd(g).total_degree()>0 for g in units):continue
        p*=f
    reduced.append(p);meta.append({'prefix':r['prefix'],'squarefree_domain_after_declared_units':str(p)})
lines=['ring R=0,(tau,k),dp;','option(redSB);','ideal I='+','.join(map(str,reduced[:6]))+';','ideal G=std(I);','print("SIX_DIM");dim(G);','poly d7='+str(reduced[6])+';','poly d8='+str(reduced[7])+';','poly r7=reduce(d7,G);','poly r8=reduce(d8,G);','print("REMAINDER_TERMS");size(r7);size(r8);','ideal H=G,r7,r8;','ideal J=std(H);','print("EIGHT_DIM_SIZE");dim(J);size(J);','if(size(J)<=2){J;}','ring L=0,(z,tau,k),dp;','ideal I='+','.join(map(str,reduced))+',1-z*('+str(S)+');','ideal G=std(I);','print("LOCALIZED_EIGHT_DIM_SIZE");dim(G);size(G);','if(size(G)<=2){G;}','quit;']
prefix=Path('work/6534_eight_frame_domain_cover');prefix.with_suffix('.sing').write_text('\n'.join(lines)+'\n')
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-tools/singular-deps/root/usr/lib/x86_64-linux-gnu:/workspace/as4-tools/flint-deps/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-tools/singular-deps/root/usr/lib/x86_64-linux-gnu/singular/MOD';env['SINGULARPATH']='/workspace/as4-tools/singular-deps/root/usr/share/singular/LIB'
with prefix.with_suffix('.txt').open('w')as log:p=subprocess.run(['timeout','60','/workspace/as4-tools/singular-deps/root/usr/bin/Singular','-q',str(prefix.with_suffix('.sing'))],stdout=log,stderr=subprocess.STDOUT,env=env)
Path('work/6534_eight_frame_domain_cover_probe.json').write_text(json.dumps({'status':'CAS_DISCOVERY_ONLY_NATIVE_COVER_WITNESS_STILL_REQUIRED','exit_code':p.returncode,'records':meta,'declared_unit_product':str(S),'seconds':time.monotonic()-started},indent=2)+'\n');print('EIGHT_FRAME_CAS_EXIT',p.returncode,time.monotonic()-started,flush=True)
