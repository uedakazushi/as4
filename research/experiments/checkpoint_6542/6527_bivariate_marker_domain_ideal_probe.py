from pathlib import Path
import json,os,subprocess,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly

started=time.monotonic();ctx=fmpq_mpoly_ctx.get(('k','tau','unused'));k,tau,_=ctx.gens()
data=json.load(open('work/6526_six_bivariate_marker_actual_domains.json'));polys=[];records=[]
# Only declared known coefficient divisors are removed. Remaining common
# zeros of these polynomials, not their gcd, are the domain obstruction.
units=[k,tau,k-1,k+1,tau-4,k-2,2*k+1,k*k-k*tau+2*k+1]
S=ctx.constant(1)
for p in units:S*=p
for r in data['records']:
    D=fmpq_mpoly(r['D'],ctx);u,factors=D.factor();reduced=ctx.constant(1);kept=[]
    for f,e in factors:
        if any(f.gcd(unit).total_degree()>0 for unit in units):continue
        reduced*=f;kept.append(str(f))
    polys.append(reduced);records.append({'prefix':r['prefix'],'squarefree_domain_after_declared_units':str(reduced),'retained_factors':kept})
lines=['ring R=0,(tau,k),dp;','option(redSB);','ideal I='+','.join(map(str,polys))+';','print("RAW_BAD_INTERSECTION");','ideal G=std(I);','size(G);','dim(G);','G;','ring L=0,(z,tau,k),dp;','ideal I='+','.join(map(str,polys))+',1-z*('+str(S)+');','print("LOCALIZED_BAD_INTERSECTION");','ideal G=std(I);','size(G);','dim(G);','G;','quit;']
prefix=Path('work/6527_bivariate_marker_domain_ideal');prefix.with_suffix('.sing').write_text('\n'.join(lines)+'\n')
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-tools/singular-deps/root/usr/lib/x86_64-linux-gnu:/workspace/as4-tools/flint-deps/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-tools/singular-deps/root/usr/lib/x86_64-linux-gnu/singular/MOD';env['SINGULARPATH']='/workspace/as4-tools/singular-deps/root/usr/share/singular/LIB'
with prefix.with_suffix('.txt').open('w')as log:p=subprocess.run(['timeout','45','/workspace/as4-tools/singular-deps/root/usr/bin/Singular','-q',str(prefix.with_suffix('.sing'))],stdout=log,stderr=subprocess.STDOUT,env=env)
Path('work/6527_bivariate_marker_domain_ideal_probe.json').write_text(json.dumps({'status':'BOUNDED_CAS_DOMAIN_IDEAL_DISCOVERY_ONLY_NOT_NATIVE_BEZOUT_PROOF','exit_code':p.returncode,'records':records,'declared_unit_product':str(S),'seconds':time.monotonic()-started},indent=2)+'\n');print('CAS_DOMAIN_DISCOVERY_EXIT',p.returncode,time.monotonic()-started,flush=True)
