from pathlib import Path
import sys,time,json,gzip,itertools,contextlib,io,random
from flint import nmod_mat
prime=int(sys.argv[1])if len(sys.argv)>1 else 1009
degree=int(sys.argv[2])if len(sys.argv)>2 else 1
order=32;st0=time.monotonic();prefix=Path('work/3475_canonical_Newton_sampler.py').read_text().split('f=[one]')[0];mons=list(itertools.combinations_with_replacement(range(12),2));paramons=[(a,b,d-a-b)for d in range(degree+1)for a in range(d+1)for b in range(d-a+1)];rng=random.Random(3488);directions=[(2,3),(17,29)]+[(rng.randrange(1,900),rng.randrange(1,900))for _ in range(2*len(paramons)+2)];M=nmod_mat(len(directions)*12*order,len(mons)*len(paramons),prime)
for di,(alpha,beta)in enumerate(directions):
 env={'__name__':'__main__'};sys.argv=['sampler',str(prime),str(order),str(alpha),str(beta)]
 with contextlib.redirect_stdout(io.StringIO()):exec(compile(prefix,'canonical_seed_lift','exec'),env)
 branches=env['branches'];Q=[[(V[i]*V[j]).truncate(order)for i,j in mons]for V in branches]
 for seed,row in enumerate(Q):
  for j,co in enumerate(row):
   for pm,(a,b,c)in enumerate(paramons):
    shift=a+b+c;scale=pow(alpha,b,prime)*pow(beta,c,prime)%prime
    for e,value in enumerate(co):
     if value and e+shift<order:M[(di*12+seed)*order+e+shift,j*len(paramons)+pm]=int(value)*scale%prime
 print('GLOBAL_LOW_QUAD_DIRECTION',di+1,len(directions),'seconds',round(time.monotonic()-st0,2),flush=True)
K,n=M.nullspace();print('GLOBAL_LOW_QUADRICS_NULLITY',degree,n,'seconds',round(time.monotonic()-st0,2),flush=True)
B=nmod_mat([[int(K[j,i])for j in range(M.ncols())]for i in range(n)],prime);R,rank=B.rref();assert rank==n
report={'status':'GF_GLOBAL_LOW_QUADRATIC_RELATIONS_DISCOVERY_NOT_QQ_PROOF','prime':prime,'parameter_degree':degree,'order':order,'directions':directions,'parameter_monomials':paramons,'coordinate_monomials':mons,'nullity':n,'rref_rows':[[int(R[i,j])for j in range(R.ncols())]for i in range(n)],'seconds':time.monotonic()-st0};Path('work/3488_global_low_quadrics_'+str(prime)+'_d'+str(degree)+'.json.gz').write_bytes(gzip.compress(json.dumps(report).encode()))
