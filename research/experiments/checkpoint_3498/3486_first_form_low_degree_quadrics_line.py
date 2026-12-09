from pathlib import Path
source=Path('work/3475_canonical_Newton_sampler.py').read_text();exec(compile(source[:source.index('f=[one]')],'canonical_all12branches','exec'))
mons=list(itertools.combinations_with_replacement(range(12),2));Q=[[(V[i]*V[j]).truncate(order)for i,j in mons]for V in branches];stq=time.monotonic()
for d in range(5):
 M=nmod_mat(12*order,len(mons)*(d+1),p)
 for seed,row in enumerate(Q):
  for j,co in enumerate(row):
   for a,c in enumerate(co):
    if not c:continue
    for b in range(min(d,order-1-a)+1):M[seed*order+a+b,j*(d+1)+b]=int(c)
 K,n=M.nullspace();print('LOW_DEGREE_QUADRATIC_SYZYGIES',d,'nullity',n,'sec',time.monotonic()-stq,flush=True)
 Path('work/3486_line_quadratic_relations_'+str(p)+'_'+str(alpha)+'_'+str(beta)+'_d'+str(d)+'.json.gz').write_bytes(gzip.compress(json.dumps({'prime':p,'alpha':alpha,'beta':beta,'order':order,'degree':d,'monomials':mons,'nullity':n,'basis':[[[int(K[j*(d+1)+b,i])for b in range(d+1)]for j in range(len(mons))]for i in range(n)]}).encode()))
