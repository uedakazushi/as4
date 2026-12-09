from pathlib import Path
import sys,itertools,time,json
sys.path.insert(0,'code')
from univariate_rational_groebner import RationalUnivariateGroebner
from flint import fmpq_mpoly
start=time.monotonic();A=RationalUnivariateGroebner(('u0','u3','u4','u5','u6','u7','z'));ls=Path('work/4353_reduced_generic_CAS.txt').read_text().splitlines();assert ls[-1]=='REDUCED_GENERIC_CURVE_QQ_DONE';i=ls.index('REDUCED_GENERIC_CURVE_GENS=21');G=[fmpq_mpoly(s.rstrip(','),A.ctx)for s in ls[i+1:-1]];assert len(G)==21;leading=[A.leading(g)for g in G]
for count,(i,j)in enumerate(itertools.combinations(range(21),2),1):
 assert A.reduce_zero(A.spair(G[i],G[j],leading[i],leading[j]),G,leading),(i,j)
 if count%30==0:print('EXACT_QQq_SPAIRS',count,A.steps,time.monotonic()-start,flush=True)
mons=A.standard_monomials(G,8);assert len(mons)==8 and not A.reduce_zero(A.one,G,leading);out={'status':'PASS_ALL210_QQq_SPAIRS_AND_EIGHT_STANDARD_MONOMIALS','steps':A.steps,'standard_monomials':[list(m)for m in sorted(mons)],'seconds':time.monotonic()-start};Path('work/4354_QQq_reduced_GB_independent.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
