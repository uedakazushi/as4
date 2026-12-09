import sys,json,time,itertools
from pathlib import Path
from functools import lru_cache
sys.path.insert(0,'code')
import sympy as s
from flint import nmod_mpoly_ctx,nmod_mat
from scalar_quarter_fixed_projection_kernel import PAIRS
start=time.monotonic();p=1009;tp=439;im=469;t=s.Symbol('t');data=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json').read_text());cx=nmod_mpoly_ctx.get(tuple('v'+str(j)for j in [0,3,4,5,6,7,10,11]),p,ordering='lex');vv=cx.gens();loc={j:k for k,j in enumerate([0,3,4,5,6,7,10,11])};values={j:vv[k]for j,k in loc.items()};iv=lambda x:pow(x,-1,p);values.update({1:cx.constant((1-im)*iv(4)%p),2:cx.constant(3*tp*iv(4)%p),8:cx.constant((1+3*im)*iv(8)%p),9:cx.constant(-tp*iv(8)%p)})
C=[[cx.constant(0)for j in range(12)]for k in range(12)]
for row,(i,j)in zip(data['kernel_record']['kernel'],PAIRS):
 q=cx.constant(0)
 for k,co in enumerate(row):
  poly=s.Poly(s.sympify(co,locals={'t':t}),t,domain=s.QQ);a=sum(int(a.p)*iv(int(a.q))*pow(tp,int(m[0]),p)for m,a in poly.terms())%p
  if a:q+=values[k]*a
 C[i][j]=q;C[j][i]=-q
@lru_cache(None)
def pf(ix):
 if not ix:return cx.constant(1)
 return sum((C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])*(-1 if j%2==0 else 1)for j in range(1,len(ix))),cx.constant(0))
fw=[5,1,0,3,2,4,5,2,1,1,0,3];indices=[ix for ix in itertools.combinations(range(12),8)if sum(fw[j]for j in ix)%3==0];sources=[pf(ix)for ix in indices];P=pf(tuple(range(6)));targets=[P*values[j]for j in [0,4,7,11]];dd=[q.to_dict()for q in sources];td=[q.to_dict()for q in targets];mons=sorted({m for q in dd+td for m in q});mi={m:j for j,m in enumerate(mons)}
def row(q):
 out=[0]*len(mons)
 for m,c in q.items():out[mi[m]]=int(c)
 return out
E,rank=nmod_mat([row(q)for q in dd],p).rref();cols=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];rem=nmod_mat([row(q)for q in td],p)-nmod_mat([[row(q)[j]for j in cols]+[0]*(len(sources)-rank)for q in td],p)*E;members=[not any(rem[k,j]for j in range(rem.ncols()))for k in range(4)];result={'scope':'GF only constant-span membership extra B, not char0proof','prime':p,'t':tp,'i':im,'sources':len(sources),'monomials':len(mons),'rank':rank,'P_times_A_members':members};Path('work/2427_binary_T2_extra_B_A_necessity_probe.json').write_text(json.dumps(result,indent=2)+'\n');print(result,'SECONDS',time.monotonic()-start,flush=True)
