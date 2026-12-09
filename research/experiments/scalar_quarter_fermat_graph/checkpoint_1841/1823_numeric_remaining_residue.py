import sys,json,time
sys.path.insert(0,'code')
import sympy as s
from itertools import combinations
from flint import fmpq,fmpq_mpoly_ctx
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_fixed_projection_kernel import PAIRS
source=json.load(open('certificates/scalar_quarter_onepoint_fermat_remaining_atlas_certificate.json'));report=[]
for name,values in [('two_mixed_open',[1,2]),('three_mixed',[1,2,0]),('three_mixed',[1,2,3])]:
 rec=next(r for r in source['families'] if r['name']==name);params=s.symbols(' '.join(rec['parameters']),real=True,seq=True);loc=dict(zip(rec['parameters'],params));sub=dict(zip(params,values));K=s.Matrix([[s.sympify(c,locals=loc).subs(sub) for c in row] for row in rec['kernel']]);ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j) for j in range(9)),ordering='lex');vs=ctx.gens();C=[[ctx.constant(0) for j in range(12)] for k in range(12)]
 for row,(j,k) in enumerate(PAIRS):
  p=ctx.from_dict({tuple(int(l==n) for l in range(9)):fmpq(int(c.p),int(c.q)) for n,c in enumerate(K[row,:]) if c});C[j][k]=p;C[k][j]=-p
 @lru_cache(None)
 def pf(ix):
  if not ix:return ctx.constant(1)
  return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:]) for j in range(1,len(ix))),ctx.constant(0))
 P=pf(tuple(range(6)));src=[pf(ix) for ix in combinations(range(12),8)];src=[p for p in src if p];tg=[P*x for x in vs];mons=sorted({m for p in src+tg for m in p.to_dict()});idx={m:j for j,m in enumerate(mons)}
 def matrix(ps):return DomainMatrix({i:{idx[m]:s.QQ(int(co.numerator),int(co.denominator)) for m,co in p.to_dict().items()} for i,p in enumerate(ps)},(len(ps),len(mons)),s.QQ)
 start=time.monotonic();print(name,values,'MATRIX',len(src),len(mons),flush=True);S=matrix(src);T=matrix(tg);rr,piv=S.rref();R=T-T.extract(range(9),piv).matmul(rr.extract(range(len(piv)),range(len(mons))));cols=R.rref()[1];A=R.extract(range(9),cols).to_Matrix();rows=list(A.T.rref()[1]);A=A*A[rows,:].inv();r=A.cols;print(name,values,'IMAGE',r,'rank',len(piv),'seconds',time.monotonic()-start,'basis',A.tolist(),flush=True);out={'name':name,'values':values,'residual_image_rank':r,'source_rank':len(piv),'basis':[[str(c) for c in row] for row in A.tolist()]};report.append(out)
 if r<=4:
  cc=fmpq_mpoly_ctx.get(tuple('u'+str(j) for j in range(r)),ordering='lex');u=cc.gens();linear=[sum((fmpq(int(A[j,k].p),int(A[j,k].q))*u[k] for k in range(r)),cc.constant(0)) for j in range(9)];powers={(j,e):linear[j]**e for j in range(9) for e in range(5)}
  def restrict(p):
   out=cc.constant(0)
   for mon,co in p.to_dict().items():
    pp=cc.constant(co)
    for j,e in enumerate(mon):
     if e:pp*=powers[j,e]
    out+=pp
   return out
  ps=restrict(P);q=[restrict(p) for p in src];q=[p for p in q if p];g=None
  for p in q:g=p if g is None else g.gcd(p)
  print(name,values,'RESTRICTED_PS',ps,'Qcount',len(q),'gcd',g,flush=True);out.update({'restricted_PS':str(ps),'restricted_nonzero_Pfaffians':len(q),'restricted_quartic_gcd':str(g)})
 open('work/1823_numeric_remaining_residue.json','w').write(json.dumps(report,indent=2)+'\n')
