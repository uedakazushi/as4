from pathlib import Path
import json,sympy as s
from itertools import combinations_with_replacement
from sympy.polys.matrices import DomainMatrix
ids=[];t=s.Symbol('k')
for name in ['D1_sq_L001']:
 r=json.loads(Path('work/361_'+name+'_pf.json').read_text());n=len(r['N']);z=s.symbols('xi:'+str(n));P=[s.Poly(s.sympify(v),*z)for v in r['pfaffians']];H=[s.Poly(s.sympify(v),*z)for v in r['H']];hi=[j for j,h in enumerate(H)if h];mons=[s.prod(z[j]for j in ix)for ix in combinations_with_replacement(range(n),2)];cols=[];labels=[]
 for j,p in enumerate(P):
  for m in mons:cols.append(s.Poly(p.as_expr()*m,*z));labels.append((j,m))
 rows=sorted(set(mon for p in cols for mon,co in p.terms()));A=s.MutableSparseMatrix(len(rows),len(cols),{});lookup={mon:j for j,mon in enumerate(rows)}
 for k,p in enumerate(cols):
  for mon,co in p.terms():A[lookup[mon],k]=co
 # Point selection only chooses a prospective basis; polynomial identities verify the outcome.
 A0=A.subs(t,s.I);piv=DomainMatrix.from_Matrix(A0).convert_to(s.QQ_I).rref()[1];B=A[:,list(piv)];brows=DomainMatrix.from_Matrix(A0[:,list(piv)].T).convert_to(s.QQ_I).rref()[1];print(name,'rank',len(piv),'rows',len(rows),flush=True)
 BB=DomainMatrix.from_Matrix(B[list(brows),:]).convert_to(s.QQ.frac_field(t));Bi=BB.inv();witness=[];denoms=[]
 for k,j in enumerate(hi):
  tar=H[j]**2;rhs=s.Matrix([tar.coeff_monomial(mon)for mon in rows]);co=(Bi*DomainMatrix.from_Matrix(rhs[list(brows),:]).convert_to(BB.domain)).to_Matrix();assert(B*co-rhs).applyfunc(s.cancel)==s.zeros(len(rows),1);assert set(tar.monoms())<=set(rows)
  denom=s.factor(s.lcm_list([s.denom(e)for e in co]));denoms.append(str(denom));by={}
  for pidx,e in zip(piv,co):
   if e:
    idx,m=labels[pidx];by[idx]=by.get(idx,0)+s.cancel(denom*e)*m
  for idx,e in by.items():witness.append([idx,k,str(s.expand(e))])
  print(name,'H',j+1,'denom',denom,flush=True)
 ids.append(dict(family=name,bases=['H'+str(j+1)for j in hi],exponents=[2]*len(hi),multipliers=denoms,witness=witness));Path('work/366_zero_uw_alternate_identities.json').write_text(json.dumps(ids,indent=2)+'\n')
