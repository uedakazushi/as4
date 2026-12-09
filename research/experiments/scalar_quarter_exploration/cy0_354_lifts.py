from pathlib import Path
import json,sympy as s
from itertools import combinations_with_replacement
from sympy.polys.matrices import DomainMatrix
ids=[]
for name in ['D0_scd_001','D0_scd_011','D0_sd_0001','D0_sd_0011','D0_sd_0101']:
 r=json.loads(Path('work/354_'+name+'_pf.json').read_text());n=len(r['N']);z=s.symbols('xi:'+str(n));P=[s.Poly(s.sympify(v),*z)for v in r['pfaffians']];H=[s.Poly(s.sympify(v),*z)for v in r['H']];hi=[j for j,h in enumerate(H)if h];mons=[s.prod(z[j]for j in ix)for ix in combinations_with_replacement(range(n),2)];cols=[];labels=[]
 for j,p in enumerate(P):
  for m in mons:cols.append(s.Poly(p.as_expr()*m,*z));labels.append((j,m))
 rows=sorted(set(mon for p in cols for mon,co in p.terms()));A=s.MutableSparseMatrix(len(rows),len(cols),{});lookup={mon:j for j,mon in enumerate(rows)}
 for k,p in enumerate(cols):
  for mon,co in p.terms():A[lookup[mon],k]=co
 # Only retain independent columns. No symbolic parameter is inverted.
 piv=DomainMatrix.from_Matrix(A).convert_to(s.QQ).rref()[1];B=A[:,list(piv)];brows=DomainMatrix.from_Matrix(B.T).convert_to(s.QQ).rref()[1];Bi=B[list(brows),:].inv();witness=[]
 for k,j in enumerate(hi):
  tar=H[j]**2;rhs=s.Matrix([tar.coeff_monomial(mon)for mon in rows]);co=Bi*rhs[list(brows),:];assert B*co==rhs;assert set(tar.monoms())<=set(rows)
  by={}
  for pidx,e in zip(piv,co):
   if e:
    idx,m=labels[pidx];by[idx]=by.get(idx,0)+e*m
  for idx,e in by.items():witness.append([idx,k,str(s.expand(e))])
 ids.append(dict(family=name,bases=['H'+str(j+1)for j in hi],exponents=[2]*len(hi),witness=witness));print(name,'IDENTITIES',len(hi),'terms',len(witness),flush=True)
Path('work/354_identities.json').write_text(json.dumps(ids,indent=2)+'\n')
