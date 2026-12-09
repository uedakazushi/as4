"""Complete rational cyclic kernels for the six planar length-four complete intersections."""
import json
from pathlib import Path
from itertools import combinations,product
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic,WORDS,INDEX
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];records=json.loads((ROOT/'research_inputs/scalar_quarter_planar_four_projection_kernels.json').read_text());assert len(records)==6;reports=[];perm=[INDEX[(w[::-1])[1:]+(w[::-1])[:1]]for w in WORDS];assert all(perm[perm[j]]==j for j in range(256))
for rec in records:
 qs=[s.sympify(q,locals=dict(zip('abcd',Y)))for q in rec['quadrics']];assert s.gcd(qs[0],qs[1])==1 and qs[2:]==[Y[0]*Y[3],Y[1]*Y[3],Y[2]*Y[3],Y[3]**2];Z=s.Matrix.hstack(*list(map(tensor_quad,qs)),*[s.I*w for w in K]);assert DomainMatrix.from_Matrix(Z).convert_to(s.QQ_I).rank()==12;pairs=list(combinations(range(12),2));W=s.Matrix.hstack(*[s.kronecker_product(Z[:,a],Z[:,b])-s.kronecker_product(Z[:,b],Z[:,a])for a,b in pairs]);M=s.Matrix.hstack(*[cyclic(W[:,j],s.I)for j in range(66)]);R=M.applyfunc(s.re);assert(M-R+s.I*R[perm,:]).applyfunc(s.expand)==s.zeros(256,66);DM=DomainMatrix.from_Matrix(R).convert_to(s.QQ);piv=DM.rref()[1];assert len(piv)==48;rows=DomainMatrix.from_Matrix(R[:,list(piv)].T).convert_to(s.QQ).rref()[1];minor=DomainMatrix.from_Matrix(R[list(rows),list(piv)]).convert_to(s.QQ).det();assert minor
 N=s.Matrix([[s.Rational(co)for co in row]for row in rec['kernel']]);assert N.shape==(66,18)and R*N==s.zeros(256,18)and DomainMatrix.from_Matrix(N.T).convert_to(s.QQ).rank()==18;v=s.symbols('v:18');C=s.zeros(12)
 for(a,b),co in zip(pairs,N*s.Matrix(v)):C[a,b]=co;C[b,a]=-co
 def pf(ids):
  if not ids:return s.Integer(1)
  return s.expand(sum((-1)**(j+1)*C[ids[0],ids[j]]*pf(ids[1:j]+ids[j+1:])for j in range(1,len(ids))))
 P=pf(tuple(range(6)));assert P!=0 and s.expand(P-s.sympify(rec['pfaffian'],locals=dict(zip(map(str,v),v))))==0
 gb=s.groebner(qs[:2],*Y[:3],order='grevlex');lms=[tuple(p.LM(order=gb.order).exponents)for p in gb.polys]
 for n in range(1,7):
  mons={tuple(w.count(j)for j in range(3))for w in product(range(3),repeat=n)};dim=sum(not any(all(a>=b for a,b in zip(mm,lm))for lm in lms)for mm in mons);assert dim==(3 if n==1 else 4)
 reports.append({'name':rec['name'],'cyclic_constraint_rank':48,'kernel_dimension':18,'constraint_minor_rows':list(rows),'constraint_minor_columns':list(piv),'constraint_minor_determinant':str(minor),'SS_Pfaffian_nonzero_polynomial':True,'plane_quadrics_coprime':True})
result={'status':'PASS','scope':'The six planar length4 base-scheme projection models and their complete characteristiczero cyclic kernels.','models':reports,'limitations':['Nonzero SS Pfaffian alone does not prove middle rank6 or regularity.','Remaining models are classified or excluded separately;global classification andindependent audit remain open.']};(ROOT/'certificates/scalar_quarter_planar_four_projection_kernels_certificate.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS: six planar length-four projection models and complete rational cyclic kernels')
