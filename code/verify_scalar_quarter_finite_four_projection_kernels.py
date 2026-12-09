"""Complete rational cyclic kernels of the nine nondegenerate length-four schemes."""
import json,sympy as s
from pathlib import Path
from itertools import combinations,product
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic,WORDS,INDEX
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];records=json.loads((ROOT/'research_inputs/scalar_quarter_finite_four_projection_kernels.json').read_text());report=[]
perm=[INDEX[(w[::-1])[1:]+(w[::-1])[:1]]for w in WORDS];assert all(perm[perm[j]]==j for j in range(256))
for rec in records:
 qs=[s.sympify(q,locals=dict(zip('abcd',Y)))for q in rec['quadrics']];B=list(map(tensor_quad,qs))+[s.I*v for v in K];assert s.Matrix.hstack(*B).rank()==12
 pairs=list(combinations(range(12),2));W=s.Matrix.hstack(*[s.kronecker_product(B[j],B[k])-s.kronecker_product(B[k],B[j])for j,k in pairs]);M=s.Matrix.hstack(*[cyclic(W[:,j],s.I)for j in range(66)]);R=M.applyfunc(s.re)
 assert (M-R+s.I*R[perm,:]).applyfunc(s.expand)==s.zeros(256,66)
 # M=(I-iP)R; since P²=I, I-iP is invertible. Thus the rational
 # kernel below complexifies to the entire geometric cyclic kernel.
 N=s.Matrix([[s.Rational(v)for v in row]for row in rec['kernel']]);assert N.shape==(66,18)and R*N==s.zeros(256,18)
 pivots=DomainMatrix.from_Matrix(R).convert_to(s.QQ).rref()[1];assert len(pivots)==48
 rows=DomainMatrix.from_Matrix(R[:,list(pivots)].T).convert_to(s.QQ).rref()[1];det=DomainMatrix.from_Matrix(R[list(rows),list(pivots)]).convert_to(s.QQ).det();assert det
 npiv=DomainMatrix.from_Matrix(N.T).convert_to(s.QQ).rref()[1];assert len(npiv)==18
 z=s.symbols('v:18');C=s.zeros(12)
 for(j,k),v in zip(pairs,N*s.Matrix(z)):C[j,k]=v;C[k,j]=-v
 def pf(ix):
  if not ix:return s.Integer(1)
  return s.expand(sum((-1)**(k+1)*C[ix[0],ix[k]]*pf(ix[1:k]+ix[k+1:])for k in range(1,len(ix))))
 p=pf(list(range(6)));assert s.expand(p-s.sympify(rec['pfaffian'],locals=dict(zip(map(str,z),z))))==0 and p!=0
 excluded=rec['name']=='fat4_edim3'
 if excluded:
  image=W*N;assert all(image[j,k]==0 for j,w in enumerate(WORDS)if 0 in w for k in range(18))
 # Actual quadrics of each scheme span six dimensions, and their
 # common graded algebra has the four expected independent sections.
 gb=s.groebner(qs,*Y,order='grevlex');lms=[tuple(p.LM(order=gb.order).exponents)for p in gb.polys]
 for n in range(1,7):
  monomials={tuple(w.count(i)for i in range(4))for w in product(range(4),repeat=n)}
  assert sum(not any(all(e>=f for e,f in zip(mon,lm))for lm in lms)for mon in monomials)==4
 report.append({'name':rec['name'],'cyclic_kernel_dimension':18,'constraint_rank':48,'exact_constraint_minor_rows':list(rows),'exact_constraint_minor_columns':list(pivots),'exact_constraint_minor_determinant':str(det),'kernel_independent_rows':list(npiv),'SS_Pfaffian_nonzero_polynomial':True,'excluded_by_full_variable_support':excluded})
print('PASS: nine full rational cyclic kernels,rank48 certificates,and nondegenerate length-four projection models')
(ROOT/'certificates/scalar_quarter_finite_four_projection_kernels_certificate.json').write_text(json.dumps({'status':'PASS','models':report,'scope':'Nine nondegenerate length-four base-scheme presentations. One embedding-dimension-three model excluded by the existing full-variable-support theorem.','limitations':['Nonzero SS Pfaffian polynomial alone does not establish middle rank six or AS regularity.','The remaining eight projection models are not classified by this kernel computation.','Degenerate and empty base schemes, independent audit, and global classification remain open.']},indent=2)+'\n')
