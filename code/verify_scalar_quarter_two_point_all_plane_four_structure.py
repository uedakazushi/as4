"""Exact identities supporting the all-plane-four structural reduction; not an AS classification."""
import json
from pathlib import Path
from itertools import combinations
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_all_plane_four_structure'
a,b,c,d=Y;ss,tt,z,lam=s.symbols('ss tt z lam');r=s.symbols('r:5')
Ma=s.Matrix([[1,0,0,0],[0,1,0,0],[0,0,1,0]]);Md=s.Matrix([[0,1,0,0],[0,0,1,0],[0,0,0,1]])
MM=ss*Ma+tt*Md;minors=[s.expand(MM[:,ix].det())for ix in combinations(range(4),3)]
assert minors==[ss**3,ss**2*tt,ss*tt**2,tt**3]
kernel=s.Matrix([-tt**3,ss*tt**2,-ss**2*tt,ss**3]);assert MM*kernel==s.zeros(3,1)
av=s.Matrix(r[:4]);dv=s.Matrix(r[1:]);assert Ma*dv==Md*av
# The transpose pencil used to rule out points outside the support line has the same full-rank certificate.
assert (tt*Ma.T-ss*Md.T).T==tt*Ma-ss*Md
# A reusable one-parameter Hankel chart, without claiming it covers all five-coefficient choices.
aa=s.Matrix([1,0,lam,0]);dd=s.Matrix([0,lam,0,1]);bb=s.Matrix([0,1,0,0]);cc=s.Matrix([0,0,1,0])
P=s.Matrix.hstack(aa,bb,cc,dd);assert P.det()==1
images=[Ma*aa,Ma*bb,Ma*cc,Ma*dd,Md*bb,Md*cc,Md*dd]
H=s.Matrix.hstack(*images)
relations=s.Matrix([[0,1,0,0,0,-1,0],[0,-lam,0,1,0,0,0],[1,0,-lam,0,-1,0,0],[0,0,-1,0,-lam,0,1]])
assert H*relations.T==s.zeros(3,4)and relations.rank()==4 and H.rank()==3
# Universal cubic identities, before substituting the two Hankel rows for a,d.
aa0,dd0,e0,e1,e2,e3=s.symbols('aa0 dd0 e0 e1 e2 e3')
gb0=s.groebner([dd0*e0,aa0*e3,aa0*e0-dd0*e1,aa0*e1-dd0*e2,aa0*e2-dd0*e3],aa0,dd0,e0,e1,e2,e3)
assert all(gb0.reduce(q*e)[1]==0 for q in [aa0*e0,aa0*e1,aa0*e2]for e in [e0,e1,e2,e3])
# Geometric example: all-plane-four does occur, even with exactly two simple support points.
U=[b*c,a*b,a*c+b*d,c*d+a*a,d*d];Z=s.Matrix.hstack(*map(tensor_quad,U));assert Z.rank()==5
bar=[s.expand(q.subs(a,-z*d))for q in U];B=s.Matrix.hstack(*map(tensor_quad,bar));rows=[6,7,11,15]
assert B[rows,[0,2,3,4]].det()!=0
# Symmetric tensors use half coefficients, so verify the fixed minor explicitly.
assert B[rows,[0,2,3,4]].det()==s.Rational(1,8)
kv=s.Matrix([0,1,z,z*z,-z**4]);assert B*kv==s.zeros(16,1)
assert s.expand(sum(q*co for q,co in zip(U,kv))-(a+z*d)*(b+z*c+z*z*a-z**3*d))==0
end=s.Matrix.hstack(*[tensor_quad(q.subs(d,0))for q in U]);assert end.rank()==4 and end[:,4]==s.zeros(16,1)
assert [p.as_expr()for p in s.groebner([q.subs(b,1)for q in U],a,c,d).polys]==[a,c,d]
assert [p.as_expr()for p in s.groebner([q.subs(c,1)for q in U],a,b,d).polys]==[a,b,d]
# Every projective point lies in these two charts or has b=c=0; the latter gives a=d=0.
assert [s.expand(q.subs({b:0,c:0}))for q in U]==[0,0,0,a*a,d*d]
mons=[s.prod(Y[j]for j in ix)for ix in __import__('itertools').combinations_with_replacement(range(4),3)]
S=s.Matrix([[s.expand(v*q).coeff(m)for q in U for v in Y]for m in mons]);assert S.rank()==18
syz1=s.Matrix([a,-c,0,0,0]);syz2=s.Matrix([d,a,0,-b,0]);assert sum(q*l for q,l in zip(U,syz1)).expand()==0 and sum(q*l for q,l in zip(U,syz2)).expand()==0
proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());assert all(s.expand(s.sympify(e)-q)==0 for e,q in zip(proof['U'],U))
ZZ=s.Matrix.hstack(*map(tensor_quad,U),*K);ij=list(combinations(range(11),2));M=s.Matrix.hstack(*[cyclic(s.kronecker_product(ZZ[:,j],ZZ[:,k])-s.kronecker_product(ZZ[:,k],ZZ[:,j]),s.I)for j,k in ij]);N=s.Matrix(proof['N']);assert N.shape==(3,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,3)
assert N[:,proof['kernel_pivot']].det()==2
assert len(proof['constraint_rows'])==len(proof['constraint_cols'])==52
assert DomainMatrix.from_Matrix(M[proof['constraint_rows'],proof['constraint_cols']]).convert_to(s.QQ_I).det()==s.QQ_I.from_sympy(s.Integer(32))
zz=s.symbols('z:3');A=s.zeros(11)
for val,(j,k)in zip(N.T*s.Matrix(zz),ij):A[j,k]=val;A[k,j]=-val
phase=s.diag(*([1]*5+[-s.I]*6));C=(phase*A*phase).applyfunc(s.expand);assert C==s.Matrix(proof['C'])
def pf4(ix):
 j,k,l,m=ix;return s.expand(C[j,k]*C[l,m]-C[j,l]*C[k,m]+C[j,m]*C[k,l])
rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)]
assert [s.expand(sum(rad[j]*C[j,5+k]for j in range(5)))for k in range(6)]==[0]*6
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Geometric structure of finite two-support five-dimensional quadric spaces whose restriction to every support plane is four-dimensional.','conclusions':['All such spaces admit the five-coefficient Hankel presentation, with independent consecutive rows, plus a quadric nondegenerate on the support line. This is an exhaustive presentation with redundancy, not an isomorphism classification.','Universal cubic identities give VU0=(S)3, no linear syzygies for U0, and exactly two linear syzygies for U.','The cyclic contraction support necessarily has dimension two and equals the equations of the support line; the unique actual commutator is its exterior square.','A concrete two-simple-point example has all plane intersections one-dimensional and two linear syzygies, but its complete three-dimensional cyclic kernel has H identically zero.'],'exact_checks':['Cubic kernel and all maximal minors of the canonical multiplication pencil.','Hankel commutativity identity and a reusable parameter chart.','Twelve universal cubic identities imply the precise syzygy dimension.','All support-plane intersections, two reduced local rings and syzygy dimension of the example.','Complete cyclic kernel with minors2 and32;all six H zero.'],'limitations':['The vector-bundle and kernel-degree arguments are written mathematical proofs, not formalized in a proof assistant.','The presentation has unresolved coordinate redundancies.','AS regularity in the remaining presentation is not yet classified.','Independent audit, novelty search and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
print('PASS: all-plane-four structural presentation and excluded geometric counterexample')
