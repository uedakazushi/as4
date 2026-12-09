"""Exclude c=2 common symmetric factor; combine with c>=3 classification."""
from pathlib import Path
from itertools import combinations
import json,sympy as s
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_common_factor_complete'
a,b,c,d=Y

def alt(v):return s.Matrix([[0,v[0],v[1]],[-v[0],0,v[2]],[-v[1],-v[2],0]])
def main():
 qs=[a*a,a*b,a*c,a*d];Z=list(map(tensor_quad,qs))+K
 pairs=list(combinations(range(4),2))+[(j,4+k) for j in range(4) for k in range(6)]+[(4+i,4+j) for i,j in combinations(range(6),2)]
 basis=s.Matrix.hstack(*[s.kronecker_product(Z[i],Z[j])-s.kronecker_product(Z[j],Z[i]) for i,j in pairs])
 M=s.Matrix.hstack(*[cyclic(basis[:,j],s.I) for j in range(len(pairs))]);ns=M.nullspace();assert len(ns)==10
 ts=s.symbols('t:10');N=s.Matrix.hstack(*ns);co=(N*s.Matrix(ts)).applyfunc(s.expand);B=s.zeros(10)
 for t,(i,j) in zip(co,pairs):B[i,j]=t;B[j,i]=-t
 u=s.Matrix(ts[:3]);v=s.Matrix(ts[3:6]);r=s.Matrix(ts[6:9]);h=ts[9];J=s.Matrix([[0,0,1],[0,-1,0],[1,0,0]])
 expected=s.BlockMatrix([[s.zeros(1),2*s.I*u.T,u.T,(-v+2*s.I*r).T],[-2*s.I*u,-4*s.I*alt(v)-4*alt(r),-alt(v),-2*s.I*h*J],[-u,-alt(v),alt(r),h*J],[v-2*s.I*r,2*s.I*h*J,-h*J,s.zeros(3)]]).as_explicit()
 assert (B-expected).applyfunc(s.expand)==s.zeros(10)
 P=[1,2,3,7,8,9];Q=[0,4,5,6];pivot=B.extract(P,P);det=s.factor(pivot.det());assert det==-64*h**6
 S=(B.extract(Q,Q)-B.extract(Q,P)*pivot.inv()*B.extract(P,Q)).applyfunc(s.factor)
 assert (S[1:,1:]-2*s.I*alt(v-s.I*r)).applyfunc(s.expand)==s.zeros(3)
 regular={ts[0]:0,ts[1]:0,ts[2]:0,ts[3]:s.I*ts[6],ts[4]:s.I*ts[7],ts[5]:s.I*ts[8]}
 assert S.subs(regular).applyfunc(s.expand)==s.zeros(4)
 assert S.subs({ts[3]:s.I*ts[6],ts[4]:s.I*ts[7],ts[5]:s.I*ts[8]})[0,1:].applyfunc(s.cancel)==2*u.T
 assert B.subs(regular)[:4,:4].applyfunc(s.expand)==s.zeros(4)
 # h=0: last three columns are multiples of the square coordinate.
 zero=B.subs(h,0);assert zero[1:,7:]==s.zeros(9,3)
 # If those columns vanish, the six-dimensional residual has rank <=4 universally.
 boundary={h:0,ts[3]:2*s.I*ts[6],ts[4]:2*s.I*ts[7],ts[5]:2*s.I*ts[8]}
 C=B.subs(boundary)[1:7,1:7];T=s.Matrix([[4,-2*s.I],[-2*s.I,1]])
 assert (C-s.kronecker_product(T,alt(r))).applyfunc(s.expand)==s.zeros(6)
 assert T.det()==8 and alt(r).det()==0
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched',
 'scope':'All scalar Nakayama +/-i AS4 whose symmetric relation projection has a common nonconstant factor.',
 'cyclic_ambient_dimension':45,'cyclic_kernel_dimension':10,'kernel':[list(map(str,n)) for n in ns],
 'coefficient_matrix':[[str(t) for t in row] for row in B.tolist()],
 'h_nonzero_pivot':P,'pivot_determinant':str(det),'Schur_complement':[[str(t) for t in row] for row in S.tolist()],
 'h_nonzero_rank6_forces':'t0=t1=t2=0 and (t3,t4,t5)=i*(t6,t7,t8), hence SS=0',
 'h_zero_rank6_forces':'a^2 belongs to the relation space by the bordered-skew argument in the proof',
 'survivor':'Only the earlier F quantum class per sign; actual commutator dimension3.',
 'limitations':['The primitive symmetric projection cases at c<=2, independent audit and novelty remain open.']}
 (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: full10-dimensional cyclic kernel, exact invertible-pivot Schur identities, all h=0 square-obstruction branches; common-factor part complete')
if __name__=='__main__':main()
