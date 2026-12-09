"""Uniform AS4 existence of two cycle families via two reversible twists and a commutative CI dual."""
from pathlib import Path
from itertools import combinations
import json,sympy as s
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_quarter_three_commutators_complete import pf
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_cycle_regular_families'
x=s.Symbol('x');t=s.symbols('t:7');a,b,c,d=Y

def monomial_nonzero(p):
 p=s.cancel(p);n,den=s.fraction(p)
 return p!=0 and len(s.Poly(n,x).terms())==1 and len(s.Poly(den,x).terms())==1

def main():
 source=json.loads((ROOT/'certificates/scalar_quarter_four_point_projection_kernels_certificate.json').read_text());assert source['status']=='PASS'
 B=s.Matrix(next(r['B']for r in source['all10_support_charts']if r['case']=='cycle'));B=B.subs({t[2]:(2*x-1)*t[2],t[5]:x*t[5],t[6]:x*t[6]},simultaneous=True).applyfunc(s.cancel);assert all(not s.denom(e).free_symbols for e in B)
 qs=[a*c,a*d-x*a*b,b*c-a*b,b*d,c*d-a*b];Q=s.Matrix.hstack(*map(tensor_quad,qs));Z=Q.row_join(s.Matrix.hstack(*K));J=s.diag(1,-1,1,-1);rows=(0,5,10,1,3,6);out=[]
 for v in t:
  assert cyclic(s.Matrix(list(Z*B.diff(v)*Z.T)),s.I).applyfunc(s.expand)==s.zeros(256,1)
 recover=[B[0,1]/4,B[0,2]/4,-B[1,2]/4,B[1,4]/4,B[2,3]/4,-B[2,4]/(4*x),B[1,3]/4]
 assert list(map(s.cancel,recover))==list(t)
 for ep in[1,-1]:
  G=s.Matrix([ep*s.I*x*c,d,ep*s.I*a,x*b]).jacobian(Y).T;assert G**4==x*x*s.eye(4)
  C=s.Matrix.hstack(*map(tensor_quad,[a*a-d*d,b*b+ep*d*d/x,c*c-ep*d*d/x,2*a*b-2*c*d,2*a*d-2*c*d,2*b*c-2*c*d/x]));assert C[rows,:].det()!=0
  RP=s.kronecker_product(s.eye(4),J)*C;R=s.kronecker_product(s.eye(4),G.inv())*RP
  for auto in[J,G]:
   target=s.kronecker_product(auto,auto)*RP;T=RP[rows,:].inv()*target[rows,:];assert (RP*T-target).applyfunc(s.cancel)==s.zeros(16,6)
  dual=[a*c,b*d,a*b+a*d+b*c/x+c*d,a*a-ep*b*b/x+ep*c*c/x+d*d];N=s.Matrix.hstack(*map(tensor_quad,dual));assert (C.T*N).applyfunc(s.cancel)==s.zeros(6,4)and N.rank()==4
  # On ac=bd=0, the four coordinate planes each reduce the cross quadric to a nonzero product.
  planes=[(a,b),(a,d),(c,b),(c,d)];plane_checks=[]
  for u,v in planes:
   sub={z:0 for z in Y if z not in[u,v]};cross=s.expand(dual[2].subs(sub));diag=s.expand(dual[3].subs(sub));coef=s.cancel(cross/(u*v));cu=diag.coeff(u,2);cv=diag.coeff(v,2);assert all(monomial_nonzero(z)for z in[coef,cu,cv]);plane_checks.append({'coordinates':[str(u),str(v)],'cross_coefficient':str(coef),'nonzero_diagonal_coefficients':[str(cu),str(cv)]})
  BB=B.subs(dict(zip(t,[1,ep*x,0,0,-ep*x,0,1]))).applyfunc(s.expand);F=Z*BB*Z.T;w=s.Matrix(list(F));assert cyclic(w,s.I).applyfunc(s.expand)==s.zeros(256,1)
  image=Z*BB;back=s.kronecker_product(s.eye(4),J*G)*image;coords=C[rows,:].inv()*back[rows,:];assert (C*coords-back).applyfunc(s.cancel)==s.zeros(16,11)
  selected=[];gcd=s.S.Zero
  for ix in combinations(range(11),6):
   p=s.factor(pf(BB.extract(ix,ix)))
   if p:
    selected.append({'indices':ix,'pfaffian':str(p)});gcd=s.gcd(gcd,p)
    if monomial_nonzero(gcd):break
  assert monomial_nonzero(gcd)
  flip=s.Matrix(16,16,lambda i,j:int(i//4==j%4 and i%4==j//4));SR=((R+flip*R)/2).applyfunc(s.cancel);qrows=Q.T.rref()[1];coef=Q[qrows,:].inv()*SR[qrows,:];assert (Q*coef-SR).applyfunc(s.cancel)==s.zeros(16,6)
  sym_min=[s.factor(coef[:,ix].det())for ix in combinations(range(6),5)];sym_gcd=s.gcd_list(sym_min);assert monomial_nonzero(sym_gcd)
  action=s.kronecker_product(G,G,G,G)*w;assert (action+s.I*x*x*w).applyfunc(s.expand)==s.zeros(256,1)
  wp=s.kronecker_product(s.eye(4),G,G**2,G**3)*w;assert cyclic(wp,1).applyfunc(s.expand)==s.zeros(256,1)
  out.append({'epsilon':ep,'G_columns':G.tolist(),'G_fourth_power':'x^2 I','top_G_eigenvalue':'-I*x^2','polynomial_B':BB.tolist(),'original_six_relations':R.tolist(),'first_twist_relations':RP.tolist(),'symmetric_clifford_relations':C.tolist(),'commutative_dual_quadrics':list(map(str,dual)),'four_plane_no_common_point_checks':plane_checks,'selected_rank6_pfaffians':selected,'pfaffian_gcd':str(gcd),'symmetric_projection_5_minors':list(map(str,sym_min)),'symmetric_minor_gcd':str(sym_gcd),'first_twist_cyclic_scalar':1})
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'For every x!=0 and epsilon=+/-1, explicit scalar+i AS4 families with c1 and cycle projection; scalar-i by coefficient conjugation.','families':out,'regularity_proof':'Two automorphism twists identify these algebras with quadratic duals of commutative four-quadric complete intersections. The four coordinate-plane checks prove height4 for all nonzero x.','limitations':['This establishes existence/regularity, not full cycle coefficient coverage or ordinary algebra isomorphism classes.','The two signs and different parameter values have not yet been separated up to ordinary isomorphism.','All other unresolved strata, independent audit and novelty search remain.']}
 (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2,default=str)+'\n');print('PASS: both signs, all x!=0, two invertible automorphism twists, commutative CI dual, scalar+i top, exact c1 and full cycle projection; ordinary isomorphism/coverage pending.')
if __name__=='__main__':main()
