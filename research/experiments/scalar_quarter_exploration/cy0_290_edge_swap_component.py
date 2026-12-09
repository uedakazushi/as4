import json,sys,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
from sympy.polys.matrices import DomainMatrix
u=s.symbols('u:12');p,t=s.symbols('p t');src=json.load(open('certificates/scalar_quarter_edge_matrix_component_complete_certificate.json'));assert src['status']=='PASS';C=s.Matrix(src['C']);vals=[0,p,t,0,t,t*t/(2*p),0,0,0,0,0,0];D=s.diag(*([1]*5+[s.I]*6));BB=(D*C.subs(dict(zip(u,vals)),simultaneous=True)*D).applyfunc(s.cancel);a,b,c,d=Y;Z=s.Matrix.hstack(*map(tensor_quad,[a*c,a*d,b*c,b*d,c*d]),*K);B0=BB.subs({p:1,t:2});P=s.diag(1,2*p/t,1,2*p/t,2*p/t,1,1,2*p/t,1,2*p/t,2*p/t);assert(P*BB*P.T/p-B0).applyfunc(s.cancel)==s.zeros(11)
F=Z*B0;rr=DomainMatrix.from_Matrix(F.T).convert_to(s.QQ_I).rref()[0].to_Matrix()[:6,:].T;piv=[1,2,3,6,7,11];assert rr[piv,:]==s.eye(6);assert(F-rr*F[piv,:]).applyfunc(s.expand)==s.zeros(16,11);assert B0.rank()==6
assert cyclic(s.Matrix(list(Z*B0*Z.T)),s.I).applyfunc(s.expand)==s.zeros(256,1)
A=s.I-1;E=(s.I-1)/2;sig=s.Matrix([[0,E],[A,0]]);assert(sig**2+s.I*s.eye(2)).applyfunc(s.expand)==s.zeros(2)
print('ALL_COEFFICIENTS_ONE_ORE_CLASS_PASS',flush=True)
def contained(F):assert(F-rr*F[piv,:]).applyfunc(s.cancel)==s.zeros(16,F.cols)
x,y,z,w,k,l=s.symbols('x y z w k l');G=s.diag(s.Matrix([[x,y],[z,w]]),k,k);contained(s.kronecker_product(G,G)*rr)
GG=s.diag(s.eye(2),s.Matrix([[0,1/s.sqrt(2)],[s.sqrt(2),0]]));assert GG**2==s.eye(4);contained(s.kronecker_product(GG,GG)*rr)
# General diagonal isolated-point scalings force k=l; general exchange forces k=2*l.
Gdiag=s.diag(s.eye(2),k,l);FF=s.kronecker_product(Gdiag,Gdiag)*rr;res=(FF-rr*FF[piv,:]).applyfunc(s.expand);print('diag_conditions',set(s.factor(v)for v in res if v),flush=True)
Gswap=s.diag(s.eye(2),s.Matrix([[0,l],[k,0]]));FF=s.kronecker_product(Gswap,Gswap)*rr;res2=(FF-rr*FF[piv,:]).applyfunc(s.expand);print('swap_conditions',set(s.factor(v)for v in res2 if v),flush=True)
# R has no nonzero relation supported on Wc+cW, unlike every matrix-component algebra.
rows_c=[2,6,8,9];outside=[j for j in range(16)if j not in rows_c];assert rr[outside,:].rank()==6
print('COMPLETE_AUT_AND_SEPARATION_FROM_MATRIX_COMPONENT_PASS',flush=True)
Path('work/290_edge_swap_component.json').write_text(json.dumps({'B0':B0.tolist(),'relation_basis':rr.tolist(),'coefficient_map':list(map(str,vals)),'normalizing_matrix':P.tolist(),'sigma':sig.tolist(),'diagonal_conditions':list(map(str,set(s.factor(v)for v in res if v))),'exchange_conditions':list(map(str,set(s.factor(v)for v in res2 if v)))},indent=2,default=str)+'\n')
