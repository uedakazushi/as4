"""Exclude reduced three-point bases with transverse coordinate flag ac,ad."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_three_reduced_points_coordinate_flag_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;t,u,w=s.symbols('t u w');ij=list(combinations(range(11),2));D=s.diag(*([1]*5+[-s.I]*6))
def kernel(rec,U,pars,n,md,kd):
 assert list(map(s.sympify,rec['U']))==U;Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(N[:,rec['kernel_pivot']].det()-kd)==0;dom=s.QQ_I.poly_ring(*pars)if pars else s.QQ_I;assert len(rec['constraint_rows'])==len(rec['constraint_cols'])==55-n;det=dom.to_sympy(DomainMatrix.from_Matrix(M[rec['constraint_rows'],rec['constraint_cols']]).convert_to(dom).det());assert s.expand(det-md)==0;z=s.symbols('z:'+str(n));B=s.zeros(11)
 for co,(j,k)in zip(N.T*s.Matrix(z),ij):B[j,k]=co;B[k,j]=-co
 C=(D*B*D).applyfunc(s.expand);assert C==s.Matrix(rec['C']);return C,z
rec=proof['open'];U=[a*c,a*d,b*c+t*a*a+u*a*b,b*d+a*a+w*a*b,c*d+a*b];C0,z=kernel(rec,U,[t,u,w],4,(-1-s.I)*(t*w-u)**3,-256*s.I);A=s.Matrix(rec['coordinate_matrix']);assert s.expand(A.det())==-256;assert[C0[j,k]for j,k in rec['selected_coordinates']]==list(A*s.Matrix(z));vs=s.symbols('v:4');C=C0.subs(dict(zip(z,A.inv()*s.Matrix(vs))),simultaneous=True).applyfunc(s.cancel);assert C==s.Matrix(rec['Cr']);rr,*_=ring([t,u,w,*vs],s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
@lru_cache(None)
def pf(ix):
 if not ix:return rr.one
 return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
indices=[ix for ix in combinations(range(11),8)if pf(ix)];assert len(indices)==66 and[list(ix)for ix in indices]==rec['pf_indices'];P=[pf(ix).primitive()[1]for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];assert P==[rr.from_expr(s.sympify(v))for v in rec['pfaffians']]and H==[rr.from_expr(s.sympify(v))for v in rec['H']];assert all(H[j]==0 for j in[0,3,4,5]);W=rec['witness'];assert len(W)==66 and all(len(row)==2 for row in W)
for j,target in enumerate([H[1]**2,H[2]**2]):assert sum((p*rr.from_expr(s.sympify(row[j]))for p,row in zip(P,W)),rr.zero)==target
print('OPEN_DELTA_NONZERO_EXCLUDED: full kernel and2 universal memberships',flush=True)
for rec,U,pars,md,kd in[(proof['boundary'][0],[a*c,a*d,b*c+t*a*a+t*w*a*b,b*d+a*a+w*a*b,c*d+a*b],[t,w],t*t/4,t*t*(4+4*s.I)),(proof['boundary'][1],[a*c,a*d,b*c,b*d+a*a,c*d+a*b],[],-s.Rational(1,4),1),(proof['boundary'][2],[a*c,a*d,b*c,b*d+a*a+a*b,c*d+a*b],[],-s.Rational(1,4),1024)]:
 C,z=kernel(rec,U,pars,5,md,kd)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C[j,k]*C[l,m]-C[j,l]*C[k,m]+C[j,m]*C[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];assert all(s.expand(sum(rad[j]*C[j,5+k]for j in range(5)))==0 for k in range(6));print('FULL_BOUNDARY_KERNEL_H_ZERO',rec['name'],flush=True)
# The one permitted shear and the full diagonal action on all six coefficients.
t,v,x,u,w,y,z=s.symbols('t v x u w y z');U=[a*c,a*d,b*c+t*a*a+u*a*b,b*d+v*a*a+w*a*b,c*d+x*a*a+y*a*b];U2=[a*c,a*d,b*c+(t+u*z)*a*a+u*a*b,b*d+(v+w*z)*a*a+w*a*b,c*d+(x+y*z)*a*a+y*a*b];Z2=s.Matrix.hstack(*map(tensor_quad,U2));ZT=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(b,b+z*a)))for q in U]);rows=list(Z2.subs(dict.fromkeys([t,v,x,u,w,y,z],0)).T.rref()[1]);T=Z2[rows,:].inv()*ZT[rows,:];assert(Z2*T-ZT).applyfunc(s.expand)==s.zeros(16,5)and s.expand(T.det())==1
A,B,Cd,Dd=s.symbols('A B Cd Dd',nonzero=True);newco=[t*A*A/(B*Cd),u*A/Cd,v*A*A/(B*Dd),w*A/Dd,x*A*A/(Cd*Dd),y*A*B/(Cd*Dd)];Un=[a*c,a*d,b*c+newco[0]*a*a+newco[1]*a*b,b*d+newco[2]*a*a+newco[3]*a*b,c*d+newco[4]*a*a+newco[5]*a*b];GT=s.kronecker_product(s.diag(A,B,Cd,Dd),s.diag(A,B,Cd,Dd))*s.Matrix.hstack(*map(tensor_quad,U));assert(GT-s.Matrix.hstack(*map(tensor_quad,Un))*s.diag(A*Cd,A*Dd,B*Cd,B*Dd,Cd*Dd)).applyfunc(s.expand)==s.zeros(16,5)
# Once x=0 and y,v nonzero, A=B=1,D=v,C=y/v sends both y and v to1.
assert s.cancel(newco[2].subs({A:1,B:1,Dd:v,Cd:y/v},simultaneous=True))==1;assert s.cancel(newco[5].subs({A:1,B:1,Dd:v,Cd:y/v},simultaneous=True))==1
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i c1, base scheme exactly three reduced points b,c,d in a=0, and U intersect aV=<ac,ad>.','conclusion':'This reduced coordinate-flag stratum is empty.','coverage':'All six graph coefficients reduce to U=(ac,ad,bc+t a^2+u ab,bd+a^2+w ab,cd+ab); Delta=tw-u nonzero, Delta=0 t nonzero, and two t=0 boundary representatives are covered.','identity_count':2,'kernel_dimensions':[4,5,5,5],'limitations':['Nonreduced three-point coordinate flags and the other two square-free flags remain unresolved here.','Independent audit, novelty search, and the global classification remain pending.']};(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: reduced three-point coordinate flag excluded')
