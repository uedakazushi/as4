"""Exclude the entire three-point full-coordinate flag by universal identities."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_three_point_full_coordinate_flag_excluded';rec=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;p,q,r,v0=s.symbols('p q r v0');u=s.symbols('u:4');u1,u2,u3=u[1:];ij=list(combinations(range(11),2));U=[a*a,a*(b+c+d),b*c,b*d+p*a*c,c*d+q*a*b+r*a*c];assert list(map(s.sympify,rec['U']))==U
Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']);assert N.shape==(4,55) and(M*N.T).applyfunc(s.expand)==s.zeros(256,4);assert N[:,rec['kernel_pivot']]==s.eye(4);assert len(rec['constraint_rows'])==len(rec['constraint_cols'])==51
mdet=DomainMatrix.from_Matrix(M[rec['constraint_rows'],rec['constraint_cols']]).convert_to(s.QQ_I.poly_ring(p,q,r)).det().as_expr();assert s.expand(mdet)==-2+2*s.I
B=s.zeros(11)
for coef,(j,k)in zip(N.T*s.Matrix(u),ij):B[j,k]=coef;B[k,j]=-coef
D=s.diag(*([1]*5+[-s.I]*6));C0=(D*B*D).applyfunc(s.expand);assert C0==s.Matrix(rec['C']);f=2*p*p*q*u1+2*p*p*q*u3-2*p*q*q*u2-2*p*q*q*u3+2*p*q*r*u3;sub=s.I*(v0-f);assert s.expand(sub-s.sympify(rec['coordinate_substitution']))==0;assert s.diff(sub,v0)==s.I;C=C0.subs(u[0],sub).applyfunc(s.expand);assert C==s.Matrix(rec['Cr']);print('UNIVERSAL_FULL_KERNEL_PASS: dimension4, constant minors1 and-2+2i',flush=True)
vs=[p,q,r,v0,u1,u2,u3];rr,*_=ring(vs,s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
@lru_cache(None)
def pf(ix):
 if not ix:return rr.one
 return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
indices=[ix for ix in combinations(range(11),8)if pf(ix)];assert len(indices)==120 and[list(ix)for ix in indices]==rec['pf_indices'];P=[pf(ix).primitive()[1]for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];assert P==[rr.from_expr(s.sympify(v))for v in rec['pfaffians']]and H==[rr.from_expr(s.sympify(v))for v in rec['H']]
assert H==[rr.from_expr(h)for h in[p*u1*(u1+u3)*v0,-u2*(q*u2+q*u3-r*u3)*v0,-u3*(p*u1+p*u3-q*u2-q*u3+r*u3)*v0,-u1*u2*v0,u1*u3*v0,-u2*u3*v0]]
targets=[]
for L,hs in[([u1,q,p+r],[1,5]),([u3,q,p],[3]),([u2,q-r,p],[4])]:
 for k in hs:
  targets.extend(rr.from_expr(v)*H[k]**e for v,e in zip(L,[1,2,2]))
targets.extend([H[0]**2,H[2]**2]);W=rec['witness'];assert len(W)==len(P) and all(len(row)==14 for row in W)
for j,target in enumerate(targets):assert sum((z*rr.from_expr(s.sympify(row[j]))for z,row in zip(P,W)),rr.zero)==target
print('UNIVERSAL_ORIGINAL_PFAFFIAN_IDENTITIES_PASS:14',flush=True)
Dinv=s.diag(*([1]*5+[s.I]*6));F0=(Z*Dinv*C*Dinv).applyfunc(s.expand);ranks=[]
for name,sub,pars in[('A',{u1:0,q:0,p:-r},[r,v0,u2,u3]),('B',{u3:0,q:0,p:0},[r,v0,u1,u2]),('C',{u2:0,q:r,p:0},[r,v0,u1,u3])]:
 F=F0.subs(sub,simultaneous=True).applyfunc(s.expand);assert all(s.denom(z)==1 for z in F);T=s.kronecker_product(s.eye(4),F).row_join(s.kronecker_product(F,s.eye(4)));rank=len(DomainMatrix.from_Matrix(T).convert_to(s.QQ_I.frac_field(*pars)).rref()[1]);assert rank==42;ranks.append(rank);print('FULL_SOURCE_ALL_SPECIALIZATIONS_A3_AT_LEAST22',name,flush=True)
# Every graph of the plane projection is reduced by a shear, without division.
al,be,ga,de,ep,ze,t,v,w=s.symbols('al be ga de ep ze t v w');Us=[a*a,a*(b+c+d),b*c+al*a*b+be*a*c,b*d+ga*a*b+de*a*c,c*d+ep*a*b+ze*a*c];Ut=[a*a,a*(b+c+d),b*c+(al+v)*a*b+(be+t)*a*c,b*d+(ga+w-t)*a*b+(de-t)*a*c,c*d+(ep-v)*a*b+(ze+w-v)*a*c];subst={b:b+t*a,c:c+v*a,d:d+w*a};ZS=s.Matrix.hstack(*map(tensor_quad,Ut));ZT=s.Matrix.hstack(*[tensor_quad(s.expand(z.subs(subst,simultaneous=True)))for z in Us]);rows=list(ZS.subs(dict.fromkeys([al,be,ga,de,ep,ze,t,v,w],0)).T.rref()[1]);T=ZS[rows,:].inv()*ZT[rows,:];assert(ZS*T-ZT).applyfunc(s.expand)==s.zeros(16,5)and s.expand(T.det())==1
normal=[s.expand(z.subs({t:-be,v:-al,w:-ga-be},simultaneous=True))for z in Ut];assert normal==[a*a,a*b+a*c+a*d,b*c,b*d+(de+be)*a*c,c*d+(ep+al)*a*b+(ze-ga-be+al)*a*c] or all(s.expand(z-z2)==0 for z,z2 in zip(normal,[a*a,a*(b+c+d),b*c,b*d+(de+be)*a*c,c*d+(ep+al)*a*b+(ze-ga-be+al)*a*c]))
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i c1 finite three-point base, U intersect aV=<a^2,a(b+c+d)> in adapted coordinates.','conclusion':'This entire full-coordinate flag is empty.','universal_kernel':'Four-dimensional over all three graph coefficients; polynomial kernel minor1 and constraint minor-2+2i. No parameter exceptions.','pfaffian_count':120,'identity_count':14,'boundary_obstruction':'All nonzero cubic charts lie in three polynomial families whose full-source degree3 relation matrices have rank42 over their rational function fields; all specializations have A3>=22>20.','limitations':['The three flags with a^2 not in U and finite supports of size2 or1 remain, as do c0 and other global strata.','Independent audit and novelty search remain pending.']};(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: three-point full-coordinate flag excluded for all parameters')
