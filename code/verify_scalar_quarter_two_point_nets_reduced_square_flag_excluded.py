"""Three plane nets and complete exclusion of the first reduced square flag."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_nets_reduced_square_flag_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;r,p,q,t=s.symbols('r p q t');ij=list(combinations(range(11),2));D=s.diag(*([1]*5+[-s.I]*6))
def model(rr,pp,qq,tt):return[a*a,a*(b+c+rr*d),b*d,c*d+pp*a*c,b*c+d*d+qq*a*c+tt*a*d]
def detpoly(M,pars):
 dom=s.QQ_I.poly_ring(*pars);return dom.to_sympy(DomainMatrix.from_Matrix(M.applyfunc(s.expand)).convert_to(dom).det())
def blockminor(M,rec,pars,point,expected):
 rows,cols=rec['constraint_rows'],rec['constraint_cols'];assert len(rows)==len(cols);B=M[rows,cols];B0=B.subs(point).applyfunc(s.expand);T=(B0.inv()*B).applyfunc(s.expand);value=detpoly(B0,pars)
 for ix in T.strongly_connected_components():value*=detpoly(T[ix,ix],pars)
 assert s.expand(value-expected)==0;return s.expand(value)
models=[('n1',model(r,p,q,t),[r,p,q,t],1,r),('n1_pzero',model(r,0,q,t),[r,q,t],2,r*r),('n1_rzero',model(0,p,q,t),[p,q,t],3,1),('n1_rpzero',model(0,0,q,t),[q,t],5,32)]
for rec,(name,U,pars,n,kdet)in zip(proof['families'],models):
 assert rec['name']==name and all(s.expand(s.sympify(v)-w)==0 for v,w in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0
 if name=='n1':assert len(rec['constraint_cols'])==54;blockminor(M,rec,pars,{r:3,p:1,q:2,t:4},-512*s.I*p*r**4)
 elif name=='n1_pzero':assert len(rec['patches'][0]['constraint_cols'])==53;blockminor(M,rec['patches'][0],pars,{r:1,q:0,t:0},(-64-64*s.I)*r**4)
 elif name=='n1_rzero':
  assert all(len(z['constraint_cols'])==52 for z in rec['patches']);m1=blockminor(M,rec['patches'][0],pars,{p:1,q:0,t:0},-32*p**3*(p+t));m2=blockminor(M,rec['patches'][1],pars,{p:1,q:0,t:-1},(32-32*s.I)*p**3*t);assert s.expand(-m1/32-m2/(32-32*s.I)-p**4)==0
 else:assert len(rec['patches'][0]['constraint_cols'])==50;blockminor(M,rec['patches'][0],pars,{q:0,t:0},-2-2*s.I)
 z=s.symbols('z:'+str(n));B=s.zeros(11)
 for value,(j,k)in zip(N.T*s.Matrix(z),ij):B[j,k]=value;B[k,j]=-value
 C=(D*B*D).applyfunc(s.expand);assert C==s.Matrix(rec['C']).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C[j,k]*C[l,m]-C[j,l]*C[k,m]+C[j,m]*C[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];assert all(s.expand(sum(rad[j]*C[j,5+k]for j in range(5)))==0 for k in range(6));print('FULL_KERNEL_AND_IDENTICAL_H_ZERO_PASS',name,n,flush=True)
# Six original graph coefficients and all three shears, with no parameter divisions.
p0,q0,s0,t0,v0,w0,vb,vc,vd=s.symbols('p0 q0 s0 t0 v0 w0 vb vc vd');W=[a*a,a*(b+c+r*d)];U=W+[b*d+p0*a*c+q0*a*d,c*d+s0*a*c+t0*a*d,b*c+d*d+v0*a*c+w0*a*d];V=W+[b*d+(p0-vd)*a*c+(q0+vb-r*vd)*a*d,c*d+(s0+vd)*a*c+(t0+vc)*a*d,b*c+d*d+(v0+vb-vc)*a*c+(w0+2*vd-r*vc)*a*d];ga={b:b+vb*a,c:c+vc*a,d:d+vd*a};ZS=s.Matrix.hstack(*map(tensor_quad,V));ZT=s.Matrix.hstack(*[tensor_quad(s.expand(v.subs(ga,simultaneous=True)))for v in U]);rows=list(ZS.subs(dict.fromkeys([r,p0,q0,s0,t0,v0,w0,vb,vc,vd],0)).T.rref()[1]);T=ZS[rows,:].inv()*ZT[rows,:];assert(ZS*T-ZT).applyfunc(s.expand)==s.zeros(16,5)and s.expand(T.det())==1
normal={vd:p0,vb:-q0+r*p0,vc:-t0};V0=[s.expand(v.subs(normal,simultaneous=True))for v in V];expected=model(r,s0+p0,v0-q0+r*p0+t0,w0+2*p0+r*t0);assert all(s.expand(v-w)==0 for v,w in zip(V0,expected));print('ALL_SIX_GRAPH_COEFFICIENTS_NORMALIZED_PASS',flush=True)
# The full action on nets through two fixed points, including its annihilator action.
BB,CC,DD=s.symbols('BB CC DD',nonzero=True);XX,YY,R,S,T0,U0=s.symbols('XX YY R S T0 U0');basis=[b*c,b*d,c*d,d*d];g={b:BB*b+XX*d,c:CC*c+YY*d,d:DD*d};A=s.Matrix([[s.Poly(v.subs(g,simultaneous=True),b,c,d).coeff_monomial(mon)for v in basis]for mon in basis]);hp=s.Matrix([[R/(BB*CC)-YY*S/(BB*CC*DD)-XX*T0/(BB*CC*DD)+XX*YY*U0/(BB*CC*DD**2),S/(BB*DD)-XX*U0/(BB*DD**2),T0/(CC*DD)-YY*U0/(CC*DD**2),U0/DD**2]]);assert(hp*A-s.Matrix([[R,S,T0,U0]])).applyfunc(s.cancel)==s.zeros(1,4);assert s.factor(A.det())==BB**2*CC**2*DD**4
hs=hp.subs({BB:1,CC:1,DD:1});assert(hs.subs({XX:S/U0,YY:T0/U0},simultaneous=True)-s.Matrix([[R-S*T0/U0,0,0,U0]])).applyfunc(s.cancel)==s.zeros(1,4)
nets=[[b*d,c*d,b*c+d*d],[b*c,d*(b-c),d*d],[b*c,c*d,d*d]]
for net in nets:
 for point in[(1,0,0),(0,1,0)]:assert all(v.subs(dict(zip([b,c,d],point)))==0 for v in net)
 assert s.groebner([v.subs(d,1)for v in net],b,c).contains(s.Integer(1))
assert s.groebner([v.subs(b,1)for v in nets[0]],c,d).contains(c)and s.groebner([v.subs(b,1)for v in nets[0]],c,d).contains(d)
assert s.groebner([v.subs(b,1)for v in nets[1]],c,d).contains(c)and s.groebner([v.subs(b,1)for v in nets[1]],c,d).contains(d)
assert s.groebner([v.subs(b,1)for v in nets[2]],c,d).contains(c)and s.groebner([v.subs(b,1)for v in nets[2]],c,d).contains(d*d)
print('THREE_NETS_AND_FULL_ANNIHILATOR_ACTION_PASS',flush=True)
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1 finite exactly two-point support with plane-intersection dimension2. Classifies all plane nets; excludes the N1 square-containing flag whose second linear factor is nonzero at both points.','plane_nets':['N1=<bd,cd,bc+d^2>','N2=<bc,d(b-c),d^2>','N3=<bc,cd,d^2>'],'exclusion':'All four parameters of (a^2,a(b+c+r*d),bd,cd+p*ac,bc+d^2+q*ac+t*ad) are excluded.','full_kernel_dimensions':[1,2,3,5],'coverage':'r*p nonzero; p=0,r nonzero; r=0,p nonzero with paired-minor identity; r=p=0 with constant minor. All q,t included.','limitations':['Independent audit and novelty search remain pending.','Other square flags, flags without a^2, plane-intersection dimension1, one-point support,c0,and other spectra remain incomplete.']};(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: three two-point nets and full first reduced square flag exclusion')
