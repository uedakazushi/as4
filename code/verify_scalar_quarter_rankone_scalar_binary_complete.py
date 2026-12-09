"""All scalar-binary rankone projections:one AS4 family,full isomorphisms and Aut."""
import json
from pathlib import Path
from itertools import product
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS,LEFT
from scalar_quarter_fixed_projection_cas import necessary_chart
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from apolar_native_quadratic_filtration import certify,NonUnitPivotError
from verify_cy_three_commutators_reduction import tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_rankone_scalar_binary_complete';a,b,c,d=Y;quadrics=[a*a,b*b,a*c,b*d,a*d-b*c,c*d]
old=[a*b,a*d,b*b-a*a,b*c,b*d-a*c,c*c+d*d];sub={a:(a+b)/2,b:(a-b)/(2*s.I),c:(c+d)/2,d:(c-d)/(2*s.I)};oldcols=s.Matrix.hstack(*[tensor_quad(s.expand(Q.subs(sub,simultaneous=True))) for Q in old]);newcols=s.Matrix.hstack(*map(tensor_quad,quadrics));assert oldcols.rank()==newcols.rank()==oldcols.row_join(newcols).rank()==6
D=reconstruct(quadrics);v=D['symbols'];assert D['kernel'].cols==12;forced=[1,3,4,7,8,9];targets=[v[j] for j in forced]+[v[6]*v[10]-v[2]*v[11],v[5]*v[10]**2-v[0]*v[11]**2,v[2]**2*v[5]-v[0]*v[6]**2,D['SS_Pfaffian']-2*v[0]*v[6]*v[11]]
necessity=necessary_chart(D,{},targets,'full_rank6_necessary',SLUG,'SCALAR_BINARY_FULL_QQ_NECESSITY_PASS',timeout=60)
def Cmatrix(values):
 C=s.zeros(12)
 for co,(j,k) in zip(D['kernel']*s.Matrix(values),PAIRS):C[j,k]=co;C[k,j]=-co
 return C
Cfull=Cmatrix(v);q=s.Symbol('q',real=True,nonzero=True);values={0:1,2:1,5:1/q**2,6:1/q,10:q,11:1};C=Cmatrix([values.get(j,0) for j in range(12)]);assert s.cancel(D['SS_Pfaffian'].subs(dict(zip(v,[values.get(j,0) for j in range(12)])),simultaneous=True)-2/q)==0
R=(D['frame']*C[:,:6]*C[:6,:6].inv()).applyfunc(s.cancel);W=(D['frame']*C*D['frame'].T).applyfunc(s.expand);assert (W-R*C[:6,:6]*R.T).applyfunc(s.cancel)==s.zeros(16);ww=s.Matrix(list(W));assert (ww+s.I*ww[LEFT,:]).applyfunc(s.expand)==s.zeros(256,1)
flip=s.zeros(16)
for i,j in product(range(4),repeat=2):flip[4*i+j,4*j+i]=1
sym=(s.eye(16)+flip)/2;frame=D['frame'];symframe=frame[:,:6];rows=list(symframe.T.rref()[1]);L=symframe[rows,:].inv()*sym[rows,:];assert (L*R-s.eye(6)).applyfunc(s.cancel)==s.zeros(6)
relations=[{0:1,11:s.I*q/2,14:-s.I*q/2},{5:1,11:-s.I*q*q/2,14:s.I*q*q/2},{8:1,7:s.I/q},{13:1,2:s.I*q},{3:1,6:-1,12:s.I,9:-s.I,2:1,7:1/q},{11:1,14:1,1:2*s.I/q,4:-2*s.I/q}];simple=s.zeros(16,6)
for j,rel in enumerate(relations):
 for i,co in rel.items():simple[i,j]=co
assert (simple-R*L*simple).applyfunc(s.cancel)==s.zeros(16,6);assert s.cancel((L*simple).det()-4*(1+s.I))==0
# All projective base charts,including the reduced scheme structure.
for axis in Y:
 vs=[x for x in Y if x!=axis];actual=list(s.groebner([Q.subs(axis,1) for Q in quadrics],*vs));expected=list(s.groebner([a,b,d] if axis==c else [a,b,c] if axis==d else [1],*vs));assert actual==expected
# Full geometric normalizer:two axes inS,twopointsforceallblocksmonomial.
def mod(Q):
 p=s.Poly(s.expand(Q),*Y);return s.Matrix([p.coeff_monomial(a*b),p.coeff_monomial(a*d)+p.coeff_monomial(b*c),p.coeff_monomial(c*c),p.coeff_monomial(d*d)])
A,B,Cc,Dd,ell,mm,nn,oo=s.symbols('A B C D l m n o',nonzero=True)
assert mod((A*a)*(Cc*c+ell*a+mm*b))[0]==A*mm
assert mod((B*b)*(Dd*d+nn*a+oo*b))[0]==B*nn
assert mod((A*a)*(Dd*d+oo*b)-(B*b)*(Cc*c+ell*a))==s.Matrix([A*oo-B*ell,A*Dd-B*Cc,0,0])
assert mod((Cc*c+ell*a)*(Dd*d+oo*b))==s.Matrix([ell*oo,Cc*oo+Dd*ell,0,0])
assert s.cancel((Cc*oo+Dd*ell).subs({Dd:B*Cc/A,ell:A*oo/B},simultaneous=True)-2*Cc*oo)==0
assert mod((A*b)*(Cc*c+ell*a+mm*b))[1]==A*Cc
assert mod((A*a)*(Dd*d+ell*a+mm*b))[1]==A*Dd
# Exact torus/reflection action on the entire original cyclic kernel.
mu=s.Symbol('mu',nonzero=True);T=s.diag(A,B,mu*A,mu*B);J=s.Matrix([[0,1,0,0],[1,0,0,0],[0,0,0,1],[0,0,1,0]]);fr=list(frame.T.rref()[1]);left=frame[fr,:].inv();actions={}
for name,G in [('torus',T),('reflection',J)]:
 image=s.kronecker_product(G,G)*frame;H=(left*image[fr,:]).applyfunc(s.expand);assert image==frame*H;CC=(H*Cfull*H.T).applyfunc(s.expand);new=[CC[PAIRS[j][0],PAIRS[j][1]] for j in D['free_rows']];assert (CC-Cfull.subs(dict(zip(v,new)),simultaneous=True)).applyfunc(s.expand)==s.zeros(12);actions[name]=new
assert actions['reflection'][0]==v[5] and actions['reflection'][2]==-v[6] and actions['reflection'][6]==-v[2] and actions['reflection'][11]==v[10]
# v0,v2,v11 can all be normalized1 by the torus:character matrix determinant8.
weights=s.Matrix([[4,0,1],[3,1,1],[1,3,3]]);assert weights.det()==8
for name,new in actions.items():
 invariant=s.cancel(new[2]**3/(new[0]**2*new[6])-v[2]**3/(v[0]**2*v[6]))
 if name=='torus':assert invariant==0
 else:
  assert s.cancel(invariant.subs({v[5]:v[0]*v[6]**2/v[2]**2,v[10]:v[2]*v[11]/v[6]},simultaneous=True))==0
Sq=s.diag(1,-1/q,s.I,-s.I/q)*J;image=s.kronecker_product(Sq,Sq)*frame;HH=(left*image[fr,:]).applyfunc(s.cancel);assert image==frame*HH
assert (HH*C*HH.T-s.I*C/q**2).applyfunc(s.cancel)==s.zeros(12);Fsign=s.diag(1,1,-1,-1);assert Sq**2==-Fsign/q and Sq**4==s.eye(4)/q**2
# Uniform Koszul filtration of the finite apolar algebra,without additional q-exceptions.
K=GaussianMultivariateFunctionField(q);F=NativeQuadraticFunctionField(K,K.zero);allowed=K(q).real

def polynomial_unit(pp):
 assert pp
 while pp.total_degree()>0:
  common=pp.gcd(allowed)
  if common.total_degree()==0:raise NonUnitPivotError(('Unexpectedfactor',str(pp)))
  pp=pp//common

def unit(co):polynomial_unit(co.den);polynomial_unit(co.real*co.real+co.imag*co.imag)
prime=73;ii=27

def modpoly(pp):return sum(int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)*pow(2,mon[0],prime) for mon,co in pp.to_dict().items())%prime

def sample(co):
 assert not co.b;x=co.a;return (modpoly(x.real)+ii*modpoly(x.imag))*pow(modpoly(x.den),-1,prime)%prime
points=[[F(int(i==j)) for i in range(4)] for j in range(4)];table={4:(0,2,4),6:(4,1,12),7:(6,0,11),8:(0,3,8),9:(8,0,12),11:(9,1,7),12:(4,3,9),15:(7,3,15)};spaces={0:[]}|{mask:[points[j] for j in range(4) if mask>>j&1] for mask in table}
fil=certify(list(W),F,sample,prime,spaces,points,table,15,unit_callback=unit,unit_pivot_search=True);norms=fil.pop('pivot_norms');factors=set()
for co in norms:
 for pp in [co.real*co.real+co.imag*co.imag,co.den]:
  for factor,multiplicity in pp.factor()[1]:factors.add(str(factor))
assert factors=={'q'}
report={'status':'PASS','scope':'ENTIRE scalar +/-i,c0 S0 projection orbitU0+<c²+d²>,equivalentlyU=<a²,b²,ac,bd,ad-bc,cd>.','parameters':'q in k*,allvalues,noextraexceptions.','full_isomorphisms':'S_q isomorphic S_qprime iff qprime=q;signedNakscalarsdifferent.',
 'relations':['a²+(iq/2)(cd-dc)','b²-(iq²/2)(cd-dc)','ca+(i/q)bd','db+iq ac','ad-bc+i da-i cb+ac+q^-1 bd','cd+dc+(2i/q)(ab-ba)'],
 'full_Aut':'Allmatrices s*Sq^j,s!=0,j0..3, Sq=diag(1,-1/q,i,-i/q)*J(a<->b,c<->d). Sq²=-q^-1diag(1,1,-1,-1),Sq⁴=q^-2I. Hence Gm×C4,exactly4components,allq.',
 'full_necessity':necessity,'unit_parameter_argument':'PS=2v0v6v11forcesv0,v6,v11unit;v5v10²=v0v11²forcesv5/v10unit;v6v10=v2v11forcesv2unit. FullcandidatefourunitsA=v0,B=v6,C=v11,D=v2,v10=DC/B,v5=AB²/D². Toruscharacterdet8normalizesA=D=C1;q=D³/(A²B),Jpreservesq.',
 'filtration':fil,'all_pivot_norm_factors':sorted(factors),'verified_norm_count':len(norms),'regularity_argument':'All14641apolarflatranksandall8idealcolonsverifieduniformlyinQQ(i)[q,q^-1];twistedcyclicapolaralgebraisFrobenius;Koszulfiltrationmakesitquadratic/Koszul,dualoriginalrelationsgiveAS4/HS4. No globalPBW/domain/noetherianhypothesis.',
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['OnlywholeS0projectionorbit;D0/D1/J0/J1 andotherpencils/onepoint/fatdouble/empty/globalclassification/auditsremainopen.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS ENTIRE_S0_ALLq_AS4_FULLq_ISO_AND_GmC4_AUT',flush=True)
