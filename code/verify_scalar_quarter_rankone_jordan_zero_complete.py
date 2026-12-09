"""Entire J0 rank-one projection: all fibers, full isomorphisms and Aut."""
import json
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS,LEFT
from scalar_quarter_fixed_projection_cas import necessary_chart
from verify_cy_three_commutators_reduction import tensor_quad
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from apolar_native_quadratic_filtration import certify,NonUnitPivotError
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_rankone_jordan_zero_complete'
a,b,c,d=Y;D=reconstruct([a*a,b*b,a*c-a*d,a*c-b*c,-b*d,c*d]);v=D['symbols'];A,B,Cc,E,Ff,Gg=[v[j] for j in [0,1,5,6,10,11]];LL=A*B+A*Cc+B*Cc
targets=[v[j] for j in [2,3,4,7,8,9]]+[Cc*Ff-B*Gg,A*B*E-Cc*LL,D['SS_Pfaffian']-2*Gg*LL]
necessity=necessary_chart(D,{},targets,'full_rank6_necessary',SLUG,'JORDAN_ZERO_FULL_QQ_NECESSITY_PASS',timeout=90)
p,q=s.symbols('p q',real=True);L=p+q+p*q
val={0:1,1:p,5:q,6:q*L/p,10:p/q,11:1};C=s.zeros(12)
for co,(j,k) in zip(D['kernel']*s.Matrix([val.get(j,0) for j in range(12)]),PAIRS):C[j,k]=co;C[k,j]=-co
W=(D['frame']*C*D['frame'].T).applyfunc(s.cancel);
frame=D['frame'];R=(frame*C[:,:6]*C[:6,:6].inv()).applyfunc(s.cancel)
assert (W-R*C[:6,:6]*R.T).applyfunc(s.cancel)==s.zeros(16)
ww=s.Matrix(list(W));assert (ww+s.I*ww[LEFT,:]).applyfunc(s.expand)==s.zeros(256,1)
assert s.cancel(D['SS_Pfaffian'].subs(dict(zip(v,[val.get(j,0) for j in range(12)])),simultaneous=True)-2*L)==0
# Verify the six short noncommutative relations printed in the proof.
relations=[{0:1,11:s.I*p/(2*L),14:-s.I*p/(2*L)},
 {5:1,11:-s.I*p/(2*q*L),14:s.I*p/(2*q*L)},
 {7:1,8:s.I*p/q,9:-s.I*p/q},
 {13:1,2:-s.I*p/q,6:s.I*p/q},
 {3:1,12:s.I,2:-(p+1),8:-s.I*(p+1),6:p,9:s.I*p},
 {11:1,14:1,1:2*s.I*q,4:-2*s.I*q}]
simple=s.zeros(16,6)
for j,rel in enumerate(relations):
 for k,co in rel.items():simple[k,j]=co
flip=s.zeros(16)
for j in range(4):
 for k in range(4):flip[4*j+k,4*k+j]=1
sym=(s.eye(16)+flip)/2;symframe=frame[:,:6];rr=list(symframe.T.rref()[1]);left=symframe[rr,:].inv()*sym[rr,:]
assert (left*R-s.eye(6)).applyfunc(s.cancel)==s.zeros(6)
assert (simple-R*left*simple).applyfunc(s.cancel)==s.zeros(16,6)
simple_determinant=s.factor((left*simple).det())
assert s.cancel(simple_determinant-4*(s.I-1)*p/q)==0
quadrics=[a*a,b*b,a*c-a*d,a*c-b*c,-b*d,c*d]
for axis in Y:
 vs=[x for x in Y if x!=axis];actual=list(s.groebner([Q.subs(axis,1) for Q in quadrics],*vs));expected=list(s.groebner([a,b,d] if axis==c else [a,b,c] if axis==d else [1],*vs));assert actual==expected
# Full normalizer necessity in the fixed square axes / base point axes.
def mod(Q):
 pp=s.Poly(s.expand(Q),*Y)
 return s.Matrix([pp.coeff_monomial(a*b),sum(pp.coeff_monomial(m) for m in [a*c,a*d,b*c]),pp.coeff_monomial(c*c),pp.coeff_monomial(d*d)])
x,y,z,t,ell,mm,nn,oo=s.symbols('x y z t l m n o',nonzero=True)
assert (mod(x*a*(z*c+ell*a+mm*b)-x*a*(t*d+nn*a+oo*b))-s.Matrix([x*(mm-oo),x*(z-t),0,0])).applyfunc(s.expand)==s.zeros(4,1)
assert (mod(x*a*(z*c+ell*a+mm*b)-y*b*(z*c+ell*a+mm*b))-s.Matrix([x*mm-y*ell,z*(x-y),0,0])).applyfunc(s.expand)==s.zeros(4,1)
assert mod(y*b*(t*d+nn*a+oo*b))[0]==y*nn
assert mod((z*c+ell*a+ell*b)*(z*d+ell*b))[1]==2*z*ell
fullC=s.zeros(12)
for co,(j,k) in zip(D['kernel']*s.Matrix(v),PAIRS):fullC[j,k]=co;fullC[k,j]=-co
fr=list(frame.T.rref()[1]);image=s.kronecker_product(s.diag(x,x,y,y),s.diag(x,x,y,y))*frame;H=frame[fr,:].inv()*image[fr,:];assert frame*H==image
newC=(H*fullC*H.T).applyfunc(s.expand);new=[newC[PAIRS[j][0],PAIRS[j][1]] for j in D['free_rows']]
assert new==[v[j]*(x**3*y if j in [0,1,2,5,6] else x*y**3 if j in [10,11] else x*x*y*y) for j in range(12)]
assert (newC-fullC.subs(dict(zip(v,new)),simultaneous=True)).applyfunc(s.expand)==s.zeros(12)
Fsign=s.diag(1,1,-1,-1);HF=frame[fr,:].inv()*(s.kronecker_product(Fsign,Fsign)*frame)[fr,:]
assert (HF*C*HF.T+C).applyfunc(s.expand)==s.zeros(12)

K=GaussianMultivariateFunctionField(p,q);F=NativeQuadraticFunctionField(K,K.zero);allowed=K(p*q*L).real

def polyunit(pp):
 assert pp
 while pp.total_degree()>0:
  common=pp.gcd(allowed)
  if common.total_degree()==0:raise NonUnitPivotError(('Unexpectedparameterfactor',str(pp)))
  pp=pp//common

def unit(co):polyunit(co.den);polyunit(co.real*co.real+co.imag*co.imag)
prime=73;ii=27

def modpoly(pp):return sum(int(co.numerator)*pow(int(co.denominator)%prime,-1,prime) for mon,co in pp.to_dict().items())%prime

def sample(co):
 assert not co.b;x=co.a;return (modpoly(x.real)+ii*modpoly(x.imag))*pow(modpoly(x.den),-1,prime)%prime
points=[[F(int(i==j)) for i in range(4)] for j in range(4)];table={4:(0,2,4),8:(0,3,8),9:(8,0,12),12:(4,3,9),13:(12,0,14),14:(12,1,13),15:(14,0,15)};spaces={0:[]}|{mask:[points[j] for j in range(4) if mask>>j&1] for mask in table}
fil=certify(list(W),F,sample,prime,spaces,points,table,15,unit_callback=unit,unit_pivot_search=True);norms=fil.pop('pivot_norms');factors=set()
for co in norms:
 for pp in [co.real*co.real+co.imag*co.imag,co.den]:
  for factor,multiplicity in pp.factor()[1]:factors.add(str(factor))
assert factors=={'p','q','p*q + p + q'}
report={'status':'PASS','scope':'ENTIRE J0 projection orbit; U=<a²,b²,ac-ad,ac-bc,bd,cd>. No AS assertion for other D/J types.',
 'parameter_domain':'p*q*(p+q+p*q)!=0, all values, no further exceptions',
 'canonical_kernel_values':{str(j):str(val.get(j,0)) for j in range(12)},'kernel_free_rows':D['free_rows'],
 'relation_matrix':[[str(co) for co in row] for row in R.tolist()],
 'short_relation_basis_change_determinant':str(simple_determinant),
 'presentation_convention':'Each of the six columns is a relation, rows aa,ab,ac,ad,ba,bb,bc,bd,ca,cb,cc,cd,da,db,dc,dd.',
 'full_necessity':necessity,'necessary_parameterization':'A=v0,B=v1,C=v5,F=v11 all nonzero;L=AB+AC+BC nonzero;v6=C*L/(A*B),v10=B*F/C. Remaining six v2,v3,v4,v7,v8,v9=0;PS=2FL.',
 'full_normalizer':'diag(x,x,y,y),x*y!=0; all shears vanish; unique zero in the 3-edge mixed pairing prevents any axis/point permutation.',
 'canonical_normalization':'Use cycle scaling and (y/x)^2=A/F to normalize A=F=1; p=B/A,q=C/A.',
 'full_isomorphisms':'J_(p,q) isomorphic J_(pprime,qprime) iff pprime=p and qprime=q; opposite signed scalar Nakayama is not isomorphic.',
 'full_Aut':'s*diag(1,1,epsilon,epsilon),s!=0,epsilon=+/-1;Gm times C2,two components for every allowed parameter.',
 'filtration':fil,'all_pivot_norm_factors':sorted(factors),'verified_norm_count':len(norms),
 'regularity_argument':'Original full cycle and rank-six factorization checked. All apolar ranks14641 and seven ideal colons checked over QQ(i)[p,q,(pq(p+q+pq))^-1]; every inverse norm has only declared unit factors. Finite Frobenius Koszul duality gives Koszul AS4 and HS(1-t)^-4. No global PBW/domain/noetherian assumption.',
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
 'limitations':['D0,D1,J1 and other projection pencils / global classification remain open.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS ENTIRE_J0_ALL_PARAMETERS_AS4_FULL_ISO_AUT',flush=True)
