"""A diagonal boundary AS4 family; full generic projection isomorphisms and Aut."""
import json
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS,LEFT
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from apolar_native_quadratic_filtration import certify,NonUnitPivotError
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from sympy.polys.matrices import DomainMatrix
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_rankone_diagonal_boundary_family'
u,r=s.symbols('u r',real=True);a,b,c,d=Y
quadrics=[a*a,b*b,a*c-a*d,a*c-b*c,(u+1)*a*c-b*d,c*d]
original=reconstruct_unit_kernel(quadrics,(u,),(u,));free=[1,2,3,4,10,11,13,14,20,30,31,38];field=s.QQ.frac_field(u);minor=DomainMatrix.from_Matrix(original['kernel'][free,:]).convert_to(field);assert s.factor(minor.det().as_expr())==-16384*u
N=(original['kernel']*minor.inv().to_Matrix()).applyfunc(s.cancel);assert N[free,:]==s.eye(12);assert (N*original['kernel'][free,:]-original['kernel']).applyfunc(s.cancel)==s.zeros(66,12)
a,b,c,d=Y
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
frame=s.Matrix.hstack(*[tensor_quad(Q) for Q in [a*a,b*b,a*c-a*d,a*c-b*c,(u+1)*a*c-b*d,c*d]],*[s.I*Q for Q in WEDGES]);val={0:1,6:r,10:u+1,11:1};C=s.zeros(12)
for co,(j,k) in zip(N*s.Matrix([val.get(j,0) for j in range(12)]),PAIRS):C[j,k]=co;C[k,j]=-co
W=(frame*C*frame.T).applyfunc(s.cancel);RR=(frame*C[:,:6]*C[:6,:6].inv()).applyfunc(s.cancel);assert (W-RR*C[:6,:6]*RR.T).applyfunc(s.cancel)==s.zeros(16);print('BOUNDARY_FULL_RANK6_FACTOR_PASS',flush=True)
K=GaussianMultivariateFunctionField(u,r);F=NativeQuadraticFunctionField(K,K.zero);allowed=K((u+1)*r).real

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
points=[[F(int(i==j)) for i in range(4)] for j in range(4)];table={4:(0,2,4),5:(4,0,10),6:(4,1,9),7:(6,0,14),8:(0,3,8),9:(8,0,6),10:(8,1,5),14:(10,2,7),15:(14,0,15)};spaces={0:[]}|{mask:[points[j] for j in range(4) if mask>>j&1] for mask in table}

fil=certify(list(W),F,sample,prime,spaces,points,table,15,unit_callback=unit,unit_pivot_search=True);norms=fil.pop('pivot_norms');factors=set()
for co in norms:
 for pp in [co.real*co.real+co.imag*co.imag,co.den]:
  for factor,multiplicity in pp.factor()[1]:factors.add(str(factor))
assert factors=={'r','u + 1'}
# These original tensors are polynomial, so the identities also hold at u=0.
assert all(not s.fraction(co)[1].free_symbols for co in C)
assert all(not s.fraction(co)[1].free_symbols for co in W)
ww=s.Matrix(list(W));assert (ww+s.I*ww[LEFT,:]).applyfunc(s.expand)==s.zeros(256,1)
tau=u+1
relations=[{0:1,11:s.I*tau/2,14:-s.I*tau/2},
 {5:1,11:-s.I/(2*r),14:s.I/(2*r)},
 {3:1,12:s.I,2:-1,8:-s.I},
 {7:1,2:-tau,12:s.I*tau,9:-s.I*tau},
 {13:1,2:-s.I*tau,12:-tau,6:s.I*tau},
 {11:1,14:1}]
simple=s.zeros(16,6)
for j,rel in enumerate(relations):
 for k,co in rel.items():simple[k,j]=co
flip=s.zeros(16)
for j in range(4):
 for k in range(4):flip[4*j+k,4*k+j]=1
sym=(s.eye(16)+flip)/2;sf=frame[:,:6];rr=list(sf.T.rref()[1]);leftSym=sf[rr,:].inv()*sym[rr,:]
assert (leftSym*RR-s.eye(6)).applyfunc(s.cancel)==s.zeros(6)
assert (simple-RR*leftSym*simple).applyfunc(s.cancel)==s.zeros(16,6)
shortdet=s.factor((leftSym*simple).det());assert s.cancel(shortdet/(u+1)-4*s.I*(1+s.I))==0
# Full generic projection normalizer and the actions on the entire original tensor.
x,y=s.symbols('x y',nonzero=True);J=s.Matrix([[0,tau,0,0],[1,0,0,0],[0,0,0,tau],[0,0,1,0]]);fr=list(frame.T.rref()[1]);left=frame[fr,:].inv()
for name,G in [('torus',s.diag(x,x,y,y)),('combined_swap',J)]:
 image=s.kronecker_product(G,G)*frame;H=(left*image[fr,:]).applyfunc(s.cancel);assert (image-frame*H).applyfunc(s.cancel)==s.zeros(16,12);CC=(H*C*H.T).applyfunc(s.cancel);new=[CC[PAIRS[j][0],PAIRS[j][1]] for j in free]
 expected={0:x**3*y,6:r*x**3*y,10:tau*x*y**3,11:x*y**3} if name=='torus' else {0:-r*tau**4,6:-1,10:-tau**3,11:-tau**2}
 assert all(s.cancel(co-expected.get(j,0))==0 for j,co in enumerate(new))
 assert s.cancel(new[6]/new[0]-(r if name=='torus' else 1/(r*tau**4)))==0
z=s.Symbol('z',nonzero=True,real=True);source_frame=frame.subs(u,z*z-1);target_frame=frame.subs(u,z**-2-1);source_C=C.subs(u,z*z-1);G=s.Matrix([[0,z,0,0],[z,0,0,0],[0,0,1,0],[0,0,0,z*z]]);rr=list(target_frame.T.rref()[1]);image=s.kronecker_product(G,G)*source_frame;H=(target_frame[rr,:].inv()*image[rr,:]).applyfunc(s.cancel);assert (image-target_frame*H).applyfunc(s.cancel)==s.zeros(16,12);newC=(H*source_C*H.T).applyfunc(s.cancel);new=[newC[PAIRS[j][0],PAIRS[j][1]] for j in free];assert all(s.cancel(co-{0:r*z**5,6:z**5,10:-z**5,11:-z**7}.get(j,0))==0 for j,co in enumerate(new))
Fsign=s.diag(1,1,-1,-1);assert J**2==tau*s.eye(4)
for eps,yy in [(1,1),(-1,s.I)]:
 M=s.diag(1,1,yy,yy)*J;assert M*M==tau*(s.eye(4) if eps==1 else Fsign)
 subC=C.subs(r,eps/tau**2);image=s.kronecker_product(M,M)*frame;HM=(left*image[fr,:]).applyfunc(s.cancel);diff=(HM*subC*HM.T-(-eps*yy*tau**2)*subC).applyfunc(s.cancel);assert DomainMatrix.from_Matrix(diff).convert_to(s.QQ_I.frac_field(u,r)).is_zero_matrix
report={'status':'PASS','scope':'Explicit diagonal boundary subfamily, NOT the entire D0 orbit. All AS fibers tau*r!=0; full isomorphisms/Aut only for tau!=+/-1.',
 'parameters':'tau!=0,r!=0;rho=r*tau². Full generic projection classification of this subfamily restricts tau!=+/-1.',
 'relations':['a²+(i*tau/2)(cd-dc)','b²-(i/(2r))(cd-dc)','ad+i da-ac-i ca','bd-tau ac+i tau da-i tau cb','db-i tau ac-tau da+i tau bc','cd+dc'],
 'short_relation_basis_determinant':str(shortdet),
 'all_isomorphisms_generic':'In (tau,rho), independently invert tau and/or rho. No other isomorphisms; signed Nakayama scalars distinct.',
 'full_Aut_generic':'tau!=0,+/-1: ifrho!=+/-1 Gm×C2(2components);rho=+1 Gm×C2×C2(4components);rho=-1 Gm×C4(4components). Matrices generated by scalar,F=diag(1,1,-1,-1) and onrho=eps,diag(1,1,sqrt(eps),sqrt(eps))*J_tau withJ_tau:a->b,b->tau*a,c->d,d->tau*c.',
 'normalizer_generic':'Full projection normalizer diag(x,x,y,y) times J_tau^j; j=0,1. Square axes / base points force monomial blocks; mixed pairing forces scalings, all shears killed by tau+1. Single swaps induce inverse tau.',
 'uniform_original_kernel':'Alltau!=1 reconstructed by unit u=tau-1 pivots,compactminor-16384u;boundarytensor C/W polynomial,so original identities extendtau1. Rank6factorizationandexplicitrelationsalltau*runit.',
 'filtration':fil,'all_pivot_norm_factors':sorted(factors),'verified_norm_count':len(norms),
 'regularity_argument':'All14641apolarranks/all9idealcolons and inverse norms checked uniformly over QQ(i)[tau,r,(tau*r)^-1]. Finite Frobenius Koszul duality proves all AS4/Koszul/HS4. No PBW/domain/noetherian assumption.',
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
 'limitations':['Not a classification of all D0 candidates; proposed six linear necessary conditions remain unproved globally.','Full isomorphisms and Aut at tau=+/-1 are outside this theorem; tau=-1 belongs to the previously classified tracezero type.','D1,otherpencils/rankdrops/onepoint/fatdouble/empty/globalclassification/auditsremainopen.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS DIAGONAL_BOUNDARY_ALL_VALUES_AS4_FULL_GENERIC_ISO_AUT',flush=True)
