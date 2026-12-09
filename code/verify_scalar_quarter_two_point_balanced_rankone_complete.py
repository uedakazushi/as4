"""Full non-split rank-one balanced two-reduced-point projection, all fibers and maps."""
import json
from pathlib import Path
from itertools import product
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS,LEFT
from scalar_quarter_fixed_projection_cas import necessary_chart
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from apolar_native_quadratic_filtration import certify,NonUnitPivotError
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_balanced_rankone_complete'
a,b,c,d=Y;quadrics=[a*b,a*d,b*b-a*a,b*c,b*d-a*c,c*d];data=reconstruct(quadrics);v=data['symbols'];assert data['kernel'].cols==12

def Cmatrix(values):
 C=s.zeros(12)
 for co,(j,k) in zip(data['kernel']*s.Matrix(values),PAIRS):C[j,k]=co;C[k,j]=-co
 return C
C=Cmatrix(v);H=(v[0]-2*v[9])**2+4*v[5]**2;g=v[3]**2+v[6]**2+2*v[0]*v[8]-2*v[1]*v[8]-4*v[8]*v[9]-4*v[9]*v[11]
targets=[v[7],v[10],2*v[4]-v[6],v[2]+2*v[5],H*v[3],H*(v[8]+v[11]),g]
necessary=necessary_chart(data,{},targets,'all_rank_six',SLUG,'BALANCED_RANKONE_FULL_NECESSITY_PASS',timeout=90)
# H=0 factors into two branches over k. On each, an ACTUAL square is a relation,
# not merely a member of the commutative projection. No generic prime decomposition is used.
for sign in [1,-1]:
 sub={v[2]:-2*v[5],v[4]:v[6]/2,v[7]:0,v[10]:0,v[0]:2*v[9]+sign*2*s.I*v[5]}
 CC=C.subs(sub,simultaneous=True);square=s.zeros(6,1);square[0]=sign*2*s.I;square[2]=-1
 assert (CC[6:,:6]*CC[:6,:6].inv(method='DM')*square).applyfunc(s.cancel)==s.zeros(6,1)
 assert (data['frame'][:,:6]*square-s.kronecker_product(s.Matrix([1,sign*s.I,0,0]),s.Matrix([1,sign*s.I,0,0]))).applyfunc(s.expand)==s.zeros(16,1)
p,q,k,h=s.symbols('p q k h',real=True);den=p*p-2*k*p+4*q*q;non_square=(p-2*k)**2+4*q*q
values={0:p,1:p,2:-2*q,5:q,8:-1,9:k,11:1};Cp=Cmatrix([values.get(j,0) for j in range(12)]);W=(data['frame']*Cp*data['frame'].T).applyfunc(s.expand)
assert s.expand(data['SS_Pfaffian'].subs(dict(zip(v,[values.get(j,0) for j in range(12)])),simultaneous=True)-den)==0
w=s.Matrix(list(W));assert (w+s.I*w[LEFT,:]).applyfunc(s.expand)==s.zeros(256,1)
# Simple relations valid without dividing by p,q,k or any unrecorded factor.
rels=[{0:1,5:-1,11:2*s.I*q/den,14:-2*s.I*q/den},
 {1:1,4:1,11:s.I*(p-2*k)/den,14:-s.I*(p-2*k)/den},
 {11:1,14:1,1:-2*s.I*k,4:2*s.I*k},
 {3:1,9:s.I},{12:1,6:-s.I},{2:1,8:s.I,7:-1,13:-s.I}]
R=s.zeros(16,6)
for j,rel in enumerate(rels):
 for row,co in rel.items():R[row,j]=co
flip=s.zeros(16)
for j,ell in product(range(4),repeat=2):flip[4*j+ell,4*ell+j]=1
sym=(s.eye(16)+flip)/2;SR=(sym*R).applyfunc(s.expand);assert not any(co.free_symbols for co in SR);rows=list(SR.T.rref()[1]);L=SR[rows,:].inv()*sym[rows,:];assert (L*R-s.eye(6)).applyfunc(s.cancel)==s.zeros(6)
assert (W-R*L*W).applyfunc(s.cancel)==s.zeros(16)
# Every base chart, including the scheme structure.
for axis in Y:
 vv=[xx for xx in Y if xx!=axis];actual=s.groebner([Q.subs(axis,1) for Q in quadrics],*vv);expected=s.groebner([a,b,d] if axis==c else [a,b,c] if axis==d else [1],*vv);assert list(actual)==list(expected)
def modU(Q):
 P=s.Poly(s.expand(Q),a,b,c,d);return s.Matrix([P.coeff_monomial(a*a)+P.coeff_monomial(b*b),P.coeff_monomial(a*c)+P.coeff_monomial(b*d),P.coeff_monomial(c*c),P.coeff_monomial(d*d)])
A,B,Dd,E,Cc,ell,mm,nn,oo=s.symbols('A B D E C l m n o')
# With the points fixed, a general GL2 block is forced diagonal by ad and bc.
aa=A*a+B*b;bb=Cc*a+E*b;cc=s.Symbol('Cscale')*c+ell*a+mm*b;dd=Dd*d+nn*a+oo*b
assert modU(aa*dd)[1]==B*Dd;assert modU(bb*cc)[1]==Cc*s.Symbol('Cscale')
assert modU((E*b)**2-(A*a)**2)[0]==E*E-A*A
assert modU((A*a)*(Dd*d+nn*a+oo*b))[0]==A*nn
assert modU((E*b)*(s.Symbol('Cscale')*c+ell*a+mm*b))[0]==E*mm
assert modU((E*b)*(Dd*d+oo*b)-(A*a)*(s.Symbol('Cscale')*c+ell*a))==s.Matrix([E*oo-A*ell,E*Dd-A*s.Symbol('Cscale'),0,0])
# Non-splitting at BOTH points: include every possible normal-generator shift.
assert modU((c+ell*a+mm*b+nn*d)*a)[1]==1
assert modU((d+ell*a+mm*b+nn*c)*b)[1]==1
# Exact full-potential action and removal of the shear parameter.
frame=data['frame'];fr=list(frame.T.rref()[1]);left=frame[fr,:].inv();T=s.diag(A,A,Dd,Dd);Eps=s.diag(1,-1,-1,1);J=s.Matrix([[0,1,0,0],[1,0,0,0],[0,0,0,1],[0,0,1,0]]);Sh=s.Matrix([[1,0,oo,0],[0,1,0,oo],[0,0,1,0],[0,0,0,1]])
for name,G,expected in [('torus',T,[A*A*p/(Dd*Dd),A*A*q/(Dd*Dd),A*A*k/(Dd*Dd)]),('sign',Eps,[p,-q,k]),('swap',J,[-p,q,-k])]:
 image=s.kronecker_product(G,G)*frame;act=(left*image[fr,:]).applyfunc(s.expand);assert image==frame*act;new=(act*Cp*act.T).applyfunc(s.expand);co=[new[PAIRS[j][0],PAIRS[j][1]] for j in data['free_rows']];assert [s.cancel(co[j]/co[11]) for j in [1,5,9]]==expected
 # Relation spaces have the same action; use the fixed symmetric left inverse.
 target=R.subs({p:expected[0],q:expected[1],k:expected[2]},simultaneous=True);trans=s.kronecker_product(G,G)*R;assert (trans-target*L*trans).applyfunc(s.cancel)==s.zeros(16,6)
image=s.kronecker_product(Sh,Sh)*frame;act=left*image[fr,:];assert image==frame*act;pre={0:p+h*h/2,1:p,2:-2*q,4:h/2,5:q,6:h,8:-1,9:k,11:1};Cpre=Cmatrix([pre.get(j,0) for j in range(12)]);new=(act*Cpre*act.T).subs(oo,h/2).applyfunc(s.expand);co=[new[PAIRS[j][0],PAIRS[j][1]] for j in data['free_rows']];assert [co[j] for j in [0,1,5,6,9,11]]==[p+h*h/4,p+h*h/4,q,0,k-h*h/8,1]
assert (new-Cp.subs({p:p+h*h/4,k:k-h*h/8},simultaneous=True)).applyfunc(s.expand)==s.zeros(12)
# A finite full parameter cover: p=1 with q!=0 or p-2k!=0; p=0,q=1.
# Modular values select minors only. Every original row, colon, inverse and unit
# is independently checked over the indicated characteristic-zero localization.
charts=[]
for mode in ['q_unit','delta_unit','p_zero']:
 u,z=s.symbols('u z',real=True);K=GaussianMultivariateFunctionField(u,z);F=NativeQuadraticFunctionField(K,K.zero)
 sub={p:0,q:1,k:z} if mode=='p_zero' else {p:1,q:u,k:z};ww=list(W.subs(sub).applyfunc(s.expand))
 base=(z*z+1) if mode=='p_zero' else (1-2*z+4*u*u)*((1-2*z)**2+4*u*u)*(u if mode=='q_unit' else 1-2*z);allowed=K(base).real
 def polynomial_unit(pp):
  assert pp
  while pp.total_degree()>0:
   common=pp.gcd(allowed)
   if common.total_degree()==0:raise NonUnitPivotError(('Unallowedfactor',str(pp)))
   pp=pp//common
 def unit(co):polynomial_unit(co.den);polynomial_unit(co.real*co.real+co.imag*co.imag)
 prime=73;ii=27
 def modpoly(pp):return sum(int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)*pow(1,mon[0],prime)*pow(0,mon[1],prime) for mon,co in pp.to_dict().items())%prime
 def sample(co):
  assert not co.b;x=co.a;return (modpoly(x.real)+ii*modpoly(x.imag))*pow(modpoly(x.den),-1,prime)%prime
 points=[[F(int(i==j)) for i in range(4)] for j in range(4)];table={4:(0,2,4),5:(4,0,12),7:(5,1,11),8:(0,3,8),10:(8,1,12),11:(10,0,7),12:(4,3,10),15:(7,3,15)};spaces={0:[]}|{mask:[points[j] for j in range(4) if mask>>j&1] for mask in table}
 fil=certify(ww,F,sample,prime,spaces,points,table,15,unit_callback=unit,flattening_pivots={4:([59],[0])},unit_pivot_search=True);norms=fil.pop('pivot_norms');factors=set()
 for co in norms:
  for pp in [co.real*co.real+co.imag*co.imag,co.den]:
   for factor,multiplicity in pp.factor()[1]:factors.add(str(factor))
 charts.append({'name':mode,'localization':str(base),'filtration':fil,'all_norm_factors':sorted(factors),'verified_pivot_norm_count':len(norms)})
 print('BALANCED_RANKONE_ALL_FIBER_CHART_PASS',mode,flush=True)
# Full automorphism group as explicit matrices, including every enhanced locus.
# For G=diag(A,A,D,D) Eps^e J^j: lambda=A²/D²;
# (-1)^j lambda p=p, (-1)^e lambda q=q, (-1)^j lambda k=k.
gen=s.diag(s.I,s.I,1,1)*Eps*J;assert gen**4==s.eye(4);assert gen**2==-s.diag(-1,-1,1,1)
assert Eps*gen*Eps==-gen;special=s.diag(s.I,s.I,1,1)*Eps;assert special**4==s.eye(4) and J*special*J==-special
report={'status':'PASS','scope':'Entire scalar +/-i,c0 GL4 orbit U=<ab,ad,b²-a²,bc,bd-ac,cd>,two reduced pointsPc/Pd,bothNONsplit.',
 'parameters':'[p:q:k] inP²,D=p²-2kp+4q²!=0,H=(p-2k)²+4q²!=0',
 'relations':['a²-b²+(2iq/D)(cd-dc)','ab+ba+(i(p-2k)/D)(cd-dc)','cd+dc-2ik(ab-ba)','ad+i cb','da-i bc','ac+i ca-bd-i db'],
 'all_isomorphisms':'[pprime:qprime:kprime]=[p:q:k] or[p:-q:k],necessary and sufficient;oppositeNakscalar distinct.',
 'full_Aut_matrix_description':'Exactlydiag(A,A,D,D)*Eps^e*J^j withA,Dnonzero,e,jin{0,1},lambda=A²/D²,(-1)^jlambda*p=p,(-1)^elambda*q=q,(-1)^jlambda*k=k. IdentityGm. Generic(q!=0,(p,k)!=0) Gm×C4,4components;enhanced q=0 OR[p:q:k]=[0:1:0] has8components,fullgroupgivenbythematrixformula.',
 'full_necessity':necessary,'square_branch_obstruction':'H0branchesdelta=+/-2i v5containactual(a+/-i b)² inR,checkedbyfullsixantisymmetrycoordinates,notprojectiononly.',
 'coverage':'Allrank6necessityH*v3=H*(v8+v11)=0;Hunitforcesfirstcomponent. PSforcesv11unit;normalizev11=1,unipotentshearremovesv6. Torusgivesprojective[p:q:k]. ThreeexplicitlocalizationscoverallD*H!=0 includingp0 andq0.',
 'uniform_Koszul_Frobenius_charts':charts,'regularity_argument':'Allapolarflatranks14641andall8idealcolonsuniformatall3charts;finiteKoszulfiltrationmakesapolarFrobeniusalgebraquadratic/Koszul;itsquadraticdualhasexactlyoriginalsixrelations,soAS4/Koszul/HS4. Noadditionalglobaldomain/noetherian/PBWassumption.',
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Onlythisfixedprojectionorbit.OtherKroneckermodels/generalq/rankdroppencils/onepoint/fatdouble/empty/globalclassificationandindependentauditremainopen.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS FULL_BALANCED_RANKONE_PROJECTION allparameters/alliso/fullAut/allboundaries',flush=True)
