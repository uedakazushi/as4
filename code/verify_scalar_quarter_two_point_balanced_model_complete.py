"""All parameters and all isomorphisms for a non-split two-reduced-point projection."""
import json,hashlib
from pathlib import Path
from itertools import product
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS,LEFT
from scalar_quarter_fixed_projection_cas import necessary_chart
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_balanced_model_complete'
a,b,c,d=Y;t=s.Symbol('t',real=True);r=s.Symbol('r',nonzero=True)
quadrics=[a*b,a*d,-a*a+b*d,c*d,-a*c+d*d,b*c]
D=reconstruct(quadrics);v=D['symbols'];assert D['kernel'].cols==12
forced=[0,2,3,5,6,7,9,11];targets=[v[j] for j in forced]+[2*v[4]-v[8],v[1]**2+v[8]**2+2*v[1]*v[10]]
necessary=necessary_chart(D,{},targets,'all_rank_six',SLUG,'BALANCED_TWO_POINT_FULL_NECESSITY_PASS',timeout=120)
x,y,z=s.symbols('x y z');plane={vv:0 for vv in v};plane.update({v[1]:x,v[4]:y/2,v[8]:y,v[10]:z});assert s.expand(D['SS_Pfaffian'].subs(plane))==x*y*z
values={1:1,4:t/2,8:t,10:-(1+t*t)/2};coeffs=D['kernel']*s.Matrix([values.get(j,0) for j in range(12)]);C=s.zeros(12)
for co,(j,k) in zip(coeffs,PAIRS):C[j,k]=co;C[k,j]=-co
W=(D['frame']*C*D['frame'].T).applyfunc(s.expand);w=s.Matrix(list(W));assert (w+s.I*w[LEFT,:]).applyfunc(s.expand)==s.zeros(256,1)
assert s.factor(C[:6,:6].det())==t*t*(t*t+1)**2/4
flat=s.Matrix([[w[64*j+16*xx+4*yy+zz] for xx,yy,zz in product(range(4),repeat=3)] for j in range(4)]);flatminor=s.factor(flat[:,[0,2,3,11]].det());assert flatminor==-s.I*(t*t+1)**4/64
# A simple relation basis in r=(t+i)/(t-i),with PBW ordera<d<b<c.
rules={(3,0):{(0,3):r},(1,0):{(0,1):1/r},(1,3):{(3,1):s.I,(0,0):1-s.I},(2,0):{(0,2):s.I,(3,3):1-s.I},(2,3):{(3,2):r},(2,1):{(1,2):-1/r,(0,3):2}}
R=s.zeros(16,6);leads=list(rules);L=s.zeros(6,16)
for col,(lead,rhs) in enumerate(rules.items()):
 R[4*lead[0]+lead[1],col]=1;L[col,4*lead[0]+lead[1]]=1
 for word,co in rhs.items():R[4*word[0]+word[1],col]-=co
assert L*R==s.eye(6)
r_of_t=(t+s.I)/(t-s.I);R_t=R.subs(r,r_of_t).applyfunc(s.cancel);assert (W-R_t*L*W).applyfunc(s.cancel)==s.zeros(16)
assert s.cancel((s.I*(r+1)/(r-1)).subs(r,r_of_t)-t)==0
order={0:0,3:1,1:2,2:3};key=lambda word:tuple(order[j] for j in word);assert all(key(word)<key(lead) for lead,rhs in rules.items() for word in rhs)
def nf(poly):
 pending={word:s.cancel(co) for word,co in poly.items() if co};out={}
 while pending:
  word=max(pending,key=key);co=pending.pop(word);hit=next((j for j in range(len(word)-1) if word[j:j+2] in rules),None)
  if hit is None:out[word]=s.cancel(out.get(word,0)+co);continue
  for replacement,cc in rules[word[hit:hit+2]].items():
   target=word[:hit]+replacement+word[hit+2:];value=s.cancel(pending.get(target,0)+co*cc)
   if value:pending[target]=value
   else:pending.pop(target,None)
 return {word:co for word,co in out.items() if co}
critical=[]
for i,j,k in product(range(4),repeat=3):
 if (i,j) not in rules or (j,k) not in rules:continue
 overlap={}
 for word,co in rules[i,j].items():overlap[word+(k,)]=overlap.get(word+(k,),0)+co
 for word,co in rules[j,k].items():overlap[(i,)+word]=overlap.get((i,)+word,0)-co
 assert not nf(overlap);critical.append([i,j,k])
assert len(critical)==4
# All coordinatebasecharts,including nonreduced structure.
for axis in Y:
 vv=[xx for xx in Y if xx!=axis];actual=s.groebner([Q.subs(axis,1) for Q in quadrics],*vv);expected=s.groebner([a,c,d] if axis==b else [a,b,d] if axis==c else [1],*vv);assert list(actual)==list(expected)
# Sym²Sintersection and every normalizer block are treated by the quotient basis a²,b²,c²,d².
def modU(Q):
 p=s.Poly(s.expand(Q),a,b,c,d);return s.Matrix([p.coeff_monomial(a*a)+p.coeff_monomial(b*d),p.coeff_monomial(b*b),p.coeff_monomial(c*c),p.coeff_monomial(d*d)+p.coeff_monomial(a*c)])
A,Dd,B,Cc,ll,mm,nn,oo=s.symbols('A D B C l m n o')
assert modU(ll*a*a+mm*a*d+nn*d*d)==s.Matrix([ll,0,0,nn])
# Points fixed and a,d fixed projectively:these equations forceallfour shearszero.
ga=A*a;gd=Dd*d;gb=B*b+ll*a+mm*d;gc=Cc*c+nn*a+oo*d
assert modU(ga*gb)==s.Matrix([A*ll,0,0,0]);assert modU(gc*gd)==s.Matrix([0,0,0,Dd*oo])
assert modU((B*b+mm*d)*gd-ga*ga)==s.Matrix([B*Dd-A*A,0,0,mm*Dd])
assert modU(ga*(Cc*c+nn*a)-gd*gd)==s.Matrix([A*nn,0,0,A*Cc-Dd*Dd])
# Either single swap would forcea nonzero basepointscale tovanish.
assert modU((A*a)*(B*c+ll*a+mm*d))==s.Matrix([A*ll,0,0,A*B])
assert modU((A*d)*(B*b+ll*a+mm*d))==s.Matrix([A*B,0,0,A*mm])
# Non-splitting at BOTH basepoints:all candidate normal-variable forms are tested.
assert modU((b+ll*a+mm*d)*a)==s.Matrix([ll,0,0,0]);assert modU((b+ll*a+mm*d)*d)==s.Matrix([1,0,0,mm])
assert modU((c+ll*a+mm*d)*d)==s.Matrix([0,0,0,mm]);assert modU((c+ll*a+mm*d)*a)==s.Matrix([ll,0,0,1])
assert modU((b+ll*a+mm*d+nn*c)*a)==s.Matrix([ll,0,0,nn])
assert modU((c+ll*a+mm*d+nn*b)*d)==s.Matrix([nn,0,0,mm])
# Fullnormalizer generators and their exact parameter action.
G=s.diag(A,A*A/Dd,Dd*Dd/A,Dd);J=s.zeros(4);J[3,0]=J[0,3]=J[2,1]=J[1,2]=1
for name,T,param in [('torus',G,r),('swap',J,1/r)]:
 target=R.subs(r,param);transformed=s.kronecker_product(T,T)*R;assert (transformed-target*L*transformed).applyfunc(s.cancel)==s.zeros(16,6)
report={'status':'PASS','scope':'Entire scalar +/-i,c0 GL4 orbit of U=<ab,ad,bd-a²,cd,d²-ac,bc>,baseP_b/P_c bothreduced. Thisprojection isNON-split at eitherpoint.',
 'relations':'da=r ad,ba=r^-1ab,bd=i db+(1-i)a²,ca=i ac+(1-i)d²,cd=r dc,cb=-r^-1bc+2ad',
 'parameters':'r nonzero andr!=+/-1;equivalentlyt!=0,+/-i withr=(t+i)/(t-i)',
 'full_isomorphism_condition':'rprime=r orr^-1;equivalentlytprime=+/-t;quotientr+r^-1 inA1minus{+/-2}',
 'full_Aut_group':'Gm²,connected,all mapsdiag(A,A²/D,D²/A,D);noextraallowedparametervalues',
 'full_projection_kernel_dimension':12,'necessary_strict_QQ':necessary,'necessary_zero_indices':forced,'additional_necessary':['2v4=v8','v1²+v8²+2v1v10=0'],'SS_on_necessary_conic':'v1*v8*v10',
 'PBW_order':'a<d<b<c,degreelex','critical_words':critical,'rules':[{'lead':list(lead),'rhs':[[list(word),str(co)] for word,co in rhs.items()]} for lead,rhs in rules.items()],
 'SS_determinant':'t²(t²+1)²/4','outer_flattening_minor':str(flatminor),
 'regularity_argument':'Full4overlapquadraticDiamond givesPBW/Koszul/HS4. Dual14641;quarticcyclicW middlepairrank6andouterminorunitonallallowedt⇒finiteFrobeniusdual,AS4,mu+i. No sample-onlyregularityoradditionalglobaldomain/noetherianhypothesis.',
 'normalizer_argument':'BasepointsPb/PcforcepreservationS=<a,d>;UintersectionSym²S=<ad>forcesa,dmonomial. Pointfix+Sdiagforcesallshears0andBD=A²,AC=D²;either singleswapimpossible,combinedswapsendsr->r^-1. Sincefixedpointsofinversionr=+/-1areoutsidec0projection,AutisexactGm².',
 'excluded_parameter_scope':'r=+/-1 may migrate toothercommutatorstrata;not claimed nonregular here. Theyareoutside this fixedc0projection because symmetricprojectiondropsrank. r0/infareoutside displayed relations.',
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Onlythisfixedprojectionorbit;fullKroneckermodelatlas/othernonsplittwopoint/onepoint/fatdouble/empty/globalclassificationremainopen.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS entire non-split balanced two-point projection:allr!=0,+/-1,fullr~inverse,AutconnectedGm²,fullkernelconiccoverage',flush=True)
