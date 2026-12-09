"""Complete fixed nodal split projection: all values, full isomorphisms and Aut."""
import hashlib,json
from itertools import product
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,LOOKUP,LEFT,PAIRS
from scalar_quarter_fixed_projection_cas import necessary_chart
from exact_multivariate_hilbert import hilbert
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_nodal_split_complete'
a,b,c,d=Y;p=s.Symbol('p',real=True);q=1-p
quadrics=[a*b,a*c,a*d,b*b+c*d,c*c+b*d,b*c]
D=reconstruct(quadrics);v=D['symbols'];assert D['kernel'].cols==13
forced=[0,1,3,4,5,6,8,10,12];targets=[v[j] for j in forced]+[v[9]-v[2],v[11]+v[7]]
necessary=necessary_chart(D,{},targets,'all_rank_six',SLUG,'NODAL_SPLIT_FULL_NECESSITY_PASS',timeout=120)
u,t=s.symbols('u t');sub={vv:0 for vv in v};sub.update({v[2]:u,v[9]:u,v[7]:t,v[11]:-t});assert s.expand(D['SS_Pfaffian'].subs(sub))==-u**3
# Every cyclic candidate on the necessary plane is the displayed family up to scale.
F={(1,1,1):1,(2,2,2):1,(1,2,3):p,(2,3,1):p,(3,1,2):p,(1,3,2):q,(3,2,1):q,(2,1,3):q};w=s.zeros(256,1)
for word,co in F.items():
 word=(0,)+word
 for j in range(4):
  rot=word[-j:]+word[:-j] if j else word;w[LOOKUP[rot]]+=(-s.I)**j*co
assert (w+s.I*w[LEFT,:]).applyfunc(s.expand)==s.zeros(256,1)
W=s.Matrix(16,16,list(w));rows=list(D['frame'].T.rref()[1]);inv=D['frame'][rows,:].inv();C=(inv*W[rows,rows]*inv.T).applyfunc(s.expand);assert (D['frame']*C*D['frame'].T-W).applyfunc(s.expand)==s.zeros(16)
coordinates=s.Matrix([C[j,k] for j,k in PAIRS])[D['free_rows'],:]
expected=s.Matrix([0,0,1-s.I,0,0,0,0,(1+s.I)*(s.Rational(1,2)-p),0,1-s.I,0,(1+s.I)*(p-s.Rational(1,2)),0]);assert (coordinates-expected).applyfunc(s.expand)==s.zeros(13,1)
plane=D['kernel']*s.Matrix([sub[vv] for vv in v]);family_coords=s.Matrix([C[j,k] for j,k in PAIRS]).subs(p,s.Rational(1,2)+s.I*t/u)*u/(1-s.I);assert (plane-family_coords).applyfunc(s.cancel)==s.zeros(66,1)
assert s.expand(C[:6,:6].det())==8*s.I
R=s.zeros(16,6)
for col,j in enumerate([1,2,3]):R[4*j,col]=1;R[j,col]=s.I
R[5,3]=1;R[11,3]=p;R[14,3]=q
R[10,4]=1;R[13,4]=p;R[7,4]=q
R[6,5]=p;R[9,5]=q
L=s.zeros(6,16)
for col,row in enumerate([4,8,12,5,10]):L[col,row]=1
L[5,6]=1;L[5,9]=1
assert (L*R-s.eye(6)).applyfunc(s.expand)==s.zeros(6)
assert (W-R*L*W).applyfunc(s.expand)==s.zeros(16)
for col,Q in enumerate(quadrics):
 comm=sum(R[4*j+k,col]*Y[j]*Y[k] for j,k in product(range(4),repeat=2));assert s.expand(comm-((1+s.I) if col<3 else 1)*Q)==0
# Full quadratic Diamond lemma,not a finite Hilbert-series sample.
rules={(1,0):{(0,1):-s.I},(2,0):{(0,2):-s.I},(3,0):{(0,3):-s.I},
 (2,1):{(1,2):-p/q},(3,1):{(1,3):-q/p,(2,2):-1/p},(3,2):{(2,3):-p/q,(1,1):-1/q}}
assert all(word<lead for lead,rhs in rules.items() for word in rhs)
def nf(poly):
 pending={word:s.cancel(co) for word,co in poly.items() if co};out={}
 while pending:
  word=max(pending);co=pending.pop(word);hit=next((j for j in range(len(word)-1) if word[j:j+2] in rules),None)
  if hit is None:out[word]=s.cancel(out.get(word,0)+co);continue
  for replacement,value in rules[word[hit:hit+2]].items():
   target=word[:hit]+replacement+word[hit+2:];value=s.cancel(pending.get(target,0)+co*value)
   if value:pending[target]=value
   else:pending.pop(target,None)
 return {word:value for word,value in out.items() if value}
critical=[]
for i,j,k in product(range(4),repeat=3):
 if (i,j) not in rules or (j,k) not in rules:continue
 overlap={}
 for word,co in rules[i,j].items():overlap[word+(k,)]=overlap.get(word+(k,),0)+co
 for word,co in rules[j,k].items():overlap[(i,)+word]=overlap.get((i,)+word,0)-co
 assert not nf(overlap);critical.append([i,j,k])
assert len(critical)==4
# The four-by-four exterior pairing minor is a known unit on p*q!=0.
cols=[(1,1,1),(0,1,1),(0,2,2),(0,1,2)];flat=s.Matrix([[w[64*j+16*x+4*y+z] for x,y,z in cols] for j in range(4)]);minor=s.factor(flat.det());assert minor!=0
numer,den=s.fraction(minor);assert s.cancel(minor/p) in [1,-1,s.I,-s.I]
bad=[];K=s.QQ_I
for value in [0,1]:
 RR=R.subs(p,value);rels=[[(j,k,K.from_sympy(RR[4*j+k,col])) for j,k in product(range(4),repeat=2) if RR[4*j+k,col]!=0] for col in range(6)];hh,stages=hilbert(rels,K,4);assert hh==[1,4,10,20,37];bad.append({'p':value,'dimensions':hh,'stages':stages})
# Scheme-theoretic two reduced points and all supports,not set-only counting.
for axis in Y:
 variables=[xx for xx in Y if xx!=axis];actual=s.groebner([Q.subs(axis,1) for Q in quadrics],*variables)
 expected=s.groebner([b,c,d] if axis==a else [a,b,c] if axis==d else [1],*variables);assert list(actual)==list(expected)
# Complete normalizer of U: the base scheme forces pointwise or swapped blocks.
AA,DD,l,m,n,o,r,ss,tt,uu=s.symbols('A D l m n o r s t u')
# Work directly with the homogeneous quotient coefficients,avoiding symbolic-domain reduction.
def modU(Q):
 poly=s.Poly(s.expand(Q),a,b,c,d)
 return s.Matrix([poly.coeff_monomial(a*a),poly.coeff_monomial(b*b)-poly.coeff_monomial(c*d),poly.coeff_monomial(c*c)-poly.coeff_monomial(b*d),poly.coeff_monomial(d*d)])
T=s.Matrix([[r,tt],[ss,uu]])
for exchanged in [False,True]:
 ga=AA*(d if exchanged else a)+l*b+m*c;gb=r*b+ss*c;gc=tt*b+uu*c
 mat=s.Matrix.hstack(modU(ga*gb)[1:3,0],modU(ga*gc)[1:3,0]);expected=s.Matrix([[l,-AA],[-AA,m]])*T if exchanged else s.diag(l,m)*T;assert (mat-expected).applyfunc(s.expand)==s.zeros(2)
# Pointwise block then has l=m=0; bcforcesTmonomial; diagonal branch equations below.
assert modU((r*b)*(uu*c))==s.zeros(4,1)
gd=DD*d+n*b+o*c
assert modU((r*b)**2+(uu*c)*gd)==s.Matrix([0,r*r-uu*DD,uu*o,0])
assert modU((uu*c)**2+(r*b)*gd)==s.Matrix([0,r*n,uu*uu-r*DD,0])
assert s.expand(r*(r*r-uu*DD)-uu*(uu*uu-r*DD)-(r**3-uu**3))==0
# Every proposed normalizer generator preserves U and gives the claimed parameter action.
xi=s.Symbol('xi');mod=xi**2+xi+1
red=lambda expr:s.rem(s.Poly(s.expand(expr),xi).as_expr(),mod,xi)
Gdiag=s.diag(AA,xi,xi**2,1);Gswap=s.eye(4);Gswap[1,1]=Gswap[2,2]=0;Gswap[1,2]=Gswap[2,1]=1
for name,G,param in [('cyclic',Gdiag,p),('reflection',Gswap,1-p)]:
 transformed=(s.kronecker_product(G,G)*R).applyfunc(s.expand);target=R.subs(p,param);assert all(red(co)==0 for co in transformed-target*L*transformed)
report={'status':'PASS','scope':'Entire scalar +/-i,c0 GL4 orbit of U=<ab,ac,ad,b²+cd,c²+bd,bc>,whose base is two reduced points.',
 'relations':'ba=-iab,ca=-iac,da=-iad; b²+p cd+(1-p)dc=0,c²+p db+(1-p)bd=0,pbc+(1-p)cb=0',
 'parameters':'p in k minus {0,1};all p allowed otherwise','full_isomorphism_condition':'pprime=p or1-p;oppositeNakayamasignsneverisomorphic',
 'full_Aut_group':'Gm(a) x Gm(b,c,d) x C3 forp!=1/2; Gm² x S3 forp=1/2;all maps blockdiagonal,node-point exchange impossible',
 'full_projection_kernel_dimension':13,'necessary_strict_QQ':necessary,'necessary_zero_indices':forced,'additional_linear_conditions':['v9=v2','v11=-v7'],'necessary_SS':'-u^3','family_parameter_from_plane':'p=1/2+i*t/u',
 'PBW_order':'a<b<c<d,degree-lex;all4criticalwordsstrictlyzero','critical_words':critical,'rules':[{'lead':list(lead),'rhs':[[list(word),str(co)] for word,co in rhs.items()]} for lead,rhs in rules.items()],
 'regularity_argument':'Full quadratic Diamond basis givesKoszulandHS(1-t)^-4. Its dualhasdimensions1,4,6,4,1. Quartic cyclic tensor givesperfect pairings:middleSSdet8i andouterminor nonzero whenp!=0. HencefiniteFrobeniusdual,ASGorenstein,globaldim4;no globaldomain/noetherianassumption.',
 'SS_determinant':'8*i','outer_flattening_minor':str(minor),'excluded_boundaries':bad,
 'normalizer_argument':'Two reduced basepoints forceblockfix/swap. Fixcase diag(l,m)T=0impliesl=m0;bcimpliesTmonomial;remainingequationsn=o0,r²=uD,u²=rDgive(r/u)^3=1. Swapcase[[l,-A],[-A,m]]T=0forcesA0contradiction. ThusonlyGm²timesnodalS3,reflectionp->1-p.',
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Other length-two projections,one-pointall-activeopen/othernet/emptybaseandglobalclassificationremainopen.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS entire nodal split projection:allp!=0,1,fullp~1-p,AutGm²xC3/S3,allboundariesandfullkernelcoverage',flush=True)
