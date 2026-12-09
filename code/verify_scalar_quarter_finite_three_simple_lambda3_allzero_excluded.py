"""Exclude the entire all-zero-low lambda3 stratum, without a domain assumption.

Two exact QQ cases cover its odd coordinates. A constant high-rank minor
leaves one high coefficient free; exact generic H3=21 gives an all-fiber
lower bound. No unexpanded msolve input or modular GB is evidence here.
"""
import json,time
from pathlib import Path
from itertools import combinations,permutations
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_nonreduced_211_cas import replay
from exact_polynomial_span import verify_polynomial_span
from exact_multivariate_hilbert import hilbert
ROOT=Path(__file__).resolve().parents[1];start=time.monotonic();D=build_model(True,'simple3_lambda3');v=D['symbols'];odd=[v[j]for j in(2,3,4,5,7,8,9,10,13)];low={v[0]:0,v[1]:0,v[6]:0};loc=dict(zip(map(str,v),v));data=json.loads((ROOT/'certificates/finite_three_simple_lambda3_saturation/even_quadratics.json').read_text());even=[D['ring'].from_expr(s.sympify(q,locals=loc))for q in data['quadratic_polynomials']];sources=[D['generators'][label['generator']]*D['variables'][label['multiplier']]for label in data['source_labels']];assert verify_polynomial_span(sources,[q*D['pfaffian']for q in even],data)
# Universal S3 action, including preservation of the entire primitive kernel.
Z=D['frame'];piv=Z.T.rref()[1];ZI=Z[list(piv),:].inv();left=s.Matrix(12,16,lambda j,k:ZI[j,piv.index(k)]if k in piv else 0);orbit=[]
for perm in permutations(range(3)):
 G=s.zeros(4);G[3,3]=1
 for j,k in enumerate(perm):G[k,j]=1
 T=left*s.kronecker_product(G,G)*Z;assert Z*T==s.kronecker_product(G,G)*Z;CC=T*D['matrix']*T.T;cv=[s.expand(CC[j,k])for j,k in D['free_pairs']];assert(CC-D['matrix'].subs(dict(zip(v,cv)),simultaneous=True)).applyfunc(s.expand)==s.zeros(12);assert all(s.expand(cv[j].subs(low))==0 for j in(0,1,6));orbit.append(cv[2])
MM=s.Matrix([[s.diff(q,x)for x in odd]for q in orbit]);EM,pp=DM.from_Matrix(MM).convert_to(s.QQ).rref();EM=EM.to_Matrix();assert len(pp)==6;sharedsol={odd[idx]:s.expand(-sum(EM[row,j]*odd[j]for j in range(9)if j not in pp))for row,idx in enumerate(pp)};expected={v[2]:0,v[3]:0,v[5]:v[4]/2,v[7]:0,v[9]:0,v[10]:v[8]/2};assert all(s.expand((var-expr).subs(sharedsol,simultaneous=True))==0 for var,expr in expected.items());sharedsol=expected
p_shared=s.factor(D['pfaffian'].as_expr().subs(low).subs(sharedsol,simultaneous=True));assert s.expand(p_shared+v[4]*v[8]*(v[4]+v[8]))==0
X=[0,1,2,6,7,9];Y=[3,4,5,8,10,11];cas=[]
assert all(not(q.as_expr().subs(low).free_symbols&{v[11],v[12],v[14]})for q in even)
assert all(not(q.subs(low).free_symbols&{v[11],v[12],v[14]})for q in D['matrix'].extract(X,Y))
assert not(D['pfaffian'].as_expr().subs(low).free_symbols&{v[11],v[12],v[14]})
for case in('all_shared_zero','v2_one'):
 fixed={**low,v[11]:0,v[12]:0,v[14]:0}
 if case=='all_shared_zero':fixed.update(sharedsol);fixed[v[4]]=s.Integer(1);free=[v[8],v[13]]
 else:fixed[v[2]]=s.Integer(1);free=[x for x in odd if x!=v[2]]
 # Substitute the normalized value after the shared linear solutions.
 R,*_=ring(free,s.QQ);values={var:R.from_expr(s.sympify(fixed.get(var,var)).subs(v[4],1)if case=='all_shared_zero'else s.sympify(fixed.get(var,var)))for var in v}
 def evaluate(poly):
  out=R.zero
  for mon,co in poly.terms():
   term=R(co)
   for var,e in zip(v,mon):
    if e:term*=values[var]**e
   out+=term
  return out
 C=[[evaluate(D['ring'].from_expr(q))for q in row]for row in D['matrix'].tolist()];B=[[C[j][k]for k in Y]for j in X];Q=[]
 if case=='v2_one':
  rr=[1,2,4,5];cc=[1,2,4,5];AI=s.Matrix([[B[j][k].as_expr()for k in(0,3)]for j in(0,3)]).inv();assert AI==s.Matrix([[s.Rational(1,2),-1],[-1,-2]])
  S=[[B[j][k]-sum((B[j][a]*R(AI[ia,ib])*B[b][k]for ia,a in enumerate((0,3))for ib,b in enumerate((0,3))),R.zero)for k in cc]for j in rr]
  Q=[S[a][b]*S[c][d]-S[a][d]*S[c][b]for a,c in combinations(range(4),2)for b,d in combinations(range(4),2)]
 else:
  N=s.Matrix([[B[j][k].as_expr()for k in range(3)]for j in range(3)]);det=R.from_expr(N.det());adj=[[R.from_expr(q)for q in row]for row in N.adjugate().tolist()];Q=[B[j+3][k+3]*det-sum((B[j+3][a]*adj[a][c]*B[c][k+3]for a in range(3)for c in range(3)),R.zero)for j in range(3)for k in range(3)]
 Q.extend(evaluate(q)for q in even);P=evaluate(D['pfaffian'])
 def emit(poly):
  den=s.ilcm(1,*[s.Rational(co).q for co in poly.values()])if poly else 1
  return s.sstr((poly*den).as_expr()).replace('**','^'),den
 equations=[emit(q)[0]for q in Q if q];ptext,pden=emit(P);equations.append('z*('+ptext+')-'+str(pden));script='ring T=0,('+','.join(map(str,free))+',z),dp;ideal J='+','.join(equations)+';ideal G=slimgb(J);'
 if case=='all_shared_zero':script+='if(reduce(poly(1),G)!=0){ERROR("Unitexpected");}'
 else:
  target=[v[7],v[9],v[4]-2*v[5],v[8]-2*v[13],v[3]-v[10]+v[13],v[10]**2+v[13]**2,2*v[5]*v[13]+v[10]*v[13]+v[13]**2+v[10]];script+='ideal TARGET='+','.join(emit(R.from_expr(q))[0]for q in target)+';ideal RED=reduce(TARGET,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Targetnotnecessary");}}'
 script+='print("ALLZERO_EXACT_QQ_COVER_PASS");quit;';cas.append(replay(script,case,subdir='finite_three_simple_lambda3_allzero_elimination',marker='ALLZERO_EXACT_QQ_COVER_PASS',timeout=90))
# The actual candidates have j!=0 (PfSS), h=epsilon*j, epsilon=+/-i.
j,h=s.symbols('j h');K=s.QQ_I.frac_field(j);eps=s.I;c=-((eps+1)*j+eps)/2;curve={**low,v[2]:1,v[3]:(eps-1)*j,v[4]:2*c,v[5]:c,v[7]:0,v[8]:2*j,v[9]:0,v[10]:eps*j,v[13]:j};C=D['matrix'].subs(curve,simultaneous=True).applyfunc(s.expand);P=s.factor(D['pfaffian'].as_expr().subs(curve,simultaneous=True));assert not K.from_sympy(s.cancel(P-2*j*(2*j+1+s.I)))
B=DM.from_Matrix(C.extract(X,Y)).convert_to(K);N=B.extract([0,1,2],[0,1,2]);M=B.extract([0,1,2],[3,4,5]);TT=(-N.inv()*M).vstack(DM.eye(3,K));assert(B*TT).is_zero_matrix;highcols=[]
for high in(v[11],v[12],v[14]):
 E=DM.from_Matrix(C.extract(Y,Y).diff(high)).convert_to(K);S=TT.transpose()*E*TT;highcols.append([S.to_list()[a][b]for a,b in((0,1),(0,2),(1,2))])
HH=DM(highcols,(3,3),K).transpose().to_list();assert all(not row[0]for row in HH);assert not(HH[1][1]*HH[2][2]-HH[1][2]*HH[2][1]-K.from_sympy(s.Rational(1,4)))
base=s.Poly(j*(2*j+1+s.I),j,domain=s.QQ_I)
for row in HH:
 for co in row:
  den=s.Poly(co.denom.as_expr(),j,domain=s.QQ_I)
  while den.degree()>0:
   common=den.gcd(base);assert common.degree()>0;den=den.exquo(common)
# Therefore v12=v14=0 uniformly, and v11 is arbitrary.
K2=s.QQ_I.frac_field(j,h);plus=(Z*C.subs({v[11]:h,v[12]:0,v[14]:0}))[:,:6];relations=[[(word//4,word%4,K2.from_sympy(s.expand(plus[word,col])))for word in range(16)if plus[word,col]!=0]for col in range(6)];dims,stages=hilbert(relations,K2,3);assert dims==[1,4,10,21]
# Opposite plus coefficient conjugation transfers the obstruction to epsilon=-i.
minuscurve={var:s.expand(s.sympify(q).xreplace({s.I:-s.I}))for var,q in curve.items()};minus=(Z*D['matrix'].subs({**minuscurve,v[11]:h,v[12]:0,v[14]:0},simultaneous=True))[:,:6]
for a in range(4):
 for b in range(4):
  for col in range(6):assert not K2.from_sympy(s.expand(minus[4*b+a,col]-s.expand(plus[4*a+b,col]).xreplace({s.I:-s.I})))
report={'status':'PASS','scope':'Everylambda3rank-six/PSSnonzerocandidatewithv0=v1=v6=0isexcludedbyuniformH_A3>=21>20;nondomainassumption.','full_primitive_kernel_and_S3_actions':True,'all_shared_orbit_rank':6,'strict_QQ_cases':cas,'normalized_odd_curves':'j=v13!=0, v10=epsilon*j, epsilon=+/-i, v5=-((epsilon+1)*j+epsilon)/2; remaininglinearsasstated','PfSS':'2*j*(2*j+1+epsilon)','high_kernel':'v12=v14=0,v11arbitrary;rank2minorconstant1/4,alldenominatorsunitsonallowedbase','generic_H_A':dims,'stages':stages,'all_fiber_transfer':'Originalsixrelationcolumnspolynomialinj,h;all44x44cubicrelationminorsvanishidentically,soeveryfiberhasH3>=21.','negative_epsilon_transfer':'Oppositealgebraandcoefficientconjugation,bothpreserveHilbertdimensions;all96coefficientidentitieschecked.','limitations':['Onezerootherchartformalunification,wholelowopenindividualfiberregularityandglobalclassificationremainopen.','Independent audit pending;novelty unsearched;finite-threecount30/31.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_allzero_excluded_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS:wholeallzero-lowstratumexcludedbyuniformcubicHilbert>=21',flush=True)
