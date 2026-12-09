"""Exclude all lambda3 candidates with exactly two zero low components."""
import json
from pathlib import Path
from functools import lru_cache
from itertools import permutations,combinations
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix as DM
import verify_scalar_quarter_finite_three_simple_lambda3_grassmann_reduction as base
from scalar_quarter_nonreduced_211_cas import replay
from exact_multivariate_hilbert import hilbert
ROOT=Path(__file__).resolve().parents[1];D=base.D;v=D['symbols'];Q=base.Q;low=[v[j]for j in(0,1,6)];high=[v[j]for j in(11,12,14)];oddidx=[2,3,4,5,7,8,9,10,13];odd=[v[j]for j in oddidx];F=low[0]-low[1]+low[2]
Z=D['frame'];rr=Z.T.rref()[1];ZI=Z[list(rr),:].inv();left=s.Matrix(12,16,lambda j,k:ZI[j,rr.index(k)]if k in rr else 0);low_actions=[]
for perm in permutations(range(3)):
 G=s.zeros(4);G[3,3]=1
 for j,k in enumerate(perm):G[k,j]=1
 T=left*s.kronecker_product(G,G)*Z;assert Z*T==s.kronecker_product(G,G)*Z;CN=T*D['matrix']*T.T;cv=[s.expand(CN[j,k])for j,k in D['free_pairs']];ll=[cv[j]for j in(0,1,6)];assert all(p in low+[-q for q in low]for p in ll);assert len({low.index(p if p in low else-p)for p in ll})==3;low_actions.append(list(map(str,ll)))
assert {tuple(low.index(s.sympify(p,locals=dict(zip(map(str,v),v))))if s.sympify(p,locals=dict(zip(map(str,v),v)))in low else low.index(-s.sympify(p,locals=dict(zip(map(str,v),v))))for p in row)for row in low_actions}==set(permutations(range(3)))
qe=[p.as_expr()for p in Q[2:]];L=s.Matrix([[s.diff(p,x)for x in high]for p in qe]);assert s.expand(L.det()+F**3/16)==0;HS=(L.inv()*s.Matrix([-p.subs(dict.fromkeys(high,0))for p in qe])).applyfunc(s.cancel);assert(L*HS+s.Matrix([p.subs(dict.fromkeys(high,0))for p in qe])).applyfunc(s.cancel)==s.zeros(3,1)
su={v[0]:0,v[1]:0,v[6]:1};R,*rv=ring(odd,s.QQ);value={q:2*R.from_expr(q)for q in odd};value.update({q:R(2*co)for q,co in su.items()});value.update({q:R.from_expr(s.cancel(2*p.subs(su)))for q,p in zip(high,HS)})
def evaluate(p):
 out=R.zero
 for mon,c in p.terms():
  term=R(c)
  for j,e in enumerate(mon):
   if e:term*=value[v[j]]**e
  out+=term
 return out
assert all(evaluate(p)==0 for p in Q)
C=[[evaluate(D['ring'].from_expr(p))for p in row]for row in D['matrix'].tolist()]
@lru_cache(None)
def pf(ids):
 if not ids:return R.one
 return sum(((-1)**(j+1)*C[ids[0]][ids[j]]*pf(ids[1:j]+ids[j+1:])for j in range(1,len(ids))),R.zero)
pp=[pf(tuple(range(6))+(a,b))for a,b in combinations(range(6,12),2)];P=pf(tuple(range(6)));targets=['v2','v3','v7','v4+2*v13','v5-v13','v8-2*v10','v9-v10-v13','2*v13^2-1','2*v10^2+1'];items=[str(p).replace('**','^')for p in pp]+['h*('+str(P).replace('**','^')+')-1'];script='ring r=0,('+','.join(map(str,odd))+',h),dp;option(redSB);option(redTail);ideal J='+','.join(items)+';ideal G=slimgb(J);ideal T='+','.join(targets)+';ideal RED=reduce(T,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Target failed");}}ideal ORIGINAL=reduce(J,G);for(int j=1;j<=ncols(ORIGINAL);j++){if(ORIGINAL[j]!=0){ERROR("Original failed");}}print("TWOZERO_QQ_EXACT_PASS");quit;';cas=replay(script,'twozero_coverage',subdir='finite_three_simple_lambda3_twozero_exclusion',marker='TWOZERO_QQ_EXACT_PASS',timeout=65)
h=s.Symbol('h');K=s.QQ_I

def red(p):
 poly=s.Poly(s.expand(p),h,domain=K);return s.expand(sum(c*s.Rational(1,2)**(m[0]//2)*h**(m[0]%2)for m,c in poly.terms()))
negative=[]
for sign in(1,-1):
 coords={**su,v[2]:0,v[3]:0,v[7]:0,v[13]:h,v[10]:sign*s.I*h,v[5]:h,v[4]:-2*h,v[8]:2*sign*s.I*h,v[9]:(1+sign*s.I)*h};coords.update({q:red(p.subs(coords,simultaneous=True))for q,p in zip(high,HS)});CP=D['matrix'].subs(coords,simultaneous=True).applyfunc(red);KA=s.QQ.algebraic_field(s.sqrt(2),s.I);assert DM.from_Matrix(CP.subs(h,s.sqrt(2)/2).applyfunc(s.expand)).convert_to(KA).rank()==6;Pactual=red(D['pfaffian'].as_expr().subs(coords,simultaneous=True));assert s.expand(Pactual+4*h)==0;W=(Z*CP[:,:6]).applyfunc(s.expand);rel=s.zeros(16,6)
 for j in range(6):
  for row in range(16):
   co=red(W[row,j]);dcount=int(row//4==3)+int(row%4==3);colpar=int(j>=3);power=(dcount+colpar)%2;coeff=co.coeff(h,power);assert s.expand(co-coeff*h**power)==0;exponent=power-dcount-colpar;assert exponent%2==0;rel[row,j]=s.expand(coeff*s.Rational(1,2)**(exponent//2))
 relations=[[(j//4,j%4,K.from_sympy(rel[j,k]))for j in range(16)if rel[j,k]!=0]for k in range(6)];dims,stages=hilbert(relations,K,4);assert dims==[1,4,10,20,36];negative.append({'sign':sign,'all_h_roots':'h^2=1/2;invertiblegeneratorandrelationcolumnscalingsverifiedsymbolically','PfSS':str(Pactual),'dims':dims,'stages':stages,'relations':[[str(q)for q in row]for row in rel.tolist()]})
report={'status':'PASS','scope':'Alllambda3candidateswithEXACTLYtwoofv0,v1,v6zeroareexcludedbyH4=36.','low_S3_actions':low_actions,'high_coefficient_determinant':'-(v0-v1+v6)^3/16','normalized_low':{'v0':0,'v1':0,'v6':1},'QQ_coverage':cas,'target_equations':targets,'excluded_candidates':negative,'limitations':['Onezero/allzeroandlowopenremainingclassification/regularity/fullisoAutopen;30/31finite-threetypescompleted.','Globalclassification,independentaudit,andnoveltysearchopen.']};(ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_twozero_exclusion_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS:wholeexactlytwozerolowboundaryexcludedbyQQcoverageandH4=36',flush=True)
