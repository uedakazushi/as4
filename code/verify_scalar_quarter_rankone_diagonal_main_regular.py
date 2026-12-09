"""All values of an explicit diagonal main AS4 chart, via normal quadrics and dual descent.

This is existence on a specified open chart, not full D0 candidate coverage.
"""
import json
from pathlib import Path
import sympy as s
from itertools import product
from functools import lru_cache
from scalar_quarter_rankone_diagonal_main_native import build_model
from scalar_quarter_localized_native_quotient import unit_quotient
from scalar_quarter_rankone_diagonal_main_isomorphisms import certify_isomorphisms
from scalar_quarter_fixed_projection_kernel import LEFT
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_rankone_diagonal_main_regular'
data=build_model();K=data['K'];u,A,B=data['u'],data['A'],data['B'];tau=data['tau'];Delta=data['Delta'];H=data['H'];R=data['R'];CM=data['CM'];frame=data['frame'];rels=data['relations']
allowed=K(u*tau*(tau+1)*B*Delta*H*(A+tau*tau)).real;trace=[]
def goodpoly(pp):
 assert pp
 while pp.total_degree()>0:
  gg=pp.gcd(allowed);assert gg.total_degree()>0,('Unexpectedlocalizationfactor',str(pp));pp=pp//gg

def unit(co):goodpoly(co.den);goodpoly(co.real*co.real+co.imag*co.imag)
def quotient(rows,ncols,K):return unit_quotient(rows,ncols,K,allowed,trace)
# Every original relation has only declared localization denominators.
for row in R.data:
 for co in row:goodpoly(co.den)
data2={col:{4*j+k:co for j,k,co in rel} for col,rel in enumerate(rels)};m2,f2,p2=quotient(data2,16,K);assert len(f2)==10;print('MAIN_NATIVE_A2_PASS',flush=True)
data3={}
for i in range(4):
 for ell,rel in enumerate(rels):
  row={}
  for j,k,co in rel:
   for t,coef in m2[4*i+j].items():row[4*t+k]=row.get(4*t+k,K.zero)+co*coef
  data3[6*i+ell]={j:co for j,co in row.items() if co}
m3,f3,p3=quotient(data3,40,K);assert len(f3)==20;print('MAIN_NATIVE_A3_PASS',flush=True)
def word3(i,j,k):
 out={}
 for t,co in m2[4*i+j].items():
  for z,coef in m3[4*t+k].items():out[z]=out.get(z,K.zero)+co*coef
 return [out.get(z,K.zero) for z in range(20)]
def addcol(term,ls,lt):
 out=[];i,j=term
 for letter in range(4):
  rr=word3(i,j,letter);ll=word3(letter,i,j);lam=K(ls if letter<2 else lt);out.extend(a-lam*b for a,b in zip(rr,ll))
 return out

ii=K(s.I);alpha=ii*K(A+B*(tau+1)+tau*tau)/(2*K(H));beta=-ii*K(B*(tau-A))/(2*K(H));gamma=-ii*K(Delta)/K(A+tau*tau);delta=ii*K(B*(tau-A))/K(A+tau*tau)
normal_quadrics=[]
for name,terms,ls,lt,coefs in [('F',[(1,0),(2,3),(3,2)],1,-1,[K.one,alpha,beta]),('iF',[(1,3),(2,0),(2,1)],s.I,-s.I,[K.one,gamma,delta])]:
 cols=[addcol(term,ls,lt) for term in terms]
 assert all(not sum((co*col[j] for co,col in zip(coefs,cols)),K.zero) for j in range(80))
 for co in coefs:goodpoly(co.den)
 normal_quadrics.append({'name':name,'terms':terms,'coefficients':[str(s.factor(K.to_sympy(co))) for co in coefs]})
print('MAIN_ALL_FIBER_NORMAL_QUADRICS_PASS',flush=True)
# Full finite quadratic dual, using the original relation annihilator.
Erels=[[(j,k,m2[4*j+k].get(col,K.zero)) for j,k in product(range(4),repeat=2) if m2[4*j+k].get(col,K.zero)] for col in range(10)];mult={i:{i:K.one} for i in range(4)};dims=[1,4]
for n in range(2,6):
 rows={}
 for pre in range(dims[n-2]):
  for ell,rel in enumerate(Erels):
   row={}
   for i,j,co in rel:
    for k,c in mult[4*pre+i].items():row[4*k+j]=row.get(4*k+j,K.zero)+co*c
   row={j:co for j,co in row.items() if co}
   if row:rows[10*pre+ell]=row
 mult,free,piv=quotient(rows,4*dims[n-1],K);dims.append(len(free));print('MAIN_ALL_FIBER_DUAL_DEGREE_PASS',n,len(free),flush=True)
assert dims==[1,4,6,4,1,0]
# Original W, independent cyclic identity, and the outer pairing rank at all values.
W=frame*CM*frame.transpose();w=[co for row in W.data for co in row];assert all(not(w[j]+ii*w[LEFT[j]]) for j in range(256))
outer={j:{k:co for k,co in enumerate(w[64*j:64*(j+1)]) if co} for j in range(4)};_,free,piv=quotient(outer,64,K);assert len(piv)==4
print('MAIN_ALL_FIBER_FROBENIUS_DUAL_PASS',flush=True)
words=list(product(range(3,-1,-1),repeat=2))+[(5,),(4,)];rows=[]
for col in range(6):rows.append([R.data[4*w[0]+w[1]][col] if len(w)==2 else K.zero for w in words])
for terms,z in [({(1,0):K.one,(2,3):alpha,(3,2):beta},4),({(1,3):K.one,(2,0):gamma,(2,1):delta},5)]:rows.append([terms.get(w,K.zero) if len(w)==2 else K(-int(w==(z,))) for w in words])
piv=[];norms=[]
for col in range(18):
 row=next((j for j in range(len(piv),8) if rows[j][col]),None)
 if row is None:continue
 k=len(piv);rows[k],rows[row]=rows[row],rows[k];value=rows[k][col];unit(value);norms.append(value);rows[k]=[v/value for v in rows[k]]
 for j in range(8):
  if j==k:continue
  co=rows[j][col]
  if co:rows[j]=[a-co*b for a,b in zip(rows[j],rows[k])]
 piv.append(col)
 if len(piv)==8:break
assert len(piv)==8
rules={words[p]:{words[j]:-rows[k][j] for j in range(p+1,18) if rows[k][j]} for k,p in enumerate(piv)};assert set(rules)=={(3,2),(3,1),(3,0),(2,3),(2,1),(2,0),(1,1),(1,0)}
for z,ls,lt in [(4,K.one,-K.one),(5,ii,-ii)]:
 for letter in range(4):rules[z,letter]={(letter,z):ls if letter<2 else lt}
rules[5,4]={(4,5):-K.one}
@lru_cache(None)
def reduceword(word):
 for j in range(len(word)-1):
  lead=word[j:j+2]
  if lead not in rules:continue
  out={}
  for middle,co in rules[lead].items():
   for target,cc in reduceword(word[:j]+middle+word[j+2:]).items():out[target]=out.get(target,K.zero)+co*cc
  return {w:co for w,co in out.items() if co}
 return {word:K.one}
def nf(polynomial):
 out={}
 for word,co in polynomial.items():
  for target,cc in reduceword(word).items():out[target]=out.get(target,K.zero)+co*cc
 return {w:co for w,co in out.items() if co}
critical=[]
for i,j,k in product(range(6),repeat=3):
 if (i,j) not in rules or (j,k) not in rules:continue
 overlap={}
 for w,co in rules[i,j].items():overlap[w+(k,)]=overlap.get(w+(k,),K.zero)+co
 for w,co in rules[j,k].items():overlap[(i,)+w]=overlap.get((i,)+w,K.zero)-co
 remainder=nf(overlap);assert not remainder,([i,j,k],[(w,str(K.to_sympy(co))) for w,co in remainder.items()]);critical.append([i,j,k]);print('MAIN_PBW_LIFT_OVERLAP_PASS',i,j,k,flush=True)

for co in [co for rhs in rules.values() for co in rhs.values()]:goodpoly(co.den)
primal_factors=set();pbw_factors=set()
for output,values in [(primal_factors,trace),(pbw_factors,norms)]:
 for co in values:
  unit(co)
  for pp in [co.real*co.real+co.imag*co.imag,co.den]:
   for fac,multiplicity in pp.factor()[1]:output.add(str(fac))
isomorphisms=certify_isomorphisms(data)
report={'status':'PASS','scope':'Explicit three-parameter open AS4 chart within D0;no full candidate coverage. Full isomorphisms/Aut within this open chart.',
 'parameters':'tau=u+1,tau!=0,+/-1; B*Delta*H*(A+tau²)!=0; Delta=tau³+tau(A+B)-AB,H=AB+A+B+tau². A may be zero; no other exceptions.',
 'canonical_kernel_values':{'0':'A','1':'B','2':'tau','5':'1','6':'-[A(B+1)+B(tau²+tau+1)+tau²]/Delta','10':'B','11':'1','other':'0'},
 'relations':[[[int(i),int(j),str(s.factor(K.to_sympy(co)))] for i,j,co in rel] for rel in rels],
 'full_isomorphisms_and_Aut':isomorphisms,
 'normal_quadrics':normal_quadrics,'normality':'q1*S=S*q1,q1*T=-T*q1;q2*S=i*S*q2,q2*T=-i*T*q2. All original cubic quotient identities checked uniformly with only declared unit pivots.',
 'PBW_lift':{'alphabet':['a','b','c','d','z1','z2'],'weights':[1,1,1,1,2,2],'order':'weighteddegree,thenordinarywordlength,thenlex a<b<c<d<z1<z2','critical_words':critical,'rules':[{'lead':list(lead),'rhs':[[list(word),str(s.factor(K.to_sympy(co)))] for word,co in rhs.items()]} for lead,rhs in rules.items()]},
 'quotient_Hilbert':'H_B=(1+t)²/(1-t)²,from8quadraticPBWleadingwords dc,db,da,cd,cb,ca,bb,ba. OriginalA hasPBWbasis normalwords(B)*z1^i*z2^j;henceH_A=(1-t)^-4andq1/q2formregularnormalizingsequence.',
 'dual_Hilbert':dims,'dual_Frobenius':'Originalrank6factorizationandouterrank4unitpivots;quadraticdualequalsquarticapolarFrobeniusalgebra.',
 'Koszul_argument':'No unsupported Koszul ascent: originalA isquadratic andq1/q2regularnormal;Goetzdualnormalquadriclemma produces B! -> A! with2normalquadrics. B isquadraticPBWsoB!Koszul; H_B!=(1+t)²/(1-t)² andH_A!=(1+t)^4forcebothdualquadricsregularbylowestnonzeroannihilatordegree. Cassidy-SheltonnormalregularquadricDESCENT givesA!Koszul,henceAAS4/Koszul. FrobeniusdualhasH14641.',
 'primal_dual_and_outer_unit_pivot_norm_factors':sorted(primal_factors),'verified_quotient_pivots':len(trace),'PBW_pivot_norm_factors':sorted(pbw_factors),
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
 'limitations':['Six proposed linear necessary conditions for all D0 candidates remain unproved;D1/openotherpencils/globalclassificationremain.','No claim at excluded divisor values;they must be separately classified,not called nonregular by this certificate.','Independent audit and novelty investigation pending.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS DIAGONAL_MAIN_ALL_OPEN_VALUES_AS4_FULL_ISO_AUT_NORMAL_PBW_DUAL_DESCENT',flush=True)
