import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from itertools import product
from functools import lru_cache
ns={};exec(Path('work/2054_diagonal_zero_native_main.py').read_text(),ns);K=ns['K'];R=ns['R'];u,A,B=ns['u'],ns['A'],ns['B'];tau=u+1;Delta=ns['Delta'];H=A*B+A+B+tau*tau;ii=K(s.I)
alpha=ii*K(A+B*(tau+1)+tau*tau)/(2*K(H));beta=-ii*K(B*(tau-A))/(2*K(H));gamma=-ii*K(Delta)/K(A+tau*tau);delta=ii*K(B*(tau-A))/K(A+tau*tau)
words=list(product(range(3,-1,-1),repeat=2))+[(5,),(4,)];rows=[]
for col in range(6):rows.append([R.data[4*w[0]+w[1]][col] if len(w)==2 else K.zero for w in words])
for terms,z in [({(1,0):K.one,(2,3):alpha,(3,2):beta},4),({(1,3):K.one,(2,0):gamma,(2,1):delta},5)]:rows.append([terms.get(w,K.zero) if len(w)==2 else K(-int(w==(z,))) for w in words])
piv=[];norms=[]
for col in range(18):
 row=next((j for j in range(len(piv),8) if rows[j][col]),None)
 if row is None:continue
 k=len(piv);rows[k],rows[row]=rows[row],rows[k];value=rows[k][col];norms.append(value);rows[k]=[v/value for v in rows[k]]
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
pivot_factors=set();denominator_factors=set()
for co in norms:
 for pp in [co.real*co.real+co.imag*co.imag,co.den]:
  if pp:
   for fac,multiplicity in pp.factor()[1]:pivot_factors.add(str(fac))
for co in [co for rhs in rules.values() for co in rhs.values()]:
 for fac,multiplicity in co.den.factor()[1]:denominator_factors.add(str(fac))
report={'status':'PASS','scope':'Exact generic-field PBW lift;uniformity requires checking every recorded factor against declared open domain','critical_words':critical,'pivot_norm_factors':sorted(pivot_factors),'rule_denominator_factors':sorted(denominator_factors),'rules':[{'lead':list(lead),'rhs':[[list(w),str(s.factor(K.to_sympy(co)))] for w,co in rhs.items()]} for lead,rhs in rules.items()]};Path('work/2057_diagonal_zero_native_PBW_lift.json').write_text(json.dumps(report,indent=2)+'\n');print('MAIN_PBW_LIFT_ALL_PASS',len(critical),pivot_factors,denominator_factors,flush=True)
