"""Find four cheap quotient relations at a control point; not a char0 proof."""
from pathlib import Path
from functools import lru_cache
import json,time,itertools
from flint import fmpz_mpoly_ctx,fmpz_mpoly,nmod_mat
start=time.monotonic();pc=fmpz_mpoly_ctx.get(('k','tau'));model=json.load(open('work/6051_compact_GB_candidate_degree4.json'));priority=model['variable_priority'];prime=1009
@lru_cache(None)
def key(m):return(sum(m),tuple(-m[j]for j in reversed(priority)))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def divides(a,b):return all(x<=y for x,y in zip(a,b))
G=[];LM=[]
for row in model['generators']:
 g={tuple(m):int(fmpz_mpoly(p,pc)(8,9))%prime for m,p in row};lm=max(g,key=key);lc=g[lm];assert lc;inv=pow(lc,-1,prime);g={m:c*inv%prime for m,c in g.items()if c};G.append(g);LM.append(lm)
M4={tuple(w.count(i)for i in range(9))for w in itertools.combinations_with_replacement(range(9),4)};RED={}
for j,lm in enumerate(LM):
 for m in M4:
  if m not in RED and divides(lm,m):RED[m]=(j,sub(m,lm))
cases=[]
for i in range(37):
 for j in range(i):
  lc=tuple(max(x,y)for x,y in zip(LM[i],LM[j]))
  if sum(lc)!=4 or all(min(x,y)==0 for x,y in zip(LM[i],LM[j])):continue
  si,sj=sub(lc,LM[i]),sub(lc,LM[j]);f={add(m,si):c for m,c in G[i].items()}
  for m,c in G[j].items():
   at=add(m,sj);f[at]=(f.get(at,0)-c)%prime
   if not f[at]:del f[at]
  track=[0]*4;steps=0;work=0;maximum=len(f)
  while f:
   reducible=[m for m in f if m in RED]
   if not reducible:break
   m=max(reducible,key=key);r,shift=RED[m];c=f.pop(m)
   if r>=37:assert not any(shift);track[r-37]=(track[r-37]+c)%prime
   for mm,co in G[r].items():
    if mm==LM[r]:continue
    at=add(mm,shift);f[at]=(f.get(at,0)-c*co)%prime
    if not f[at]:del f[at]
   steps+=1;work+=len(G[r])-1;maximum=max(maximum,len(f))
  assert not f,('POINT_SPOLY_NOT_ZERO',j,i)
  cases.append({'pair':[i,j],'quartic_coefficients':track,'reductions':steps,'coefficient_updates':work,'maximum_w_terms':maximum})
rank=0;selected=[]
for row in sorted(cases,key=lambda d:(d['coefficient_updates'],d['maximum_w_terms'],d['reductions'])):
 if not any(row['quartic_coefficients']):continue
 rr=nmod_mat([s['quartic_coefficients']for s in selected]+[row['quartic_coefficients']],prime).rank()
 if rr>rank:selected.append(row);rank=rr
 if rank==4:break
assert rank==4;det=nmod_mat([r['quartic_coefficients']for r in selected],prime).det();assert det;report={'status':'FOUR_INDEPENDENT_GF_POINT_QUARTIC_RELATIONS_SELECTED_NOT_CHAR0_PROOF','prime':prime,'point':[8,9],'all_degree4_pairs_tested':len(cases),'selected':selected,'coefficient_matrix_determinant_mod_prime':int(det),'all_cases':cases,'proof_strategy':'Nativechar0NF0ofthefourselectedS-pairs, TRACKallfourquarticdivisioncoefts. EachS belongsoldQidealsinceG2/G3alreadyoldQ; zeroNFgiveslinearrelation C_row*G4 inoldQ. Nonzero4x4det ⇒allfourG4 belongoldQ. ThennativeNFresidual0 provesA0membership WITHOUT fullGB4/confluence/rankupper. Pointselectoronly; nativeallcoeftrelations+rankrequired.','seconds':time.monotonic()-start};Path('work/6061_four_quartic_relation_selection.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'pairs',[(r['pair'],r['reductions'],r['coefficient_updates'])for r in selected],'det',int(det),'seconds',report['seconds'],flush=True)
