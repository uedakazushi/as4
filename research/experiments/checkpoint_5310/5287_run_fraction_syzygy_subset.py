from pathlib import Path
import json,itertools,time,heapq,sys
import sympy as s
from flint import nmod_mpoly_ctx,nmod_mpoly
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS
st=time.monotonic();prime=65537;ctx=nmod_mpoly_ctx.get(('ell',),prime,ordering='lex');zero=ctx.constant(0);ell=s.Symbol('ell');loc={'ell':ell}
D=json.load(open('work/5281_formIII_deviation_coordinates.json'));raw=s.Matrix([[s.sympify(q,locals=loc)for q in row]for row in D['kernel']]);shift=max((int(s.degree(s.fraction(s.cancel(q))[1],ell))for q in raw),default=0)
N=[]
for row in raw.tolist():
 rr=[]
 for q in row:
  P=s.Poly(s.cancel(q*ell**shift),ell,domain=s.QQ);rr.append(ctx.from_dict({m:int(c.p)*pow(int(c.q),-1,prime)%prime for m,c in P.terms()}))
 N.append(rr)
where={pair:i for i,pair in enumerate(PAIRS)};pfids={ix:i for i,ix in enumerate(itertools.combinations(range(12),8))};rows=[]
def add_term(row,co,i,j,tail):
 if i==j:return
 if i>j:i,j=j,i;co=-co
 r=where[i,j];key=12*pfids[tail]
 for v,c in enumerate(N[r]):
  if not c:continue
  val=row.get(key+v,zero)+co*c
  if val:row[key+v]=val
  elif key+v in row:del row[key+v]
ss=D['compact_signs'];fs=D['frame_signs'];allowed={12*pi+j for ix,pi in pfids.items()for j in range(12)if __import__('math').prod(fs[k]for k in ix)*ss[j]==1}
for S in itertools.combinations(range(12),9):
 for i in S:
  row={}
  for j,sj in enumerate(S):add_term(row,(-1)**j,i,sj,S[:j]+S[j+1:])
  if row and next(iter(row))in allowed:assert set(row)<=allowed;rows.append(row)
for S in itertools.combinations(range(12),10):
 for a in range(1,10):
  row={}
  for at,scale in [(a,1),(0,-1)]:
   for b in range(10):
    if b==at:continue
    i,j=sorted((S[at],S[b]));tail=tuple(k for k in S if k!=i and k!=j);add_term(row,scale*(-1)**(at+b+1),i,j,tail)
  if row and next(iter(row))in allowed:assert set(row)<=allowed;rows.append(row)
print('EVEN_UNIVERSAL_RELATIONS',len(rows),'nnz',sum(map(len,rows)),time.monotonic()-st,flush=True)
colrows={}
for i,row in enumerate(rows):
 for c in row:colrows.setdefault(c,set()).add(i)
versions=[0]*len(rows);heap=[];piv=[]
def isunit(a):return bool(a)
def normalize(rr):
 if not rr:return
 k=min(m[0]for a in rr.values()for m in a.monoms())
 if k:
  q=ctx.gen(0)**k
  for j,a in rr.items():rr[j]=a//q
for rr in rows:normalize(rr)

def best(i):
 rr=rows[i];candidates=[((len(rr)-1)*(len(colrows[c])-1),len(colrows[c]),c)for c,a in rr.items()if isunit(a)]
 if not candidates:return None
 q=min(candidates);return q[0],q[2]
def enqueue(i):
 if rows[i]is None:return
 b=best(i)
 if b is not None:heapq.heappush(heap,(b[0],versions[i],i,b[1]))
for i in range(len(rows)):enqueue(i)
while heap:
 score,ver,i,c=heapq.heappop(heap)
 if rows[i]is None or ver!=versions[i]:continue
 b=best(i)
 if b is None:continue
 if b!=(score,c):enqueue(i);continue
 row=rows[i];unit=row[c]
 # Exact divisions by ell monomials, followed by polynomial elimination.
 # Fraction-free elimination over GF(65537)(ell); only a source SUBSET proposal.
 other=list(colrows[c]-{i})
 for k in other:
  rr=rows[k];aa=rr[c];hh=unit.gcd(aa);mult=unit//hh;aa=aa//hh
  for j in list(rr):rr[j]=rr[j]*mult
  for j,a in row.items():
   val=rr.get(j,zero)-aa*a
   if val:
    if j not in rr:colrows.setdefault(j,set()).add(k)
    rr[j]=val
   elif j in rr:del rr[j];colrows[j].discard(k)
  common=next(iter(rr.values()),None)
  if common is not None:
   for aa in rr.values():common=common.gcd(aa)
   if common and not common.is_constant():
    for j,a in rr.items():rr[j]=a//common
  versions[k]+=1;enqueue(k)
 for j in row:colrows[j].discard(i)
 rows[i]=None;versions[i]+=1
 piv.append(c)
 if len(piv)%100==0:print('SOURCE_SUBSET_GF_FIELD_PIVOTS',len(piv),time.monotonic()-st,flush=True)
 if time.monotonic()-st>55:break
 continue
 other=list(colrows[c]-{i})
 for j in rows[i]:colrows[j].discard(i)
 rows[i]=None;versions[i]+=1
 for k in other:
  rr=rows[k]
  if rr is None:continue
  factor=rr[c]
  for j,a in row.items():
   val=rr.get(j,zero)-factor*a
   if val:
    if j not in rr:colrows.setdefault(j,set()).add(k)
    rr[j]=val
   elif j in rr:del rr[j];colrows[j].discard(k)
  normalize(rr);versions[k]+=1;enqueue(k)
 piv.append(c)
 if len(piv)%100==0:print('SOURCE_SUBSET_GF_PIVOTS',len(piv),time.monotonic()-st,flush=True)
 if time.monotonic()-st>55:break
report={'status':'GF_SYZYGY_PROPOSAL_ONLY_NOT_A_QQ_PROOF','pivots':piv,'remaining_source_keys':sorted(allowed-set(piv)),'source_count':len(allowed),'remaining_count':len(allowed)-len(piv),'seconds':time.monotonic()-st}
Path('work/5287_formIII_source_subset.json').write_text(json.dumps(report,indent=2)+'\n');print('SUBSET_PROPOSAL',len(piv),report['remaining_count'],time.monotonic()-st,flush=True)
