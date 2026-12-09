from pathlib import Path
import json,itertools,time,heapq,sys
from flint import fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS
st=time.monotonic();p=1000000007;ctx=fmpq_mpoly_ctx.get(('x','y','t'),ordering='lex');zero=ctx.constant(0);one=ctx.constant(1);D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));N=[[fmpq_mpoly(c,ctx)for c in row]for row in D['global_kernel_numerator']];where={pair:i for i,pair in enumerate(PAIRS)};pfids={ix:i for i,ix in enumerate(itertools.combinations(range(12),8))};rows=[];origins=[]
def add_term(row,co,i,j,tail):
 if i==j:return
 if i>j:i,j=j,i;co=-co
 r=where[i,j];key=12*pfids[tail]
 for v,c in enumerate(N[r]):
  if not c:continue
  val=row.get(key+v,zero)+co*c
  if val:row[key+v]=val
  elif key+v in row:del row[key+v]
for S in itertools.combinations(range(12),9):
 for i in S:
  row={}
  for j,sj in enumerate(S):add_term(row,(-1)**j,i,sj,S[:j]+S[j+1:])
  rows.append(row);origins.append(['odd9',S,i])
for S in itertools.combinations(range(12),10):
 for a in range(1,10):
  row={}
  for at,scale in [(a,1),(0,-1)]:
   for b in range(10):
    if b==at:continue
    i,j=sorted((S[at],S[b]));tail=tuple(k for k in S if k!=i and k!=j);add_term(row,scale*(-1)**(at+b+1),i,j,tail)
  rows.append(row);origins.append(['even10',S,a])
assert len(rows)==2574;print('UNIVERSAL_SOURCE_RELATIONS_READY',len(rows),'nnz',sum(map(len,rows)),time.monotonic()-st,flush=True)
colrows={}
for i,row in enumerate(rows):
 for c in row:colrows.setdefault(c,set()).add(i)
versions=[0]*len(rows);heap=[];piv=[];basis=[];updates=0

def best(i):
 row=rows[i]
 if not row:return None
 candidates=[((len(row)-1)*(len(colrows[c])-1),len(colrows[c]),c)for c,a in row.items()if a.is_constant()]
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
 row=rows[i];co=row[c].coeffs()[0];iv=1/co
 if co!=1:row={j:a*iv for j,a in row.items()}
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
  versions[k]+=1;updates+=1;enqueue(k)
 piv.append(c);basis.append({'source_key':c,'weights':{str(j):str(a)for j,a in row.items()}})
 if len(piv)%200==0:print('UNIVERSAL_SOURCE_UNIT_PIVOTS',len(piv),'active_rows',sum(r is not None for r in rows),'seconds',time.monotonic()-st,flush=True)
 if time.monotonic()-st>120:break
assert len(piv)==2574 and not any(r for r in rows if r is not None)
report={'status':'PASS_QQ_ALL2574_CONSTANT_UNIT_UNIVERSAL_SOURCE_ELIMINATIONS','field':'QQ','generated_relations':2574,'constant_unit_pivots':len(piv),'remaining_source_keys':[j for j in range(5940)if j not in set(piv)],'active_relation_rows':sum(r is not None and bool(r)for r in rows),'updates':updates,'seconds':time.monotonic()-st};Path('work/3528_universal_source_precondition_report.json').write_text(json.dumps(report,indent=2,default=int)+'\n');Path('work/3528_universal_source_precondition_basis.json').write_text(json.dumps({'report':report,'basis':basis},default=int)+'\n');print('UNIVERSAL_SOURCE_FINAL',len(piv),report['active_relation_rows'],len(report['remaining_source_keys']),time.monotonic()-st,flush=True)
