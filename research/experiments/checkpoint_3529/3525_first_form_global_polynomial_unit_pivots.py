from pathlib import Path
import json,itertools,functools,heapq,time,sys
from flint import nmod_mpoly,nmod_mpoly_ctx
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS
st=time.monotonic();p=int(sys.argv[1])if len(sys.argv)>1 else 1000000007
budget=float(sys.argv[2])if len(sys.argv)>2 else 120
D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));ctx=nmod_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('x','y','t'),p,ordering='lex');pc=nmod_mpoly_ctx.get(('x','y','t'),p,ordering='lex');v=ctx.gens()[:12];zero=ctx.constant(0);C=[[zero for j in range(12)]for i in range(12)]
for row,(i,j)in enumerate(PAIRS):C[i][j]=sum((nmod_mpoly(c,ctx)*v[k]for k,c in enumerate(D['global_kernel_numerator'][row])if c!='0'),zero);C[j][i]=-C[i][j]
@functools.cache
def pf(ix):
 if not ix:return ctx.constant(1)
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
def column(q):
 dd={}
 for m,c in q.to_dict().items():
  key=sum(int(m[i])<<(4*i)for i in range(12));dd.setdefault(key,{})[tuple(m[12:])]=int(c)
 return{k:pc.from_dict(c)for k,c in dd.items()}
Pf=[pf(ix)for ix in itertools.combinations(range(12),8)];cols=[]
for q in Pf:
 co=column(q)
 for j in range(12):cols.append({key+(1<<(4*j)):c for key,c in co.items()})
P=pf(tuple(range(6)));targetids=list(range(len(cols),len(cols)+3))
for row in D['linear_rows']:
 L=sum((nmod_mpoly(c,ctx)*v[j]for j,c in enumerate(row)if c!='0'),zero);cols.append(column(P*L*v[11]))
source_count=5940;rows={}
for j,col in enumerate(cols):
 for r in col:rows.setdefault(r,set()).add(j)
print('GLOBAL_POLYNOMIAL_M5_READY','sources',source_count,'rows',len(rows),'nnz',sum(map(len,cols)),'Pf_terms',sum(map(len,Pf)),'seconds',time.monotonic()-st,flush=True)
# Constant parameter pivots only: every such step is valid over GF(p)[x,y,t].
versions=[0]*len(cols);heap=[];pivotseq=[];updates=0;mulcount=0;maxdegree=0

def best(j):
 col=cols[j]
 if not col:return None
 cand=None
 for r,c in col.items():
  if c.is_constant():
   score=(len(col)-1)*(len(rows[r])-1);key=(score,len(rows[r]),r)
   if cand is None or key<cand[0]:cand=(key,r)
 return None if cand is None else(cand[0][0],cand[1])
def enqueue(j):
 if j>=source_count or cols[j]is None:return
 b=best(j)
 if b is not None:heapq.heappush(heap,(b[0],versions[j],j,b[1]))
for j in range(source_count):enqueue(j)
elim_start=time.monotonic();reason=''
while heap:
 if time.monotonic()-elim_start>budget:reason='TIME_BUDGET';break
 cost,version,j,r=heapq.heappop(heap)
 if cols[j]is None or version!=versions[j]:continue
 b=best(j)
 if b is None:continue
 if b!=(cost,r):enqueue(j);continue
 pivot=cols[j];co=int(pivot[r].coeffs()[0]);inverse=pow(co,-1,p)
 if co!=1:pivot={rr:c*inverse for rr,c in pivot.items()}
 others=list(rows[r]-{j})
 for rr in cols[j]:rows[rr].discard(j)
 cols[j]=None;versions[j]+=1
 for k in others:
  col=cols[k]
  if col is None:continue
  factor=col[r]
  for rr,c in pivot.items():
   val=col.get(rr,pc.constant(0))-factor*c;mulcount+=1
   if val:
    if rr not in col:rows.setdefault(rr,set()).add(k)
    col[rr]=val
   elif rr in col:del col[rr];rows[rr].discard(k)
  versions[k]+=1;updates+=1;enqueue(k)
 pivotseq.append([j,r,co])
 if len(pivotseq)%50==0:
  tl=[len(cols[k])for k in targetids];maxdegree=max((c.total_degree()for k in targetids for c in cols[k].values()),default=0)
  print('GLOBAL_UNIT_PIVOT',len(pivotseq),'targets',tl,'target_max_degree',maxdegree,'updates',updates,'seconds',time.monotonic()-st,flush=True)
  if maxdegree>120:reason='TARGET_DEGREE_LIMIT';break
 if all(not cols[k]for k in targetids):reason='ALL_TARGETS_ZERO';break
if not reason:reason='NO_CONSTANT_PIVOTS'
report={'status':'GF_GLOBAL_PARAMETER_POLYNOMIAL_UNIT_PIVOT_DISCOVERY_NOT_QQ_PROOF','prime':p,'reason':reason,'pivots':len(pivotseq),'remaining_target_terms':[len(cols[k])for k in targetids],'remaining_target_coefficient_terms':[sum(len(c)for c in cols[k].values())for k in targetids],'maximum_target_parameter_degree':max((c.total_degree()for k in targetids for c in cols[k].values()),default=0),'active_source_columns':sum(c is not None for c in cols[:source_count]),'updates':updates,'polynomial_products':mulcount,'seconds':time.monotonic()-st};Path('work/3525_global_unit_pivot_report.json').write_text(json.dumps(report,indent=2,default=int)+'\n');Path('work/3525_global_unit_pivot_sequence.json').write_text(json.dumps({'prime':p,'sequence':pivotseq},default=int)+'\n');print('GLOBAL_UNIT_FINAL',report,flush=True)
