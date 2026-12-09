import json,time,heapq,resource
resource.setrlimit(resource.RLIMIT_AS,(1024**3,1024**3))
from pathlib import Path
import sympy as s
u=s.Symbol('u');K=s.QQ_I.frac_field(u);ii=K.from_sympy(s.I);D=json.loads(Path('work/508_ten_relations.json').read_text());P=s.Matrix([[1/u,s.I/u,0,0],[1-s.I,s.I-1,0,0],[0,0,1,0],[0,0,0,1]]);RR=s.Matrix([[s.sympify(v,locals={'u':u})for v in row]for row in D['relations']]);QQ=s.kronecker_product(P.inv(),P.inv());RR=(RR*QQ.T).applyfunc(s.cancel);D['relations']=[[str(v)for v in RR.row(j)]for j in range(6)];
start=time.monotonic();G=[];trace=[];queue=[];seen=set()
def add(p,q,scale=K.one):
 r=dict(p)
 for w,c in q.items():
  val=r.get(w,K.zero)+scale*c
  if val:r[w]=val
  else:r.pop(w,None)
 return r
def ctx(p,left=(),right=()):return{left+w+right:c for w,c in p.items()}
def normal(p):
 p=dict(p);out={};steps=[]
 while p:
  w=max(p);c=p[w];choice=None
  for j,(gg,lm)in enumerate(G):
   for pos in range(len(w)-len(lm)+1):
    if w[pos:pos+len(lm)]==lm:choice=(j,w[:pos],w[pos+len(lm):]);break
   if choice:break
  if choice:
   j,l,r=choice;p=add(p,ctx(G[j][0],l,r),-c);steps.append((j,l,r,c))
  else:out[w]=p.pop(w)
 return out,steps
def addpoly(p,source,steps):
 lm=max(p);lc=p[lm];p={w:c/lc for w,c in p.items()};idx=len(G);G.append((p,lm));trace.append({'source':source,'reductions':[(j,l,r,str(c))for j,l,r,c in steps],'normalizing_coefficient':str(lc),'polynomial':[(w,str(c))for w,c in p.items()]});print('NEW',idx,'DEGREE',len(lm),'TERMS',len(p),'ELAPSED',round(time.monotonic()-start,2),flush=True)
 for a,b in[(j,idx)for j in range(idx+1)]+[(idx,j)for j in range(idx)]:
  la,lb=G[a][1],G[b][1]
  for ov in range(1,min(len(la),len(lb))):
   deg=len(la)+len(lb)-ov;key=(a,b,ov)
   if deg<=14 and la[-ov:]==lb[:ov]and key not in seen:heapq.heappush(queue,(deg,a,b,ov));seen.add(key)
for j,row in enumerate(D['relations']):
 p={(a,b):K.from_sympy(s.cancel(s.sympify(row[4*a+b],locals={'u':u})))for a in range(4)for b in range(4)if row[4*a+b]!='0'};p,steps=normal(p)
 if p:addpoly(p,{'original_relation':j},steps)
completed=True
while queue:
 if time.monotonic()-start>70:completed=False;break
 deg,a,b,ov=heapq.heappop(queue);la,lb=G[a][1],G[b][1];p=add(ctx(G[a][0],right=lb[ov:]),ctx(G[b][0],left=la[:-ov]),-K.one);p,steps=normal(p)
 if p:addpoly(p,{'overlap':[a,b,ov]},steps)
 print('PAIR',deg,a,b,ov,'QUEUE',len(queue),flush=True)if p else None
out={'complete_through_degree14':completed,'elapsed':time.monotonic()-start,'basis':trace,'change_of_basis':str(P)};Path('work/581_nc_cubic_coordinates.json').write_text(json.dumps(out,indent=2)+'\n');print('RESULT',completed,'GB',len(G),'MAX_DEGREE',max(len(lm)for _,lm in G),'LEADING',[lm for _,lm in G],flush=True)
