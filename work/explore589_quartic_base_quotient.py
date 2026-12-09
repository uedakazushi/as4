exec(open('code/verify_scalar_quarter_cubic_extension.py').read().split("proof=json.loads")[0].replace("ROOT=Path(__file__).resolve().parents[1]","ROOT=Path.cwd()"))
proof=json.loads((ROOT/'research_inputs/scalar_quarter_cubic_extension_derivation.json').read_text());G=[]
for rec in proof['basis'][6:]:
 poly=decode(rec['polynomial']);G.append((poly,max(poly)))
from itertools import product
Pinv=P4.inv();q={}
for word,co in[((1,0,0,1),1),((0,1,1,0),-1)]:
 for w in product(range(2),repeat=4):
  val=K.from_sympy(s.cancel(co*s.prod(Pinv[w[j],word[j]]for j in range(4))))
  if val:q=add(q,{w:val})
def normal(p):
 p=dict(p);out={}
 while p:
  w=max(p);co=p[w];hit=None
  for j,(pol,lm)in enumerate(G):
   for k in range(len(w)-len(lm)+1):
    if w[k:k+len(lm)]==lm:hit=(j,w[:k],w[k+len(lm):]);break
   if hit:break
  if hit:
   j,l,r=hit;p=add(p,ctx(G[j][0],l,r),-co)
  else:out[w]=p.pop(w)
 return out
q=normal(q);print('Q',[(w,str(v))for w,v in q.items()],flush=True)
queue=[];seen=set()
def include(pol):
 lm=max(pol);co=pol[lm];assert unit(co);pol={w:v/co for w,v in pol.items()};j=len(G);G.append((pol,lm));print('ADD',j,lm,'TERMS',len(pol),flush=True)
 for a,b in[(a,j)for a in range(j+1)]+[(j,a)for a in range(j)]:
  la,lb=G[a][1],G[b][1]
  for ov in range(1,min(len(la),len(lb))):
   key=(a,b,ov)
   if la[-ov:]==lb[:ov]and key not in seen:queue.append(key);seen.add(key)
include(q)
import time
start=time.monotonic()
while queue and time.monotonic()-start<30:
 a,b,ov=queue.pop(0);la,lb=G[a][1],G[b][1];pol=normal(add(ctx(G[a][0],r=lb[ov:]),ctx(G[b][0],l=la[:-ov]),-K.one))
 if pol:include(pol)
print('COMPLETE',not queue,'COUNT',len(G),'TIME',time.monotonic()-start,flush=True)
Path('work/589_quartic_quotient.json').write_text(json.dumps({'completed':not queue,'Q':[(w,str(v))for w,v in q.items()],'basis':[[(w,str(v))for w,v in pol.items()]for pol,lm in G]},indent=2)+'\n')
