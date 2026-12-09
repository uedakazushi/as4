import sys,time,json
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from itertools import product,permutations
K=s.QQ_I

def complete(original,order,seconds=6,max_basis=80,max_degree=10):
 rank={x:j for j,x in enumerate(order)};key=lambda w:(len(w),tuple(rank[x] for x in w));G=[];queue=[];start=time.monotonic();ambiguities=0
 def add(p,q,c=K.one):
  r=dict(p)
  for w,v in q.items():
   vv=r.get(w,K.zero)+c*v
   if vv:r[w]=vv
   else:r.pop(w,None)
  return r
 def ctx(p,l=(),r=()):return {l+w+r:co for w,co in p.items()}
 def nf(p):
  p=dict(p);out={}
  while p:
   if time.monotonic()-start>seconds:raise TimeoutError
   w=max(p,key=key);co=p[w];hit=None
   for j,(poly,lm) in enumerate(G):
    for k in range(len(w)-len(lm)+1):
     if w[k:k+len(lm)]==lm:hit=(j,w[:k],w[k+len(lm):]);break
    if hit:break
   if hit:
    j,l,r=hit;p=add(p,ctx(G[j][0],l,r),-co)
   else:out[w]=p.pop(w)
  return out
 def append(p):
  p=nf(p)
  if not p:return
  lm=max(p,key=key);lc=p[lm];p={w:co/lc for w,co in p.items()};index=len(G)
  if index>=max_basis or len(lm)>max_degree:raise OverflowError
  G.append((p,lm))
  for j,(q,la) in enumerate(G):
   for ii,jj in [(index,j),(j,index)] if j!=index else [(index,index)]:
    pp,aa=G[ii];qq,bb=G[jj]
    for ov in range(1,min(len(aa),len(bb))):
     if aa[-ov:]==bb[:ov]:queue.append((max(len(aa),len(bb))+min(len(aa),len(bb))-ov,ctx(pp,r=bb[ov:]),ctx(qq,l=aa[:-ov])))
    if ii!=jj:
     for pos in range(len(aa)-len(bb)+1):
      if aa[pos:pos+len(bb)]==bb:queue.append((len(aa),pp,ctx(qq,aa[:pos],aa[pos+len(bb):])))
 for p in original:append(p)
 while queue:
  queue.sort(key=lambda x:x[0],reverse=True);_,p,q=queue.pop();append(add(p,q,-K.one));ambiguities+=1
 # Verify all original relations separately. Every new polynomial was a reduced ambiguity.
 assert all(not nf(p) for p in original)
 forbidden=[lm for p,lm in G];minimal=[f for f in forbidden if not any(g!=f and any(f[j:j+len(g)]==g for j in range(len(f)-len(g)+1)) for g in forbidden)]
 return G,minimal,ambiguities

def hs(forbidden):
 t=s.Symbol('t');states=sorted({()}|{w[:j] for w in forbidden for j in range(1,len(w))},key=lambda w:(len(w),w));idx={w:j for j,w in enumerate(states)};adj=s.zeros(len(states))
 for w in states:
  for c in range(4):
   v=w+(c,)
   if any(v[-len(f):]==f for f in forbidden if len(f)<=len(v)):continue
   dest=max((p for p in states if len(p)<=len(v) and (not p or v[-len(p):]==p)),key=len);adj[idx[w],idx[dest]]+=1
 return s.factor((s.eye(len(states))-t*adj).inv()[idx[()],:].dot(s.ones(len(states),1)))
if __name__=='__main__':
 from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS
 rec=json.load(open('work/1896_balanced_rank1_sample.json'));D=reconstruct([s.sympify(q,locals=dict(zip(['a','b','c','d'],Y))) for q in rec['quadrics']]);vals={0:1,1:1,8:1,11:-1};C=s.zeros(12)
 for co,(j,k) in zip(D['kernel']*s.Matrix([vals.get(j,0) for j in range(12)]),PAIRS):C[j,k]=co;C[k,j]=-co
 R=(D['frame']*C[:,:6]*C[:6,:6].inv()).applyfunc(s.expand);original=[{(j,k):K.from_sympy(s.expand(R[4*j+k,col])) for j,k in product(range(4),repeat=2) if R[4*j+k,col]!=0} for col in range(6)]
 extra=[{(0,1):K.one,(1,0):-K.one},{(2,2):K.one,(3,3):-K.one},{(2,0):K.one,(1,3):K.from_sympy(s.I)},{(0,0):K.one}];stage=int(sys.argv[1]);out=[]
 for order in permutations(range(4)):
  try:
   G,forbid,amb=complete(original+extra[:stage],order);H=hs(forbid);rec={'stage':stage,'order':list(order),'H':str(H),'basis_size':len(G),'ambiguities':amb,'forbidden':[list(w) for w in forbid],'basis':[[[[*w],str(K.to_sympy(co))] for w,co in p.items()] for p,lm in G]};print('COMPLETE',stage,order,'basis',len(G),'maxdegree',max(map(len,forbid)),'HS',H,flush=True);out.append(rec);break
  except (TimeoutError,OverflowError) as e:print('BOUNDED_FAILURE',stage,order,type(e).__name__,flush=True)
 Path(f'work/1914_rank1_completion_stage{stage}.json').write_text(json.dumps(out,indent=2)+'\n')
