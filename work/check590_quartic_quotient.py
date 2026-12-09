exec(open('work/explore589_quartic_base_quotient.py').read().split('queue=[]')[0])
co=q[max(q)];G.append(({w:v/co for w,v in q.items()},max(q)))
count=0
for a,(pol,la)in enumerate(G):
 for b,(pol2,lb)in enumerate(G):
  for pos in range(len(la)-len(lb)+1):
   if a!=b and la[pos:pos+len(lb)]==lb:assert not normal(add(pol,ctx(pol2,la[:pos],la[pos+len(lb):]),-K.one));count+=1
  for ov in range(1,min(len(la),len(lb))):
   if la[-ov:]==lb[:ov]:assert not normal(add(ctx(pol,r=lb[ov:]),ctx(pol2,l=la[:-ov]),-K.one));count+=1
forbidden=[lm for _,lm in G];states=sorted({()}|{w[:j]for w in forbidden for j in range(1,len(w))},key=lambda w:(len(w),w));idx={w:j for j,w in enumerate(states)};adj=s.zeros(len(states))
for w in states:
 for c in range(2):
  v=w+(c,)
  if any(v[-len(f):]==f for f in forbidden if len(f)<=len(v)):continue
  dest=max((p for p in states if len(p)<=len(v)and(not p or v[-len(p):]==p)),key=len);adj[idx[w],idx[dest]]+=1
t=s.Symbol('t');HS=s.factor(((s.eye(len(states))-t*adj).inv()*s.ones(len(states),1))[idx[()]])
assert s.cancel(HS-(1-t**4)/((1-t)**2*(1-t*t)))==0
print('PASS_ALL_AMBIGUITIES',count,'HILBERT',HS,flush=True)
