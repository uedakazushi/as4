import sympy as s
from itertools import product,permutations

a,b=s.symbols('a b',nonzero=True)
words=list(product(range(4),repeat=4)); ix={w:i for i,w in enumerate(words)}
for eps in [1,-1]:
 la=(a,eps/a,b,eps/b)
 reps=[(0,)+p for p in permutations((1,2,3))]+[(0,0,1,1),(2,2,3,3)]
 if eps==1:reps += [(0,1,0,1),(2,3,2,3)]
 u=s.symbols('u:'+str(len(reps))); w=s.zeros(256,1)
 for c,rep in zip(u,reps):
  v=rep; val=c
  while True:
   w[ix[v]]=s.factor(val); val *= -la[v[-1]]; v=v[-1:]+v[:-1]
   if v==rep:break
  assert s.factor(val-c)==0
 m=s.Matrix(16,16,list(w))
 print('EPS',eps,'REPS',reps)
 for rr,cc in [([6,9],[3,12]),([7,13],[2,8]),([2,8],[7,13]),([3,12],[6,9]),([1,4,11,14],[1,4,11,14]),([0,5,10,15],[0,5,10,15])]:
  print(rr,cc,m[rr,cc])
