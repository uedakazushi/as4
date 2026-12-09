import sys,pickle
sys.path.insert(0,'code');import sympy as s
from itertools import combinations
for tag in ['01','10']:
 data,vv,es,tr,units=pickle.load(open('work/cy0_245_rankone_four_'+tag+'.pkl','rb'));lam,x,g,U,Km,A,B,C,J,D,R,ini,b0,e0,t0,un,Y,Z,W=data;BB=B.subs(vv,simultaneous=True).applyfunc(s.cancel);print('BRANCH',tag,flush=True)
 for I in [[1,3,5],[2,4,5]]:
  M=BB[I,I];ms=[s.factor(s.cancel(M[list(r),list(c)].det())) for r in combinations(range(3),2) for c in combinations(range(3),2)];print('STAR',I,'NONZERO',len([m for m in ms if m]),flush=True)
  for m in dict.fromkeys(ms): print('MINOR',s.count_ops(m),m if s.count_ops(m)<120 else 'large',flush=True)
