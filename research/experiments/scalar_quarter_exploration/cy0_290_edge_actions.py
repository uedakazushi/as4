import json,sympy as s
from itertools import combinations
from pathlib import Path
u=s.symbols('u:12');C=s.Matrix(json.load(open('certificates/scalar_quarter_edge_matrix_component_complete_certificate.json'))['C']);sel=list(combinations(range(5),2))+[(0,9),(1,8)]
def action(G,lc=1,ld=1):
 PS=s.zeros(5);PK=s.zeros(6)
 for ii,jj in [(0,2),(1,3)]:
  L=lc if ii==0 else ld
  for r in range(2):
   for c in range(2):PS[[ii,jj][r],[ii,jj][c]]=L*G[r,c]
 PS[4,4]=lc*ld;PK[0,0]=G.det();PK[5,5]=lc*ld
 for inds,L in [([1,3],lc),([2,4],ld)]:
  for r in range(2):
   for c in range(2):PK[inds[r],inds[c]]=L*G[r,c]
 T=s.diag(PS,PK);Cp=T*C*T.T;return [s.expand(Cp[j,k])for j,k in sel]
r,k,g,e,f,tt,hh,bb=s.symbols('r k g e f tt hh bb');A=tt*g;B=hh;vals=[tt*hh,0,s.I*A+B-2*s.I*k,tt*e,(s.I-1)*A-2*s.I*k,0,tt*f,g,e,f,(B-A)/(2*s.I)-k,k];sub=dict(zip(u,vals))
gens=[s.sympify(line.split('|')[1],locals={'ii':s.I})for line in Path('work/289_edge_component4.txt').read_text().splitlines()];print('paramremainders',[s.factor(q.subs(sub,simultaneous=True))for q in gens],flush=True)
outs=[s.factor(q.subs(sub,simultaneous=True))for q in action(s.Matrix([[1,-tt],[0,1]]))];print('upper shear',outs,flush=True)
slicevals=[0,0,2*s.I*r,0,-2*s.I*k,0,0,g,e,f,r,k];sub2=dict(zip(u,slicevals));outs2=[s.factor(q.subs(sub2,simultaneous=True))for q in action(s.Matrix([[1,0],[bb,1]]))];print('lower shear',outs2,flush=True)
alpha,gamma,lc,ld,eta=s.symbols('alpha gamma lc ld eta');outs3=[s.factor(eta*q.subs(sub2,simultaneous=True))for q in action(s.diag(alpha,gamma),lc,ld)];print('diagonal',outs3,flush=True)
Path('work/290_edge_actions.json').write_text(json.dumps({'param':list(map(str,vals)),'upper_shear':list(map(str,outs)),'lower_shear':list(map(str,outs2)),'diagonal':list(map(str,outs3))},indent=2)+'\n')
