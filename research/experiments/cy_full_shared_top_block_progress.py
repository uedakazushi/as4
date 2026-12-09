"""WIP: reproduce invertible-top-block equations; no classification claim."""
from pathlib import Path
import sys,json
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'code'));import sympy as s
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
lam,x,g,U,Km,A,B,C,J,D,R=setup();p,q,r,h1,h2,h3=s.symbols('p q r h1 h2 h3');M=s.Matrix([[p,1,1],[1,q,1],[1,1,r]]);H=A[:3,3:];delta=s.factor(M.det());Z=s.Matrix([[0,h1,h2],[-h1,0,h3],[-h2,-h3,0]]);N=(H.T*M.adjugate()*Z).applyfunc(s.factor);assert (M*H.T.inv()*N+N.T*H.inv()*M).applyfunc(s.expand)==s.zeros(3)
vals={x[0]:p,x[1]:1,x[2]:q,x[3]:1,x[4]:1,x[5]:r};vals.update(dict(zip([x[6],x[7],x[8],x[10],x[11],x[12],x[15],x[16],x[17]],list(N))));L=B[:3,3:].subs(vals,simultaneous=True);target=(C+g*J)[:3,3:];Q=(H.T*M.adjugate()*(target-N.T*H.inv()*L)/delta).applyfunc(s.factor);equations=[s.factor(Q[0,1]-Q[1,0]),s.factor(Q[0,2]+Q[2,0]),s.factor(Q[1,2]-Q[2,1])];print('DELTA',delta,flush=True)
for e in equations:print('SYM',s.count_ops(e),e if s.count_ops(e)<300 else'large',flush=True)
vals.update(dict(zip([x[9],x[13],x[18],x[14],x[19],x[20]],[Q[0,0],Q[0,1],Q[2,0],Q[1,1],Q[1,2],Q[2,2]])));low=(L.T*H.T.inv()*Q+Q.T*H.inv()*L).applyfunc(s.factor)
for i in range(3):
 for j in range(i,3):
  e=s.factor(low[i,j]);equations.append(e);print('LOW',i,j,s.count_ops(e),e if s.count_ops(e)<300 else'large',flush=True)
assert (M*H.T.inv()*Q+N.T*H.inv()*L-target).applyfunc(s.cancel)==s.zeros(3)
print('Exact top and cross block identities PASS; full shared classification unfinished.')
