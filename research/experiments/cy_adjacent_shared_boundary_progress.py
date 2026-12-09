"""Replay completed checks from task242; this is a WIP, not a classification.

Coverage of the boundary, all regular parameter values, and all ordinary
isomorphisms are NOT certified by this experimental replay.
"""
from pathlib import Path
import sys,json
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'code'))
import sympy as s
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_zero_fifth_open_complete import constant_filtration
from exact_multivariate_hilbert import FractionField,hilbert

def main():
 report=json.loads((ROOT/'research/experiments/cy_adjacent_shared_boundary_progress.json').read_text())
 lam,x,g,U,Km,A,B,C,J,D,R=setup();z=s.symbols('zeta');variables={str(v):v for v in [lam,g,z,*x]}
 def parse(data):return {variables[k]:s.sympify(v,locals=variables) for k,v in data.items() if k in variables}
 T={eta:{lam:lam,**parse(report['T_normals'][str(eta)])} for eta in [-1,1]};S=parse(report['S_normal'])
 for name,vv in [('T-',T[-1]),('T+',T[1]),('S',S)]:
  assert all(s.cancel(e.subs(vv,simultaneous=True))==0 for e in D)
  print('FULL D=0',name,flush=True)
 for eta in [-1,1]:
  assert all(s.cancel(s.sympify(T[eta][v]).subs(lam,-2)-s.sympify(S[v]).subs(z,-eta*s.I/4))==0 for v in [lam,g,*x])
 RR=R.subs(S,simultaneous=True).applyfunc(s.cancel);K=FractionField([z]);rels=[[(i//4,i%4,K.from_sympy(RR[i,j])) for i in range(16) if RR[i,j]] for j in range(6)];dims,_=hilbert(rels,K,4);assert dims==[1,4,10,20,37]
 print('S excluded, including T at lambda=-2',flush=True)
 RR=R.subs(T[1],simultaneous=True).subs(lam,-1+s.I).applyfunc(lambda e:s.expand(s.simplify(e)))
 edges={int(k):tuple(v) for k,v in report['T_regular_special_fiber']['colon_edges'].items()};assert 15 in edges
 finite=constant_filtration(RR,s.QQ_I,edges);assert finite['dimensions']==[1,4,6,4,1,0]
 print('Exact Koszul filtration and Frobenius dual at T+(lambda=-1+i)',flush=True)
 print('WIP replay checks PASS; full boundary coverage, all regular parameters and ordinary isomorphisms remain unfinished.')

if __name__=='__main__':main()
